"""One full GEO analysis with a shared embedding and three independently packaged plans."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
from zipfile import ZipFile, ZIP_DEFLATED

import pandas as pd

from markers import prepare_scores
from run import HERE, SITE, LIBRARIES, attach_annotations, run, save


def command(*args, env=None):
    print("Running", Path(str(args[1])).name, flush=True)
    subprocess.run([str(x) for x in args], check=True, env=env)


def annotation(root):
    job, out = root / "job", root / "core"
    resources = job / "resources"
    cfg = json.loads((job / "config.json").read_text())
    source = json.loads((job / "source.json").read_text())
    if source.get("count_kind"):
        cfg["count_kind"] = source["count_kind"]
    shutil.copyfile(job / "source.json", out / "source.json")
    if cfg["species"] == "human":
        for name, url in LIBRARIES.items():
            dest = resources / name
            if not dest.is_file():
                with urllib.request.urlopen(SITE + url, timeout=90) as response:
                    library = response.read()
                if b"\t" not in library[:1000]:
                    raise ValueError(f"{name} is not a GMT library")
                dest.write_bytes(library)
            if not (out / name).exists() or not (out / name).samefile(dest):
                shutil.copyfile(dest, out / name)
    prepare_scores(out, resources, cfg)
    command("Rscript", HERE / "annotate.R", out, resources, cfg["species"], cfg["tissue"], cfg.get("disease", ""))
    print(attach_annotations(out, cfg), flush=True)
    cells = pd.read_table(out / "cells.tsv", dtype=str, keep_default_na=False)
    counts = cells.groupby(["cell_type", "group"]).size().unstack(fill_value=0)
    eligible = counts.loc[counts.min(axis=1).gt(0)].sum(axis=1)
    named = eligible.loc[~eligible.index.str.match(r"^(?:None/Other|Unassigned|Unknown|Cluster \d+)$")]
    if not cfg.get("focus"):
        fit = pd.read_table(out / "de_audit.tsv")
        available = named[named.index.isin(fit.loc[fit.status.eq("completed"), "cell_type"])]
        pool = available if len(available) else named
        cfg["focus"] = pool.idxmax() if len(pool) else (eligible.idxmax() if len(eligible) else "")
    cfg["engine"] = "full"
    (out / "config.json").write_text(json.dumps(cfg, indent=2, ensure_ascii=False))
    status = pd.read_table(out / "run_status.tsv")
    status = status.loc[status.step.eq("Scanpy / PyDESeq2")]
    status.loc[len(status)] = ["Annotation", "completed", "See annotation_status.tsv and marker_evidence.tsv"]
    save(status, out / "run_status.tsv")
    (out / "ready").touch()
    print("Annotated", cfg["name"], cfg["focus"], flush=True)


def networks(root):
    out = root / "core"
    cfg = json.loads((out / "config.json").read_text())
    ref, test = cfg["reference"], cfg["test"]
    if cfg["focus"]:
        advanced = ("Rscript", HERE / "advanced.R", out, "all", ref, test, cfg["focus"],
                    cfg.get("root", ""), cfg["species"], cfg.get("count_kind", "integer"))
        command(*advanced, env=dict(os.environ, SC_CYTOTRACE="defer"))
        # Release Monocle and network allocations before dense similarity fits.
        try:
            print("Running CytoTRACE", flush=True)
            command(*advanced, env=dict(os.environ, SC_CYTOTRACE="only"))
        except subprocess.CalledProcessError as error:
            for plan in (1, 2, 3):
                path = root / f"plan{plan}" / "advanced_status.tsv"
                with path.open("a", encoding="utf-8") as log:
                    log.write(f"CytoTRACE\tfailed\tSeparate process exited with status {error.returncode}\n")
    command("Rscript", HERE / "communication.R", out, ref, test, cfg["species"], "all")


def finalize(root):
    core = root / "core"
    cfg = json.loads((core / "config.json").read_text())
    resources = root / "job" / "resources"
    for plan in (1, 2, 3):
        folder = root / f"plan{plan}"
        folder.mkdir(exist_ok=True)
        for file in core.iterdir():
            if file.is_file() and file.suffix in {".tsv", ".json", ".mtx", ".gmt"} and file.name not in {
                "regulation_status.tsv", "config.json", "candidate_evidence.tsv"}:
                target = folder / file.name
                if target.exists() and not target.samefile(file):
                    raise ValueError(f"{target.name} belongs to a different cohort")
                if not target.exists():
                    os.link(file, target)
        (folder / "config.json").write_text(json.dumps(dict(cfg, plan=plan), ensure_ascii=False))
    command(os.environ.get("SCENIC_PYTHON", sys.executable), HERE / "regulation.py", root / "plan1", 1,
            cfg["reference"], cfg["test"], cfg["focus"], resources, "--all-plans",
            *(["--integrate-only"] if os.environ.get("SCENIC_DISABLED") == "1" else []))
    for plan in (1, 2, 3):
        folder = root / f"plan{plan}"
        if plan == 3 or (folder / "aucell.tsv").exists():
            command("Rscript", HERE / "clinical.R", folder, resources if plan == 3 else folder)
        staging = folder / ".results.tmp"
        with ZipFile(staging, "w", ZIP_DEFLATED, compresslevel=6) as archive:
            for file in sorted(folder.iterdir()):
                if file.is_file() and file.suffix in {".tsv", ".json", ".png", ".pdf", ".graphml"}:
                    archive.write(file, file.name)
        staging.replace(folder / "results.zip")


def calculate(accession, root):
    from geo_input import prepare
    root.mkdir(parents=True, exist_ok=True)
    job = root / "job"
    if any((root / name).exists() for name in ("job", "core", "plan1", "plan2", "plan3")):
        raise ValueError("Select an empty output directory for this cohort.")
    cfg = prepare(accession, job, root / "cache")
    external = os.environ.get("SC_RESOURCES")
    if external:
        directory = Path(external) / cfg["species"]
        for file in directory.glob("*"):
            if file.name in {"allTFs.txt", "motifs.tbl", "go_bp.gmt", "kegg.gmt"} or file.name.endswith(".genes_vs_motifs.rankings.feather"):
                (job / "resources" / file.name).symlink_to(file.resolve())
        local = directory / accession
        settings = local / "trajectory.json"
        if settings.is_file():
            options = json.loads(settings.read_text(encoding="utf-8"))
            for key in ("root", "focus"):
                if key in options:
                    cfg[key] = str(options[key]).strip()
            (job / "config.json").write_text(json.dumps(cfg, ensure_ascii=False))
        for file in local.glob("*"):
            if file.is_file() and file.name in {"reference.tsv", "labels.txt", "normal_types.txt", "gene_order.tsv", "author_markers.tsv"}:
                target = job / "resources" / file.name
                if not target.exists():
                    target.symlink_to(file.resolve())
    run(job, root / "core", no_r=True, shared=True)
    annotation(root)
    networks(root)
    finalize(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("accession")
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    calculate(args.accession.upper(), args.directory.resolve())
