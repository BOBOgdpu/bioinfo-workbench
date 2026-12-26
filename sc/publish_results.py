"""Bundle the three portable archives by shared content for a static Pages deployment."""
from contextlib import ExitStack
from pathlib import Path
import argparse
import hashlib
import json
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED


def publish(folder, target):
    target.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        plans = {p: stack.enter_context(ZipFile(folder / f"plan{p}" / "results.zip")) for p in (1, 2, 3)}
        for p, archive in plans.items():
            cfg = json.loads(archive.read("config.json"))
            if cfg["name"] != folder.name or cfg["plan"] != p or cfg["engine"] != "full":
                raise ValueError(f"Unexpected data in plan {p}")
        layers = {}
        for name in sorted(set().union(*(z.namelist() for z in plans.values()))):
            variants = {}
            for p, archive in plans.items():
                if name in archive.namelist():
                    digest = hashlib.sha256(archive.read(name)).hexdigest()
                    variants.setdefault(digest, []).append(p)
            if name in {"cells.tsv", "core.json", "qc.tsv", "de.tsv", "marker_map.json"} and list(variants.values()) != [[1, 2, 3]]:
                raise ValueError(f"Plans disagree on {name}")
            for group in variants.values():
                layers.setdefault("".join(map(str, group)), []).append(name)
        for group, names in layers.items():
            output = target / (group + ".zip")
            with ZipFile(output, "w", ZIP_DEFLATED, compresslevel=8) as z:
                for name in names:
                    z.writestr(ZipInfo(name), plans[int(group[0])].read(name), compress_type=ZIP_DEFLATED)
            print(folder.name, group, len(names), output.stat().st_size)
        (target / "layers.json").write_text(json.dumps(sorted(layers), indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("target", type=Path)
    args = cli.parse_args()
    publish(args.folder, args.target)
