"""Install the matched gene-based cisTarget v10 reference set for a compute node."""
from pathlib import Path
import argparse
import hashlib
import json
from tempfile import TemporaryDirectory
from urllib.request import urlopen


def install(species, directory):
    base = "https://resources.aertslab.org/cistarget/"
    organism, assembly, tf, symbols = {
        "human": ("homo_sapiens", "hg38", "hg38", "hgnc"),
        "mouse": ("mus_musculus", "mm10", "mm", "mgi"),
    }[species]
    leaf = assembly + "_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
    paths = {
        "allTFs.txt": f"tf_lists/allTFs_{tf}.txt",
        "motifs.tbl": f"motif2tf/motifs-v10nr_clust-nr.{symbols}-m0.001-o0.0.tbl",
        leaf: f"databases/{organism}/{assembly}/refseq_r80/mc_v10_clust/gene_based/{leaf}",
    }
    folder = directory / species
    folder.mkdir(exist_ok=True, parents=True)
    records = []
    for name, path in paths.items():
        dest = folder / name
        url = base + path
        print(url, flush=True)
        with TemporaryDirectory(dir=folder) as temp:
            out = Path(temp) / name
            digest = hashlib.sha256()
            with urlopen(url, timeout=300) as src, out.open("wb") as stream:
                size = src.headers.get("Content-Length")
                if src.status != 200:
                    raise IOError(f"Unexpected response {src.status}")
                while chunk := src.read(1024 * 1024):
                    digest.update(chunk)
                    stream.write(chunk)
            if size and int(size) != out.stat().st_size:
                raise IOError("Truncated download")
            with out.open("rb") as stream:
                header = stream.read(1024)
                if name.endswith(".feather"):
                    stream.seek(-6, 2)
                    if header[:6] != b"ARROW1" or stream.read() != b"ARROW1":
                        raise IOError("Incomplete or invalid Feather V2 database")
                elif b"<html" in header.lower() or b"\n" not in header:
                    raise IOError(f"Invalid text file {name}")
            out.replace(dest)
            records.append(dict(name=name, url=url, sha256=digest.hexdigest(), bytes=dest.stat().st_size))
    (folder / "cistarget.json").write_text(json.dumps(records, indent=2))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("species", choices=["human", "mouse"])
    cli.add_argument("directory", type=Path)
    args = cli.parse_args()
    install(args.species, args.directory)
