"""Rebuild the human protein coordinate cache. Python standard library only."""
from datetime import datetime
from hashlib import sha256
import gzip
import json
import math
from pathlib import Path
import re
import urllib.request
from zoneinfo import ZoneInfo

OUT = Path(__file__).resolve().parent
AA = dict(zip("ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
              "ARNDCEQGHILKMFPSTWYV"))

# Protein chains of author-assigned biological assembly 1, identity transforms only.
# Coordinates with incomplete terminal backbones and non-native tags are omitted.
SELECTIONS = [
    ("CCL5", "P13501", "5COY", {"A": (4, 68), "B": (5, 68)},
     "CCL5(4–68) dimer. B4 lacks backbone N and was omitted. Crystallization additives and sugars were excluded."),
    ("CXCL10", "P02778", "1O7Z", {"A": (9, 68), "B": (9, 63)},
     "CXCL10 dimer. Missing termini, A69 and B64 with only N resolved, and the unresolved sequence conflict at residue 72 were excluded. Ile A61 lacks CG1, CG2 and CD1."),
    ("CD86", "P42081", "1NCN", {"A": (1, 109)},
     "CD86 receptor-binding domain only (UniProt 26–134). Initiator Met A0 was excluded."),
]


def fetch(path, url):
    if not path.exists():
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read()
        path.write_bytes(data)
    return path.read_bytes()


def prepare(symbol, accession, pdb, selection, notes):
    source = f"https://files.rcsb.org/download/{pdb}.pdb.gz"
    sequence_source = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    mapping_source = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}"
    path = OUT / (pdb + ".pdb.gz")
    raw = gzip.decompress(fetch(path, source))
    lines = raw.decode("ascii").splitlines()
    date = datetime.fromtimestamp(path.stat().st_mtime, ZoneInfo("Asia/Shanghai")).date().isoformat()
    fasta = fetch(OUT / (accession + ".fasta"), sequence_source).decode().splitlines()
    mapping = json.loads(fetch(OUT / (accession + ".json"), mapping_source))[accession]
    sequence = "".join(fasta[1:])
    if not (fasta[0].startswith(f">sp|{accession}|") and f" OX=9606 GN={symbol} " in fasta[0]):
        raise ValueError(f"{symbol} Swiss-Prot identity mismatch")
    resolution = float(next(x.split()[3] for x in lines if x.startswith("REMARK   2 RESOLUTION.")))
    header = [x.rstrip() for x in lines if x.startswith(("HEADER ", "TITLE ", "EXPDTA", "REMARK   2 RESOLUTION."))]
    header += [x.rstrip() for x in lines if x.startswith(("REMARK 465", "REMARK 470"))]
    missing = [x[15:26].strip() for x in lines if x.startswith("REMARK 465") and x[19] in selection and x[21:26].strip().isdigit()]
    missing = [" ".join(x.split()) for x in missing]
    ranges = {}
    atoms = []
    for chain, (start, end) in selection.items():
        ref = next(x for x in lines if x.startswith("DBREF ") and x[12] == chain)
        fields = ref.split()
        if fields[1] != pdb or fields[5:7] != ["UNP", accession]:
            raise ValueError(f"{pdb}:{chain} DBREF mismatch")
        author_start, author_end = map(int, fields[3:5])
        first, last = map(int, fields[8:10])
        if not (author_start <= start <= end <= author_end and author_end-author_start == last-first):
            raise ValueError(f"{pdb}:{chain} invalid coordinates")
        if not any(r["pdb_id"].upper() == pdb and r["chain_id"] == chain and r["tax_id"] == 9606
                   and r["experimental_method"] == "X-ray diffraction" and r["unp_start"] == first
                   and r["unp_end"] == last for r in mapping):
            raise ValueError(f"{pdb}:{chain} PDBe identity mismatch")
        header.append(ref.rstrip())
        offset = first - author_start
        ranges[chain] = {"pdb": [start, end], "uniprot": [start+offset, end+offset]}
        selected = {}
        for line in lines:
            if not line.startswith("ATOM  ") or line[21] != chain or line[16] not in " A":
                continue
            number = int(line[22:26])
            if not start <= number <= end:
                status = f"{line[17:20]} {chain} {number}"
                if author_start <= number <= author_end and status not in missing:
                    missing.append(status)
                continue
            if line[26] != " " or AA[line[17:20]] != sequence[number+offset-1]:
                raise ValueError(f"{pdb}:{chain} sequence mismatch at {number}")
            if line[76:78].strip() in {"H", "D"} or float(line[54:60]) <= 0:
                continue
            atom = line[12:16].strip()
            atom_names = selected.setdefault(number, set())
            if atom in atom_names:
                raise ValueError(f"{pdb}:{chain} duplicate atom {number} {atom}")
            atom_names.add(atom)
            atoms.append(line.rstrip())
        for num in range(start, end+1):
            if not {"N", "CA", "C", "O"} <= selected[num]:
                raise ValueError(f"{pdb}:{chain} incomplete backbone at {num}")
        atoms.append("TER")
    xyz = [[float(x[k:k+8]) for k in (30, 38, 46)] for x in atoms if x.startswith("ATOM  ")]
    center = [round((min(a)+max(a))/2, 4) for a in zip(*xyz)]
    axes = [math.ceil(max(a)-min(a)+12) for a in zip(*xyz)]
    text = "\n".join(header + atoms + ["END", ""])
    return dict(symbol=symbol, accession=accession, taxon=9606, pdb_id=pdb, chain_id=next(iter(selection)),
                chains=list(selection), ranges=ranges, atoms=len(xyz), resolution=resolution, missing=missing,
                center=center, box=max(axes), boxAxes=axes, notes=notes, retrieved=date, source=source,
                sequenceSource=sequence_source, mappingSource=mapping_source,
                pdbSHA256=sha256(raw).hexdigest(), text=text, preparedSHA256=sha256(text.encode()).hexdigest())


if __name__ == "__main__":
    proteins = {entry[1]: prepare(*entry) for entry in SELECTIONS}
    encoded = json.dumps({"proteins": proteins}, separators=(",", ":"), ensure_ascii=False).encode()
    (OUT / "tox-receptors.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    for record in proteins.values():
        del record["text"]
        print(record["symbol"], record["atoms"], record["center"], record["boxAxes"])
    (OUT / "tox-receptors.manifest.json").write_text(json.dumps({"proteins": proteins}, indent=2, ensure_ascii=False) + "\n")
