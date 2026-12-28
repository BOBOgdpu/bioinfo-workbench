"""Rebuild the public CTD panel's cache of PubChem 3D conformers with Python 3.9+.

python3 build-tox-ligands.py --panel ctd-panel/manifest.json --output docking/tox-ligands.json.gz
https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest
https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz (ChemicalID, ChemicalName, CasRN)
"""

import argparse
import gzip
import json
import math
import re
import time
import urllib.request
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
FIELDS = "MolecularFormula,InChIKey,Charge,CovalentUnitCount,AtomStereoCount,DefinedAtomStereoCount"

# Reviewed CTD preferred name, CID, InChIKey, and CTD CAS where present.
# Each entry denotes the parent compound only. No metabolites or surrogates.
LIGANDS = {
    "C006780": ("bisphenol A", "6623", "IISBACLAFKSPIT-UHFFFAOYSA-N", "80-05-7"),
    "D020058": ("Styrene", "7501", "PPBRXRYQALVLMV-UHFFFAOYSA-N", ""),
    "C543008": ("bisphenol S", "6626", "VPWNQTHUCYMVMZ-UHFFFAOYSA-N", ""),
    "C000611646": ("bisphenol F", "12111", "PXKLMJQFEQBVLD-UHFFFAOYSA-N", ""),
    "C583074": ("bisphenol AF", "73864", "ZFVMWEVVKGLCIJ-UHFFFAOYSA-N", ""),
    "C020806": ("tetrabromobisphenol A", "6618", "VEORPZCZECFIRK-UHFFFAOYSA-N", "79-94-7"),
    "D003993": ("Dibutyl Phthalate", "3026", "DOIRQSBPFJWKBE-UHFFFAOYSA-N", "84-74-2"),
    "C007379": ("diethyl phthalate", "6781", "FLKPEMZONWLCSK-UHFFFAOYSA-N", "84-66-2"),
    "C027561": ("butylbenzyl phthalate", "2347", "IRIAEXORFWYRCZ-UHFFFAOYSA-N", "85-68-7"),
    "D001564": ("Benzo(a)pyrene", "2336", "FMMWHPNWAFZXNH-UHFFFAOYSA-N", "50-32-8"),
    "D001554": ("Benzene", "241", "UHOVQNZJYSORNB-UHFFFAOYSA-N", "71-43-2"),
    "D014050": ("Toluene", "1140", "YXFVVABEGXRONW-UHFFFAOYSA-N", "108-88-3"),
    "D004390": ("Chlorpyrifos", "2730", "SBPBAQFWLVIOKP-UHFFFAOYSA-N", "2921-88-2"),
    "D001280": ("Atrazine", "2256", "MXWJVTOOROXGIU-UHFFFAOYSA-N", "1912-24-9"),
    "D003634": ("DDT", "3036", "YVGGHNCTFXOJCH-UHFFFAOYSA-N", "50-29-3"),
    "D004006": ("Dichlorvos", "3039", "OEBRKCOSUFCWJD-UHFFFAOYSA-N", "62-73-7"),
    "D013749": ("Tetrachlorodibenzodioxin", "15625", "HGUFODBRKLSHSI-UHFFFAOYSA-N", "1746-01-6"),
    "D014260": ("Triclosan", "5564", "XEFQLINVKFYRCS-UHFFFAOYSA-N", "3380-34-5"),
}

# Each skipped ID retains a reason for the UI, audit, and manuscript.
SKIP = [
    ("D011137 D000080545 D020959 D011126 D011143 D011093",
     "Polymer or particle. Docking a monomer would change the exposure.",
     "高分子或颗粒无法用单一小分子表示，单体与原暴露物不同。"),
    ("D052638 D014028 D011078 C012125 C025256",
     "A mixture or chemical class requires a specified constituent or isomer.",
     "混合物或化学物类别需要先明确具体组分或异构体。"),
    ("D004051 C016599 D004726",
     "The entry leaves stereochemistry unspecified. A single 3D pose would select one isomer.",
     "原始条目未限定立体构型，单个三维构象会引入异构体选择偏差。"),
    ("D014752 D010126 D009585 D013458 D005557",
     "This small gas falls outside the organic docking protocol.",
     "小分子气体超出当前有机配体对接流程的适用范围。"),
    ("D000171 D014241",
     "This compound falls below the six-heavy-atom ligand minimum.",
     "该化合物的重原子数少于本流程要求的 6 个。"),
    ("D002104 D007854 D008628 D008767 D001151 C017947 D002857 D009532 D003300 D008345 D015032 C009495",
     "Metal, metalloid or inorganic exposure requires species-specific modeling.",
     "金属、类金属或无机物需要针对具体化学形态建模。"),
    ("C023036 C076994 C471071 C101816 C036567 C539348 C479228",
     "Acidic PFAS require explicit validation of the ionization state before docking.",
     "酸性 PFAS 对接前需单独核验电离状态。"),
    ("D000097797 D010269",
     "This charged or polyprotic ligand requires explicit charge-state validation.",
     "带电或具有多个电离位点的配体需要单独核验电荷状态。"),
]


def fetch(url):
    for attempt in range(3):
        time.sleep(0.25 if attempt == 0 else 2 ** attempt)
        try:
            with urllib.request.urlopen(url, timeout=40) as response:
                return response.read().decode("utf-8")
        except OSError:
            if attempt == 2:
                raise


def validate_sdf(sdf, cid, formula):
    lines = sdf.splitlines()
    if (lines[0] != cid or "3D" not in lines[1] or "V2000" not in lines[3]
            or sdf.count("$$$$") != 1 or lines[lines.index("> <PUBCHEM_COMPOUND_CID>") + 1] != cid):
        raise ValueError(f"Bad 3D record for CID {cid}")
    n = int(lines[3][:3])
    atoms = lines[4:4+n]
    symbols = Counter(line[31:34].strip() for line in atoms)
    expected = {el: int(count or 1) for el, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula)}
    if symbols != expected or not 6 <= n - symbols["H"] <= 80:
        raise ValueError(f"Unexpected atom counts for CID {cid}")
    if not all(math.isfinite(float(x)) for line in atoms for x in line.split()[:3]):
        raise ValueError(f"Bad coordinates for CID {cid}")


def ligand(name, cid, key, cas):
    evidence = []
    for term in filter(None, [name, cas]):
        url = f"{PUG}name/{quote(term, safe='')}/property/{FIELDS}/JSON"
        row, = json.loads(fetch(url))["PropertyTable"]["Properties"]
        if (str(row["CID"]) != cid or row["InChIKey"] != key or row["Charge"] != 0
                or row["CovalentUnitCount"] != 1 or row["AtomStereoCount"] != row["DefinedAtomStereoCount"]):
            raise ValueError(f"Review changed chemical identity for {term}")
        evidence.append(url)
    url = f"{PUG}cid/{cid}/SDF?record_type=3d"
    sdf = fetch(url)
    validate_sdf(sdf, cid, row["MolecularFormula"])
    return dict(name=name, cid=cid, key=key, cas=cas, formula=row["MolecularFormula"],
                sdf=sdf, url=url, source="PubChem 3D conformer", evidence=evidence,
                retrieved=datetime.now(timezone.utc).isoformat(timespec="seconds"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, default=Path("ctd-panel/manifest.json"))
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("tox-ligands.json.gz"))
    args = parser.parse_args()
    panel = json.loads(args.panel.read_text(encoding="utf-8"))["chemicals"]
    names = {x["id"]: x["en"] for x in panel}
    records = {k: dict(name=names[k], reason=en, reasonZh=zh)
               for ids, en, zh in SKIP for k in ids.split()}
    if (len(names) != len(panel) or set(records) & LIGANDS.keys()
            or set(records) | LIGANDS.keys() != names.keys()):
        raise ValueError("Review changed CTD panel IDs")
    for k, row in LIGANDS.items():
        if names[k] != row[0]:
            raise ValueError(f"Review renamed chemical {k}")
        records[k] = ligand(*row)
        print(k, row[0], row[1], flush=True)
    payload = json.dumps(records, ensure_ascii=False, separators=(",", ":")).encode()
    args.output.write_bytes(gzip.compress(payload, mtime=0))


if __name__ == "__main__":
    main()
