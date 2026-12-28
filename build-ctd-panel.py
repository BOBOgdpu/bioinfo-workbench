"""Rebuild the public research panel from one official CTD export (Python 3.9+).

python3 build-ctd-panel.py --output ctd-panel
python3 build-ctd-panel.py --input CTD_chem_gene_ixns.tsv.gz --output ctd-panel

The manifest and per-ID files belong together. Retain the CTD citation, data
links and terms in any publication, notify CTD and allow periodic review.
https://ctdbase.org/about/legal.jsp#datause
"""

import argparse
import gzip
import hashlib
import json
import shutil
import tempfile
import urllib.request
from pathlib import Path

SOURCE = "https://ctdbase.org/reports/CTD_chem_gene_ixns.tsv.gz"
FIELDS = ("ChemicalName ChemicalID CasRN GeneSymbol GeneID GeneForms Organism "
          "OrganismID Interaction InteractionActions PubMedIDs").split()
CREDIT = {
    "database": "Comparative Toxicogenomics Database (CTD)",
    "citation": "Davis AP et al. Comparative Toxicogenomics Database: update 2027. doi:10.1093/nar/gkag1041.",
    "terms": "https://ctdbase.org/about/legal.jsp#datause",
    "contact": "https://ctdbase.org/help/contact.go",
    "access": "Research and education. Public for CTD quality review. From MEDLINE/PubMed, US National Library of Medicine (PMIDs).",
}

# Each option selects one CTD ID. The aliases are only for display and search.
# A changed preferred name requires review before the panel can be refreshed.
PANEL = {
    "plastics": [
        ("D011137", "Polystyrenes", "聚苯乙烯", "PS"),
        ("D000080545", "Microplastics", "微塑料", "MPs"),
        ("D020959", "Polyethylene", "聚乙烯", "PE"),
        ("D011126", "Polypropylenes", "聚丙烯", "PP"),
        ("D011143", "Polyvinyl Chloride", "聚氯乙烯", "PVC"),
        ("D011093", "Polyethylene Terephthalates", "聚对苯二甲酸乙二醇酯", "PET"),
        ("D020058", "Styrene", "苯乙烯", "ST"),
        ("D014752", "Vinyl Chloride", "氯乙烯", "VCM"),
    ],
    "additives": [
        ("C006780", "bisphenol A", "双酚 A", "BPA,双酚A"),
        ("C543008", "bisphenol S", "双酚 S", "BPS,双酚S"),
        ("C000611646", "bisphenol F", "双酚 F", "BPF,双酚F"),
        ("C583074", "bisphenol AF", "双酚 AF", "BPAF,双酚AF"),
        ("C020806", "tetrabromobisphenol A", "四溴双酚 A", "TBBPA,四溴双酚A"),
        ("D004051", "Diethylhexyl Phthalate", "邻苯二甲酸二（2-乙基己基）酯", "DEHP"),
        ("C016599", "mono-(2-ethylhexyl)phthalate", "邻苯二甲酸单（2-乙基己基）酯", "MEHP"),
        ("D003993", "Dibutyl Phthalate", "邻苯二甲酸二丁酯", "DBP"),
        ("C007379", "diethyl phthalate", "邻苯二甲酸二乙酯", "DEP"),
        ("C027561", "butylbenzyl phthalate", "邻苯二甲酸丁苄酯", "BBP"),
        ("C012125", "diisononyl phthalate", "邻苯二甲酸二异壬酯", "DINP"),
    ],
    "pfas": [
        ("C023036", "perfluorooctanoic acid", "全氟辛酸", "PFOA"),
        ("C076994", "perfluorooctane sulfonic acid", "全氟辛烷磺酸", "PFOS,全氟辛磺酸"),
        ("C471071", "perfluorohexanesulfonic acid", "全氟己烷磺酸", "PFHxS"),
        ("C101816", "perfluoro-n-nonanoic acid", "全氟正壬酸", "PFNA,全氟壬酸"),
        ("C036567", "perfluorodecanoic acid", "全氟癸酸", "PFDA"),
        ("C539348", "perfluorobutanesulfonic acid", "全氟丁烷磺酸", "PFBS"),
        ("C479228", "perfluorohexanoic acid", "全氟己酸", "PFHxA"),
    ],
    "air": [
        ("D052638", "Particulate Matter", "颗粒物", "PM"),
        ("D014028", "Tobacco Smoke Pollution", "烟草烟雾污染", "ETS,环境烟草烟雾"),
        ("D001564", "Benzo(a)pyrene", "苯并[a]芘", "BaP,苯并芘"),
        ("D001554", "Benzene", "苯", "C6H6"),
        ("D014050", "Toluene", "甲苯", "C7H8"),
        ("D005557", "Formaldehyde", "甲醛", "HCHO"),
        ("D000171", "Acrolein", "丙烯醛", "Acrylaldehyde"),
        ("D010126", "Ozone", "臭氧", "O3"),
        ("D009585", "Nitrogen Dioxide", "二氧化氮", "NO2"),
        ("D013458", "Sulfur Dioxide", "二氧化硫", "SO2"),
    ],
    "metals": [
        ("D002104", "Cadmium", "镉", "Cd"),
        ("D007854", "Lead", "铅", "Pb"),
        ("D008628", "Mercury", "汞", "Hg,水银"),
        ("D008767", "Methylmercury Compounds", "甲基汞化合物", "MeHg"),
        ("D001151", "Arsenic", "砷", "As"),
        ("C017947", "sodium arsenite", "亚砷酸钠", "As(III),NaAsO2"),
        ("D002857", "Chromium", "铬", "Cr"),
        ("D009532", "Nickel", "镍", "Ni"),
        ("D003300", "Copper", "铜", "Cu"),
        ("D008345", "Manganese", "锰", "Mn"),
        ("D015032", "Zinc", "锌", "Zn"),
    ],
    "pesticides": [
        ("D000097797", "Glyphosate", "草甘膦", "GLY"),
        ("D010269", "Paraquat", "百草枯", "PQ"),
        ("D004390", "Chlorpyrifos", "毒死蜱", "CPF,氯吡硫磷"),
        ("D001280", "Atrazine", "莠去津", "ATZ,阿特拉津"),
        ("D003634", "DDT", "滴滴涕", "DDT"),
        ("D004006", "Dichlorvos", "敌敌畏", "DDVP"),
        ("D004726", "Endosulfan", "硫丹", "Endosulfan"),
    ],
    "other": [
        ("D011078", "Polychlorinated Biphenyls", "多氯联苯", "PCBs"),
        ("D013749", "Tetrachlorodibenzodioxin", "四氯二苯并对二噁英", "TCDD"),
        ("D014260", "Triclosan", "三氯生", "TCS"),
        ("C025256", "nonylphenol", "壬基酚", "NP"),
        ("D014241", "Trichloroethylene", "三氯乙烯", "TCE"),
        ("C009495", "titanium dioxide", "二氧化钛", "TiO2"),
    ],
}


class Evidence:
    def __init__(self, symbol):
        self.symbol = symbol
        self.taxa = set()
        self.pmids = set()
        self.human_pmids = set()
        self.count = 0

    def add(self, taxon, references):
        pmids = references.split("|") if references else []
        if not pmids or not all(p.isdigit() for p in pmids):
            raise ValueError(f"Missing or invalid PMID for {self.symbol}")
        self.taxa.add(taxon or "unknown")
        self.pmids.update(pmids)
        if taxon == "9606":
            self.human_pmids.update(pmids)
        self.count += 1

    def row(self, gene_id):
        lists = [self.taxa, self.pmids, self.human_pmids]
        fields = [self.symbol, gene_id, *("|".join(sorted(x)) for x in lists), str(self.count)]
        return ("\t".join(fields) + "\n").encode()


def extract(report, choices):
    results = {key: {} for key in choices}
    version = None
    header = None
    notices = []
    with gzip.open(report, "rt", encoding="utf-8") as data:
        for line in data:
            if line.startswith("#"):
                if line.startswith("# Report created:"):
                    version = line.split(":", 1)[1].strip()
                if line.startswith("# ChemicalName\t"):
                    header = line[2:].split()
                if "Copyright " in line:
                    notices.append(line[1:].strip())
                continue
            if not line.strip():
                continue
            if not version or not notices or header != FIELDS:
                raise ValueError("Missing or invalid CTD release header")
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError("Unexpected CTD report columns")
            cid = fields[1]
            if cid not in choices:
                continue
            if fields[0] != choices[cid]["en"]:
                raise ValueError(f"{cid} now refers to {fields[0]!r}, review the mapping")
            symbol, gene_id, taxon, pmids = fields[3], fields[4], fields[7], fields[10]
            if not gene_id.isdigit() or not symbol or (taxon and not taxon.isdigit()):
                raise ValueError(f"Unexpected record in {cid}")
            genes = results[cid]
            if gene_id not in genes:
                genes[gene_id] = Evidence(symbol)
            if genes[gene_id].symbol != symbol:
                raise ValueError(f"Conflicting gene symbols in {cid} for {gene_id}")
            genes[gene_id].add(taxon, pmids)
    missing = [key for key, genes in results.items() if not genes]
    if missing:
        raise ValueError(f"Missing CTD entries: {missing}")
    return version, notices, results


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def build(report, destination):
    choices = {}
    for group, items in PANEL.items():
        for cid, name, zh, alias in items:
            if cid in choices:
                raise ValueError("Duplicate CTD ID " + cid)
            choices[cid] = dict(id=cid, en=name, zh=zh, alias=alias, group=group)
    version, notices, results = extract(report, choices)
    for cid, genes in results.items():
        path = destination / (cid + ".tsv.gz")
        with path.open("wb") as file, gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as out:
            out.write(b"gene\tgeneId\ttaxa\tpmids\thumanPMIDs\trecords\n")
            for gene_id, evidence in genes.items():
                out.write(evidence.row(gene_id))
        choices[cid].update(rows=len(genes), records=sum(x.count for x in genes.values()), sha256=sha256(path))
    manifest = dict(version=version, source=SOURCE, sha256=sha256(report),
                    attribution=dict(CREDIT, copyright=" ".join(notices)),
                    chemicals=list(choices.values()))
    (destination / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"{version} · {len(choices)} chemicals · {sum(len(x) for x in results.values())} gene records")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Cached official CTD_chem_gene_ixns.tsv.gz")
    parser.add_argument("--output", type=Path, default=Path("ctd-panel"))
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.output) as directory:
        work = Path(directory)
        report = args.input
        if report is None:
            report = work / "CTD_chem_gene_ixns.tsv.gz"
            with urllib.request.urlopen(SOURCE, timeout=180) as response, report.open("wb") as file:
                shutil.copyfileobj(response, file)
        panel = work / "panel"
        panel.mkdir()
        build(report, panel)
        for path in panel.glob("*.tsv.gz"):
            path.replace(args.output / path.name)
        (panel / "manifest.json").replace(args.output / "manifest.json")


if __name__ == "__main__":
    main()
