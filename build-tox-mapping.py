"""Build the Gene ID to HGNC symbol and one-to-one ortholog lookup.
No chemical gene list is distributed in this mapping.

With Python 3, put hgnc_complete_set.txt from
https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
in the working directory. Supply the four Ensembl BioMart TSVs below in column
order human Ensembl ID, external_gene_name, species_homolog_ensembl_gene,
species_homolog_orthology_type, species_homolog_orthology_confidence.
Use the human gene dataset from Ensembl 116 and include a header row.
"""
import csv
import gzip
from collections import defaultdict

def build():
    orthologs = defaultdict(set)
    for taxon, species in [('7955', 'drerio'), ('9031', 'ggallus'),
                           ('10090', 'mmusculus'), ('10116', 'rnorvegicus')]:
        with open(species + '.tsv', encoding='utf-8') as file:
            rows = csv.reader(file, delimiter='\t')
            next(rows)
            for human, _, animal, kind, confidence in rows:
                if animal and confidence == '1' and kind == 'ortholog_one2one':
                    orthologs[human].add(taxon)
    with open('hgnc_complete_set.txt', encoding='utf-8') as src, open('tox-gene-map.tsv.gz','wb') as out:
        with gzip.GzipFile(fileobj=out,mode='wb',mtime=0,filename='') as gz:
            for record in csv.DictReader(src, delimiter='\t'):
                ncbi = record['entrez_id']
                if not ncbi or record['status'] != 'Approved':
                    continue
                taxa = sorted(orthologs.get(record['ensembl_gene_id'], set()))
                row = [ncbi, record['symbol'], '|'.join(taxa)]
                gz.write(('\t'.join(row)+'\n').encode())

if __name__ == '__main__':
    build()
