"""Recorded systematic GDS discovery and Ensembl version probes."""
import json
import time

from fetch import fetch

SPECIES = ['Mus musculus', 'Oryctolagus cuniculus', 'Macaca',
           'Canis lupus familiaris', 'Felis catus', 'Equus caballus',
           'Bos taurus', 'Sus scrofa']
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'


def main():
    ids = set()
    for i, species in enumerate(SPECIES):
        term = f'({species}[Organism]) AND (keratitis OR (cornea AND (infection OR infected OR LPS OR PAMP OR herpes OR fungal OR bacterial))) AND gse[Entry Type]'
        result = json.loads(fetch(BASE + 'esearch.fcgi', f'search_animal_{i}.json',
                                  {'db': 'gds', 'term': term, 'retmode': 'json', 'retmax': 1000}))
        ids.update(result['esearchresult']['idlist'])
        time.sleep(0.4)
    term = '(Mus musculus[Organism] OR Macaca[Organism]) AND (cornea OR corneal) AND (wound OR injury) AND (single cell OR single-cell) AND 2024:2026[PDAT] AND gse[Entry Type]'
    result = json.loads(fetch(BASE + 'esearch.fcgi', 'search_secondary.json',
                              {'db': 'gds', 'term': term, 'retmode': 'json', 'retmax': 1000}))
    ids.update(result['esearchresult']['idlist'])
    for offset in range(0, len(ids), 100):
        batch = sorted(ids)[offset:offset + 100]
        result = json.loads(fetch(BASE + 'esummary.fcgi', f'summary_{offset}.json',
                                  {'db': 'gds', 'id': ','.join(batch), 'retmode': 'json'}))
        for uid in result['result']['uids']:
            item = result['result'][uid]
            print(item.get('accession'), item.get('n_samples'), item.get('title'), flush=True)
        time.sleep(0.4)
    for endpoint in ['data', 'species', 'software']:
        fetch(f'https://rest.ensembl.org/info/{endpoint}?content-type=application/json',
              f'ensembl_info_{endpoint}.json')


if __name__ == '__main__':
    main()
