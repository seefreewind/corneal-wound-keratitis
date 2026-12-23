"""Expand pathogen-specific search and fetch highest-relevance candidates."""
import concurrent.futures
import json
import time

from discover import BASE
from fetch import fetch, geo


def main():
    terms = [
        '(keratitis OR cornea OR corneal) AND (Pseudomonas OR Staphylococcus OR Streptococcus OR Fusarium OR Aspergillus OR Candida OR herpes OR LPS OR lipopolysaccharide OR FHV OR BoHV) AND gse[Entry Type]',
        '(keratitis OR cornea OR corneal) AND (infection OR infected OR fungal OR bacterial) AND gse[Entry Type]',
    ]
    ids = set()
    for i, term in enumerate(terms):
        r = json.loads(fetch(BASE + 'esearch.fcgi', f'expanded_search_{i}.json',
                             {'db': 'gds', 'term': term, 'retmode': 'json', 'retmax': 1000}))
        ids.update(r['esearchresult']['idlist'])
        time.sleep(0.4)
    items = []
    for offset in range(0, len(ids), 100):
        r = json.loads(fetch(BASE + 'esummary.fcgi', f'expanded_summary_{offset}.json',
                             {'db': 'gds', 'id': ','.join(sorted(ids)[offset:offset+100]), 'retmode': 'json'}))
        items.extend(r['result'][uid] for uid in r['result']['uids'])
        time.sleep(0.4)
    for r in items:
        print(r.get('accession'), r.get('taxon'), r.get('n_samples'), r.get('title'), flush=True)
    from fetch import RAW
    (RAW / 'expanded_items.json').write_text(json.dumps(items, indent=2))
    candidates = ['GSE41147', 'GSE201086', 'GSE285269', 'GSE345831',
                  'GSE320160', 'GSE249384', 'GSE276184', 'GSE278797', 'GSE285349',
                  'GSE154507', 'GSE155486', 'GSE109806', 'GSE33991']
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(geo, candidates))


if __name__ == '__main__':
    main()
