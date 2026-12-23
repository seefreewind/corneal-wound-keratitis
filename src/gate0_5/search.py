"""Second-pass targeted GDS searches, preserving every result and top SOFT."""
import gzip
import json
import time

from common import RAW, ROOT, fetch, write

BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'


def main():
    ids = set()
    for species in ['Mus musculus','Oryctolagus cuniculus']:
        for label, pathogens in [('fungal','Fusarium OR Aspergillus OR Candida OR fungal'),('HSV','HSV-1 OR herpes simplex OR HSK'),('PAMP_bacterial','LPS OR lipopolysaccharide OR Staphylococcus aureus OR Pseudomonas')]:
            term = f'{species}[Organism] AND (cornea OR corneal OR keratitis) AND ({pathogens}) AND gse[Entry Type]'
            result = json.loads(fetch(BASE+'esearch.fcgi',f'search_{species.split()[0]}_{label}.json',{'db':'gds','term':term,'retmax':1000,'retmode':'json'}))
            ids.update(result['esearchresult']['idlist'])
            time.sleep(0.4)
    items = []
    for offset in range(0,len(ids),100):
        result = json.loads(fetch(BASE+'esummary.fcgi',f'second_summary_{offset}.json',{'db':'gds','id':','.join(sorted(ids)[offset:offset+100]),'retmode':'json'}))['result']
        items.extend(result[u] for u in result['uids'])
        time.sleep(0.4)
    with (ROOT/'results/gate0/candidate_animal_keratitis_cohorts.tsv').open() as f:
        import csv
        old = {r['GSE'] for r in csv.DictReader(f,delimiter='\t')}
    rows = []
    for item in items:
        gse = item['accession']
        rows.append({'gse':gse,'title':item['title'],'species':item.get('taxon','MISSING_API'),'samples':item['n_samples'],'new_vs_gate0':gse not in old,'eligibility':'PENDING_GSM_REVIEW' if gse not in old else 'PREVIOUSLY_CATALOGUED','summary':item.get('summary','')})
        print(gse, gse not in old,item['n_samples'],item['title'],flush=True)
        if gse not in old:
            url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/{gse}_family.soft.gz'
            blob = fetch(url,gse+'.soft.gz')
            (RAW/(gse+'.soft')).write_text(gzip.decompress(blob).decode())
    write('second_pass_animal_keratitis_search.tsv',rows)


if __name__=='__main__':
    main()
