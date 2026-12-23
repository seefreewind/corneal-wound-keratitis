"""NCBI PMC XML fallback and targeted original-article resolution."""
import concurrent.futures
import json
import xml.etree.ElementTree as ET

from common import RAW, fetch
from publications import API


def get(pmcid):
    blob = fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',pmcid+'_ncbi.xml',{'db':'pmc','id':pmcid.removeprefix('PMC')})
    root = ET.fromstring(blob)
    text = '\n'.join(' '.join(e.itertext()) for e in root.iter() if e.tag in ['p','table','article-title','title'])
    (RAW/(pmcid+'_ncbi.txt')).write_text(text)
    print(pmcid,len(text),flush=True)


def main():
    fetch(API+'search','GSE58291_original_search.json',{'query':'DOI:10.3389/fcimb.2017.00193','format':'json','resultType':'core'})
    fetch(API+'search','GSE146276_author_search.json',{'query':'(AUTH_LAST:Zheng OR AUTH_LAST:Jiang) AND corneal AND (facultative OR central OR progenitor) AND FIRST_PDATE:[2019-01-01 TO 2026-12-31]','format':'json','resultType':'core','pageSize':100})
    ids = {'PMC5435826'}
    for g in ['GSE154507','GSE41147','GSE241715','GSE276184','GSE278797','GSE109806']:
        path = RAW/(g+'_search.json')
        if path.exists():
            ids.update(item['pmcid'] for item in json.loads(path.read_text()).get('resultList',{}).get('result',[]) if item.get('pmcid'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(get,sorted(ids)))


if __name__=='__main__':
    main()
