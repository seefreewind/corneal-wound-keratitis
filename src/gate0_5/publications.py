"""Publication discovery and public XML retrieval, without PDF inputs."""
import concurrent.futures
import json
import re
import xml.etree.ElementTree as ET

import requests

from common import RAW, ROOT, fetch, write

GSES = ['GSE146276','GSE154507','GSE41147','GSE58291','GSE241715','GSE276184','GSE278797','GSE345831','GSE109806']
API = 'https://www.ebi.ac.uk/europepmc/webservices/rest/'


def get(gse):
    soft = (ROOT/f'data/raw/metadata/{gse}.soft').read_text()
    pmids = re.findall(r'^!Series_pubmed_id = (\d+)',soft,re.M)
    title = re.search(r'^!Series_title = (.*)',soft,re.M)[1]
    query = ' OR '.join('EXT_ID:'+p+' AND SRC:MED' for p in pmids) if pmids else f'"{gse}"'
    result = json.loads(fetch(API+'search',gse+'_search.json', {'query':query,'format':'json','resultType':'core','pageSize':25}))
    hits = result['resultList']['result']
    if gse=='GSE58291':
        result = json.loads(fetch(API+'search','GSE58291_original_search.json',{'query':'DOI:10.3389/fcimb.2017.00193','format':'json','resultType':'core'}))
        hits = result['resultList']['result']
    if gse=='GSE146276':
        # Accession mentions include reviews and reuse; none establishes original authorship.
        hits = []
    if not hits:
        result = json.loads(fetch(API+'search',gse+'_title_search.json', {'query':f'TITLE:"{title}"','format':'json','resultType':'core','pageSize':25}))
        hits = result['resultList']['result']
    rows = []
    for item in hits:
        pmid, pmcid = item.get('pmid','UNREPORTED_IN_PUBLICATION'), item.get('pmcid','')
        accessible = False
        if pmcid:
            try:
                blob = fetch('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',pmcid+'_ncbi.xml',{'db':'pmc','id':pmcid.removeprefix('PMC')})
                root = ET.fromstring(blob)
                text = '\n'.join(' '.join(e.itertext()) for e in root.iter() if e.tag in ['p','table','article-title','title'])
                (RAW/(pmcid+'_ncbi.txt')).write_text(text)
                accessible = True
            except (requests.RequestException, ET.ParseError) as exc:
                (RAW/(gse+'_fulltext_error.json')).write_text(json.dumps({'error':str(exc),'pmcid':pmcid}))
        rows.append({'gse':gse,'pmid':pmid,'pmcid':pmcid or 'UNREPORTED_IN_PUBLICATION','fulltext_accessible':accessible,
                     'title':item.get('title',''), 'authors':item.get('authorString',''),
                     'evidence_url':f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid.removeprefix("PMC")}' if pmcid else API+'search',
                     'link_basis':'GEO PMID' if pmids else 'ACCESSION_OR_TITLE_SEARCH_REQUIRES_MATCH_VERIFICATION'})
    if not rows:
        rows = [{'gse':gse,'pmid':'UNREPORTED_IN_PUBLICATION','pmcid':'UNREPORTED_IN_PUBLICATION','fulltext_accessible':False,'title':title,'authors':'','evidence_url':API+'search','link_basis':'NO_PUBLICATION_FOUND'}]
    return rows


def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        rows = [row for group in pool.map(get,GSES) for row in group]
    write('publication_links.tsv',rows)


if __name__=='__main__':
    main()
