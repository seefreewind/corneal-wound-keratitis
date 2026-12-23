"""Bounded streaming gzip peeks; never retain full expression matrices."""
import concurrent.futures
import csv
import json
import re
import zlib

import requests

from common import RAW, ROOT, write

MAX_WIRE = 4 * 1024 * 1024
MAX_TEXT = 12 * 1024 * 1024


def peek(job):
    gse, url, lines = job
    url = url.replace('ftp://','https://')
    name = url.rsplit('/',1)[-1]
    dest = RAW/(name+'.peek.txt')
    meta = RAW/(name+'.peek.json')
    if dest.exists() and meta.exists():
        return json.loads(meta.read_text())
    wire = 0
    decoded = b''
    decomp = zlib.decompressobj(16+zlib.MAX_WBITS) if url.endswith('.gz') else None
    with requests.get(url,stream=True,headers={'Range':f'bytes=0-{MAX_WIRE-1}','Accept-Encoding':'identity'},timeout=60) as r:
        r.raise_for_status()
        for chunk in r.raw.stream(16384,decode_content=False):
            wire += len(chunk)
            decoded += decomp.decompress(chunk, max(1,MAX_TEXT-len(decoded))) if decomp else chunk
            if decoded.count(b'\n')>=lines or wire>=MAX_WIRE or len(decoded)>=MAX_TEXT:
                break
        data = decoded.splitlines(keepends=True)[:lines]
        if data and not data[-1].endswith(b'\n'):
            data = data[:-1]
        text = b''.join(data).decode('utf-8',errors='replace')
        dest.write_text(text)
        row = {'gse':gse,'filename':name,'url':url,'http_status':r.status_code,'wire_bytes':wire,'saved_lines':len(data),'range_honored':r.status_code==206,
               'gene_id_hint':'|'.join(sorted(set(re.findall(r'ENS[A-Z]*G\d+',text)))[0:6]),
               'header_excerpt':text.splitlines()[0][:1000] if text else '',
               'format_interpretation':'PENDING_EVIDENCE_REVIEW','peek_file':str(dest.relative_to(ROOT)), 'headers':json.dumps(dict(r.headers))}
    meta.write_text(json.dumps(row,indent=2))
    return row


def main():
    with (ROOT/'results/gate0/supplementary_files.tsv').open() as f:
        files = list(csv.DictReader(f,delimiter='\t'))
    jobs = []
    for gse, endings in {
        'GSE146276':['MSCE-control-1-RNA.csv.gz','MCE-control-1-RNA.csv.gz','HCE-control-1-RNA.csv.gz'],
        'GSE247392':['Cornea_count_matrix.txt.gz','Cornea_metadata.txt.gz'],
        'GSE241715':['normal_data.csv.gz'],
        'GSE58291':['Non-normalized_data_with_Gene_ID.txt.gz'],
        'GSE109806':['genes.read_group_tracking.txt.gz','gene_exp.diff.gz','transcriptome.gtf.gz'],
        'GSE345831':['MOCK_1_features.tsv.gz','MOCK_1_matrix.mtx.gz','MOCK_1_barcodes.tsv.gz'],
    }.items():
        jobs += [(gse,r['url'],50 if gse=='GSE345831' else 30) for r in files if r['GSE']==gse and any(r['url'].endswith(e) for e in endings)]
    # Macaque deposited prefix is read from the official URL inventory, not guessed.
    macaque = [r for r in files if r['GSE']=='GSE146276' and r['accession']=='GSM4376598']
    for row in macaque:
        if not any(j[1]==row['url'] for j in jobs):
            jobs.append(('GSE146276',row['url'],30))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(peek,jobs))
    write('matrix_header_peek.tsv',rows)


if __name__=='__main__':
    main()
