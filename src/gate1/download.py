"""Download authorized processed counts only, with size and gzip validation."""
import concurrent.futures
import csv
import gzip
import hashlib
import json
import time

import requests

from common import LOG, RAW, ROOT, OUT


def download(row):
    path = RAW/row['url'].rsplit('/',1)[-1]
    expected = int(row['bytes'])
    if not path.exists() or path.stat().st_size!=expected:
        temp = path.with_suffix(path.suffix+'.part')
        for attempt in range(3):
            try:
                with requests.get(row['url'],stream=True,timeout=(30,120)) as response:
                    response.raise_for_status()
                    with temp.open('wb') as f:
                        for block in response.iter_content(1024*1024):
                            f.write(block)
                assert temp.stat().st_size==expected,(path.name,temp.stat().st_size,expected)
                temp.rename(path)
                break
            except (requests.RequestException,AssertionError):
                if attempt==2:
                    raise
                time.sleep(3)
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    with gzip.open(path,'rb') as f:
        while f.read(1024*1024):
            pass
    return dict(row,filename=path.name,sha256=h.hexdigest(),gzip_crc_verified=True)


def main():
    with (ROOT/'results/gate0/supplementary_files.tsv').open() as f:
        rows = [r for r in csv.DictReader(f,delimiter='\t') if
                (r['GSE']=='GSE146276' and r['accession'].startswith('GSM')) or
                (r['GSE']=='GSE276184' and r['accession'].startswith('GSM')) or
                (r['GSE']=='GSE247392' and r['url'].endswith('.gz'))]
    LOG.info('Downloading %d processed files, %.1f MB',len(rows),sum(int(r['bytes']) for r in rows)/1e6)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        downloaded = list(pool.map(download,rows))
    (OUT/'download_inventory.json').write_text(json.dumps(downloaded,indent=2))
    (ROOT/'manifests/gate1_raw_data_sha256.json').write_text(json.dumps({str((RAW/r['filename']).relative_to(ROOT)):r['sha256'] for r in downloaded},indent=2))
    LOG.info('Downloads and gzip CRC validation completed')


if __name__=='__main__':
    main()
