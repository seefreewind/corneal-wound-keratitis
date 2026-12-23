"""Fetch only official metadata; never expression payloads."""
import concurrent.futures
import gzip
import json
from pathlib import Path
import time

import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/metadata'
SEEDS = ['GSE146276', 'GSE58291', 'GSE241715', 'GSE247392', 'GSE186433']


def fetch(url, name, params=None):
    path = RAW / name
    if path.exists():
        return path.read_bytes()
    for attempt in range(3):
        try:
            r = requests.get(url, params=params, timeout=90)
            r.raise_for_status()
            path.write_bytes(r.content)
            (RAW / (name + '.provenance.json')).write_text(json.dumps({
                'url': r.url, 'status': r.status_code,
                'headers': dict(r.headers), 'retrieved_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}, indent=2))
            return r.content
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(2)


def geo(gse):
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}'
    blob = fetch(base + f'/soft/{gse}_family.soft.gz', gse + '.soft.gz')
    text = gzip.decompress(blob).decode()
    (RAW / (gse + '.soft')).write_text(text)
    fetch(base + '/suppl/', gse + '_suppl.html')
    return gse


def main():
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for gse in pool.map(geo, SEEDS):
            print(gse, flush=True)


if __name__ == '__main__':
    main()
