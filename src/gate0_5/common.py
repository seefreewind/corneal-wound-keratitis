"""Cached official-source retrieval with provenance; isolated from Gate 0."""
import csv
import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data/raw/gate0_5'
OUT = ROOT / 'results/gate0_5'
for folder in [RAW, OUT, ROOT/'manifests']:
    folder.mkdir(parents=True, exist_ok=True)


def fetch(url, name, params=None):
    path = RAW / name
    if path.exists():
        return path.read_bytes()
    for attempt in range(3):
        try:
            r = requests.get(url, params=params, timeout=80)
            r.raise_for_status()
            path.write_bytes(r.content)
            (RAW/(name+'.provenance.json')).write_text(json.dumps({
                'url':r.url, 'status':r.status_code, 'headers':dict(r.headers),
                'utc':time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}, indent=2))
            return r.content
        except requests.RequestException:
            if attempt==2:
                raise
            time.sleep(2)


def write(name, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/name).open('w') as f:
        w = csv.DictWriter(f,fields,delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def read(name):
    with (OUT/name).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))
