"""Gate 2 paths, immutable input verification and auditable IO."""
import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT/'data/raw/gate2'
OUT = ROOT/'results/gate2'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(2**20), b''):
            h.update(b)
    return h.hexdigest()


def save_json(name, data):
    (OUT/name).write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def write(frame, name):
    frame.to_csv(OUT/name, sep='\t', index=False)


def annotation(species='hsapiens'):
    return pd.read_csv(ROOT/f'data/raw/gate1/ensembl116_{species}_annotation.tsv', sep='\t', header=None,
                       names=['gene_id','symbol','synonym','chromosome','biotype'], keep_default_na=False)


def symbol_map(species='hsapiens'):
    ann = annotation(species)
    groups = ann[ann.symbol.ne('')].groupby('symbol').gene_id.unique()
    direct = {s: ids[0] for s,ids in groups.items() if len(ids)==1}
    aliases = ann[ann.synonym.ne('')].groupby('synonym').gene_id.unique()
    alias = {s: ids[0] for s,ids in aliases.items() if len(ids)==1 and s not in groups}
    return direct, alias


def verify_prior():
    observation = {}
    for name in ['gate0_sha256.json','gate0_5_sha256.json','gate1_sha256.json',
                 'gate1_raw_data_sha256.json','gate1b_sha256.json']:
        p = ROOT/'manifests'/name
        entries = json.loads(p.read_text())
        mismatches = [rel for rel,digest in entries.items() if sha(ROOT/rel)!=digest]
        assert not mismatches, (name,mismatches)
        observation[name] = {'manifest_sha256':sha(p),'entries':len(entries),'mismatches':mismatches}
    return observation
