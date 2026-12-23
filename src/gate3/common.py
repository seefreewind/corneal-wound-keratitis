"""Gate 3 immutable inputs and fixed design definitions."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results/gate3'
G1 = ROOT/'results/gate1'
G2 = ROOT/'results/gate2'
SEED = 314159
PRIMARY_COVARIATES = ['B_Neutrophil_Myeloid','B_Tcell_Lymphoid']
MODELS = {'Model0':[], 'Model1':PRIMARY_COVARIATES,
          'Model2':PRIMARY_COVARIATES+['WoundScore_Core613'],
          'Model2_sens':PRIMARY_COVARIATES+['WoundScore_Core613','B_Epithelium','B_Stroma']}


def read(name,folder=OUT):
    return pd.read_csv(folder/name,sep='\t',keep_default_na=True,low_memory=False)


def write(frame,name):
    frame.to_csv(OUT/name,sep='\t',index=False)


def save(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):
            h.update(b)
    return h.hexdigest()


def wound():
    f = read('cross_species_wound_program_tiers.tsv',G1).set_index('hsapiens')
    for c in [x for x in f if x.endswith('_log2FC')]:
        f[c] = pd.to_numeric(f[c],errors='coerce')
    assert len(f)==9373 and f.index.is_unique
    assert f.primary_tier.eq('Tier_1B').sum()==151 and f.primary_tier.eq('Tier_1A').sum()==462
    return f


def core_sets():
    f = wound()
    sets = {'Tier_1B':set(f.index[f.primary_tier=='Tier_1B']),
            'Tier_1A':set(f.index[f.primary_tier=='Tier_1A'])}
    for t,n in [(.25,1351),(.5,613),(1.,94)]:
        s = set(f.index[f[f'tier_at_{t}'].isin(['Tier_1A','Tier_1B'])])
        assert len(s)==n
        sets[f'Core_{t}'] = s
    sets['Core_467_replicated'] = set(f.index[f.primary_tier.isin(['Tier_1A','Tier_1B'])&~f.mechanical_support_pool_only])
    assert len(sets['Core_467_replicated'])==467
    return sets


def bh(frame,p='p_value',out='FDR'):
    frame[out] = np.nan
    ix = frame[p].notna() & np.isfinite(frame[p])
    if ix.any():
        frame.loc[ix,out] = false_discovery_control(frame.loc[ix,p].to_numpy())
    return frame


def contexts():
    out = []
    for tag in ['gse58291','gse241715']:
        f = read(tag+'_de_results.tsv.gz',G2)
        if tag=='gse58291':
            f = f[f.contrast!='Bacterial_vs_Fungal']
        out.extend((tag,c,a,z.set_index('gene_id')) for (c,a),z in f.groupby(['contrast','analysis_set']))
    return out
