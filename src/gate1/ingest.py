"""Sparse chunked parsing, verified sample labels, and identifier audits."""
import csv
import gzip
import json
from collections import Counter, defaultdict

import anndata as ad
import numpy as np
import pandas as pd
import requests
from scipy import io, sparse

from common import LOG, OUT, RAW, ROOT


def annotations(species):
    path = RAW/f'ensembl116_{species}_annotation.tsv'
    attrs = ['ensembl_gene_id','external_gene_name','external_synonym','chromosome_name','gene_biotype']
    if not path.exists():
        xml = '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="'+species+'_gene_ensembl" interface="default">'+''.join(f'<Attribute name="{a}" />' for a in attrs)+'</Dataset></Query>'
        r = requests.get('https://jun2026.archive.ensembl.org/biomart/martservice',params={'query':xml},timeout=180)
        r.raise_for_status()
        assert 'ERROR' not in r.text[:1000]
        path.write_bytes(r.content)
        path.with_suffix('.provenance.json').write_text(json.dumps({'url':r.url,'headers':dict(r.headers)},indent=2))
    return pd.read_csv(path,sep='\t',names=attrs,keep_default_na=False)


def symbol_map(features,species,dataset,allow_synonym=False):
    ann = annotations(species)
    by_symbol, by_synonym = defaultdict(set),defaultdict(set)
    ids = set(ann.ensembl_gene_id)
    mito = set(ann.loc[ann.chromosome_name=='MT','ensembl_gene_id'])
    for r in ann.itertuples(index=False):
        if r.external_gene_name:
            by_symbol[r.external_gene_name].add(r.ensembl_gene_id)
        if r.external_synonym:
            by_synonym[r.external_synonym].add(r.ensembl_gene_id)
    duplicates = Counter(features)
    audit = []
    for i,feature in enumerate(features):
        stem = feature.split('.')[0] if feature.startswith('ENS') else feature
        hits = set()
        if feature.endswith('_p'):
            status = 'P_SUFFIX_QUARANTINED'
        elif stem in ids:
            hits, status = {stem},'DIRECT_STABLE_ID'
        elif stem in by_symbol:
            hits, status = by_symbol[stem],'DIRECT_SYMBOL'
        elif allow_synonym and stem in by_synonym:
            hits, status = by_synonym[stem],'SYNONYM'
        else:
            status = 'UNMAPPED'
        if len(hits)>1:
            status = 'AMBIGUOUS_SYMBOL'
        if duplicates[feature]>1:
            status += '_DUPLICATE_FEATURE'
        identifier = next(iter(hits)) if len(hits)==1 and duplicates[feature]==1 else ''
        audit.append({'dataset':dataset,'species':species,'feature_index':i,'native_feature':feature,'mapping_status':status,
                      'ensembl_id':identifier,'candidate_ids':'|'.join(sorted(hits)), 'uppercase_symbol':feature==feature.upper(),
                      'is_mt':identifier in mito or feature.upper().startswith('MT-')})
    frame = pd.DataFrame(audit)
    duplicate_ids = frame.ensembl_id.ne('') & frame.ensembl_id.duplicated(keep=False)
    frame.loc[duplicate_ids,'mapping_status'] = 'MULTIPLE_FEATURES_TO_SAME_ID_QUARANTINED'
    frame.loc[duplicate_ids,'ensembl_id'] = ''
    if dataset=='GSE146276' and species=='mfascicularis':
        frame.to_csv(OUT/'macaque_symbol_mapping_audit.tsv',sep='\t',index=False)
    if dataset=='GSE247392':
        frame.to_csv(OUT/'gse247392_symbol_audit.tsv',sep='\t',index=False)
    frame.to_csv(OUT/f'{dataset}_{species}_feature_audit.tsv',sep='\t',index=False)
    return frame


def dense_csv(path):
    chunks,features = [],[]
    with gzip.open(path,'rt') as f:
        cells = next(csv.reader([f.readline()]))[1:]
    for chunk in pd.read_csv(path,index_col=0,chunksize=256):
        values = chunk.to_numpy(dtype=np.float32)
        assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
        chunks.append(sparse.csr_matrix(values))
        features.extend(chunk.index.astype(str))
    return sparse.vstack(chunks,format='csr').T.tocsr(),features,cells


def transpose_text(path):
    chunks,cells = [],[]
    genes = None
    for chunk in pd.read_csv(path,sep=r'\s+',index_col=0,chunksize=256):
        if genes is None:
            genes = chunk.columns.astype(str).tolist()
        values = chunk.to_numpy(dtype=np.float32)
        assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
        chunks.append(sparse.csr_matrix(values))
        cells.extend(chunk.index.astype(str))
    return sparse.vstack(chunks,format='csr'),genes,cells


def save(x,features,cells,gse,species,library,condition):
    audit_path = OUT/f'{gse}_{species}_feature_audit.tsv'
    if audit_path.exists():
        audit = pd.read_csv(audit_path,sep='\t',keep_default_na=False)
        assert audit.native_feature.tolist()==features
    else:
        audit = symbol_map(features,species,gse,gse=='GSE247392')
    obj = ad.AnnData(x,obs=pd.DataFrame(index=[library+':'+c for c in cells]),var=pd.DataFrame(index=[f'f{i}' for i in range(len(features))]))
    obj.obs['barcode'] = cells
    obj.obs['library'] = library
    obj.obs['condition'] = condition
    obj.obs['dataset'] = gse
    obj.obs['species'] = species
    obj.var['native_feature'] = features
    obj.var['symbol_upper'] = [s.upper() for s in features]
    obj.var['ensembl_id'] = audit.ensembl_id.to_numpy()
    obj.var['mt'] = audit.is_mt.to_numpy(dtype=bool)
    obj.write_h5ad(OUT/f'{library}_counts.h5ad',compression='gzip')
    LOG.info('Ingested %s: %d cells x %d features',library,obj.n_obs,obj.n_vars)


def main():
    inventory = json.loads((OUT/'download_inventory.json').read_text())
    with (ROOT/'results/gate0/gsm_audit_GSE146276.tsv').open() as f:
        metadata = {r['GSM']:r for r in csv.DictReader(f,delimiter='\t')}
    sp = {'Mus musculus':'mmusculus','Macaca fascicularis':'mfascicularis','Homo sapiens':'hsapiens'}
    for row in inventory:
        if row['GSE']!='GSE146276':
            continue
        gsm = row['accession']
        if (OUT/f'{gsm}_counts.h5ad').exists():
            continue
        x,features,cells = dense_csv(RAW/row['filename'])
        condition = 'D1' if '24 hours' in metadata[gsm]['characteristics_ch1'] else 'D0'
        save(x,features,cells,'GSE146276',sp[metadata[gsm]['organism_ch1']],gsm,condition)
    for gsm in sorted({r['accession'] for r in inventory if r['GSE']=='GSE276184'}):
        if (OUT/f'{gsm}_counts.h5ad').exists():
            continue
        files = [r for r in inventory if r['accession']==gsm]
        def get(suffix):
            return next(RAW/r['filename'] for r in files if r['filename'].endswith(suffix))
        features = pd.read_csv(get('features.tsv.gz'),sep='\t',header=None)
        with gzip.open(get('matrix.mtx.gz'),'rb') as f:
            x = io.mmread(f).T.tocsr().astype(np.float32)
        cells = pd.read_csv(get('barcodes.tsv.gz'),header=None)[0].tolist()
        native = features[0].astype(str).tolist()
        condition = 'D'+get('matrix.mtx.gz').name.split('_')[1][0]
        save(x,native,cells,'GSE276184','mfascicularis',gsm,condition)
        # Canonical markers use supplied symbol column even when primary feature IDs are stable IDs.
        obj = ad.read_h5ad(OUT/f'{gsm}_counts.h5ad')
        if features.shape[1]>1:
            obj.var['symbol_upper'] = features[1].astype(str).str.upper().to_numpy()
            obj.var['native_symbol'] = features[1].astype(str).to_numpy()
        obj.write_h5ad(OUT/f'{gsm}_counts.h5ad',compression='gzip')
    if not (OUT/'GSE247392_ingest_complete.json').exists():
        x,features,cells = transpose_text(RAW/'GSE247392_Cornea_count_matrix.txt.gz')
        meta = pd.read_csv(RAW/'GSE247392_Cornea_metadata.txt.gz',sep=r'\s+',index_col=0).T
        assert set(cells)==set(meta.index)
        assert set(meta['orig.ident'])=={'ctrl_UW','ctrl_W'}
        for condition,gsm,prefix in [('D0','GSM7888506','ctrl_UW_'),('D1','GSM7888507','injured_W_')]:
            label = 'ctrl_UW' if condition=='D0' else 'ctrl_W'
            mask = meta.loc[cells,'orig.ident'].to_numpy()==label
            save(x[mask],features,np.array(cells)[mask].tolist(),'GSE247392','mmusculus',gsm,condition)
            obj = ad.read_h5ad(OUT/f'{gsm}_counts.h5ad')
            col = 'doublet'
            if col in meta:
                obj.obs['supplied_doublet'] = meta.loc[obj.obs.barcode,col].astype(str).to_numpy()
            obj.write_h5ad(OUT/f'{gsm}_counts.h5ad',compression='gzip')
        (OUT/'GSE247392_ingest_complete.json').write_text(json.dumps({'cells':len(cells),'features':len(features),'metadata_fields':meta.columns.tolist()},indent=2))
    (OUT/'INGEST_COMPLETE.json').write_text(json.dumps({'expected_libraries':20,'libraries':sorted(p.stem for p in OUT.glob('GSM*_counts.h5ad') if not p.name.startswith('._'))},indent=2))


if __name__=='__main__':
    main()
