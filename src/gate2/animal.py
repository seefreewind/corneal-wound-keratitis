"""Three distinct animal comparators; no inference from unresolved mouse libraries."""
import gzip
import re
import tarfile
from collections import defaultdict

import numpy as np
import pandas as pd

from common import RAW, ROOT, save_json, symbol_map, write
from model import collapse, contrast, moderate, quantile_normalize
from soft import load


def orthologs(species):
    if species=='fcatus':
        f = pd.read_csv(ROOT/'results/gate0_5/human_cat_one2one.tsv',sep='\t')
        return f.set_index('cat').human.to_dict()
    if species=='mmusculus':
        p = ROOT/'data/raw/metadata/biomart_v2_hsapiens_mmusculus.tsv'
    else:
        p = ROOT/'data/raw/gate0_5/cat_biomart_hsapiens_fcatus.tsv'
    f = pd.read_csv(p,sep='\t',header=None,names=['human','symbol','target','type'],keep_default_na=False)
    f = f[f.type.eq('ortholog_one2one') & f.target.ne('')].drop_duplicates(['human','target'])
    f = f[~f.human.duplicated(keep=False)&~f.target.duplicated(keep=False)]
    return f.set_index('target').human.to_dict()


def mouse154507():
    with tarfile.open(RAW/'GSE154507_Partek_quantification_annotation.tar.gz') as tar:
        members = tar.getmembers()
        fmt = tar.extractfile(next(m for m in members if m.name.endswith('.fmt'))).read().decode().splitlines()
        start = next(i for i,s in enumerate(fmt) if s.startswith('colgroup '))+1
        genes = fmt[start:]
        tab = pd.read_csv(tar.extractfile(next(m for m in members if m.name.endswith('_Gene_counts'))),sep='\t',header=None)
        a = pd.read_csv(tar.extractfile('annotation.txt'),sep='\t')
    assert len(genes)==25416 and tab.shape==(27,25418) and a.Transcript.tolist()==genes
    sample_labels = tab.iloc[:,0].str.split('_').str[0]
    idx = sample_labels.str.match(r'[ABCD][123]$')
    chosen = tab[idx].copy()
    names = sample_labels[idx].tolist()
    values = chosen.iloc[:,2:].to_numpy(float).T
    assert values.shape==(25416,12) and (values>=0).all()
    cpm = values/values.sum(axis=0)*1e6
    direct,alias = symbol_map('mmusculus')
    native = pd.Series(genes).map(direct).fillna(pd.Series(genes).map(alias))
    hs = native.map(orthologs('mmusculus'))
    keep = (cpm>=1).sum(axis=1)>=3
    matrix = collapse(hs[keep].to_numpy(),np.log2(cpm[keep]+1),np.array(genes)[keep],'gse154507',names)
    audit = pd.DataFrame({'source_symbol':genes,'mouse_id':native,'human_id':hs,'expression_filter_pass':keep})
    write(audit,'gse154507_ortholog_mapping.tsv.gz')
    meta = pd.DataFrame({'sample':names,'group':[{'A':'0h','B':'6h','C':'1d','D':'3d'}[s[0]] for s in names],
                         'animal_independence':'UNRESOLVED_LIBRARY_LEVEL_ONLY'})
    write(meta,'gse154507_samples.tsv')
    x = matrix.set_index('gene_id')
    control = x[[s for s in names if s.startswith('A')]].to_numpy()
    rows = []
    for prefix,time in [('B','6h'),('C','1d'),('D','3d')]:
        infection = x[[s for s in names if s.startswith(prefix)]].to_numpy()
        delta = infection[:,:,None]-control[:,None,:]
        mean = infection.mean(axis=1)-control.mean(axis=1)
        f = pd.DataFrame({'gene_id':x.index,'contrast':time+'_vs_0h','log2FC':mean,
             'min_pair_log2FC':delta.min(axis=(1,2)),'max_pair_log2FC':delta.max(axis=(1,2)),
             'pairs_up':(delta>0).sum(axis=(1,2)),'pairs_down':(delta<0).sum(axis=(1,2)),
             'n_infected_libraries':3,'n_control_libraries':3,'independence':'UNRESOLVED_DESCRIPTIVE_ONLY',
             'transform':'log2(CPM+1); all native genes in library denominators'})
        f['directional_consistency'] = np.where(f.pairs_up==9,'UP_ALL_PAIRS',np.where(f.pairs_down==9,'DOWN_ALL_PAIRS','INCONSISTENT'))
        rows.append(f)
    result = pd.concat(rows,ignore_index=True)
    write(result,'gse154507_mouse_pa_descriptive.tsv.gz')
    save_json('gse154507_summary.json',{'source_features':len(genes),'NL_libraries':12,
        'mapped_mouse_unique':int(native.nunique()),'human_1to1_mapped_features':int(hs.notna().sum()),
        'expressed_source_features':int(keep.sum()),'modeled_unique_human_orthologs':len(matrix),
        'human_mouse_one2one_reference_pairs':len(orthologs('mmusculus')),
        'independence':'unresolved; no inferential testing; source precomputed statistics never used',
        'descriptive_absFC_ge1_allpair_counts':{g:int(((z.log2FC.abs()>=1)&z.directional_consistency.ne('INCONSISTENT')).sum()) for g,z in result.groupby('contrast')}})


def mouse41147():
    records = load('GSE41147')
    platform = next(r['table'] for r in records if r['kind']=='PLATFORM')
    samples = [r for r in records if r['kind']=='SAMPLE' and not r['Sample_title'][0].startswith('Flag')]
    assert len(samples)==6
    tables = [s['table'].set_index('ID_REF').VALUE.astype(float) for s in samples]
    frame = pd.concat(tables,axis=1)
    assert frame.notna().all().all()
    values = frame.to_numpy()
    # GEO processed VALUE is already background-subtracted, quantile-normalized log2 expression.
    processing = samples[0].get('Sample_data_processing',[])
    print('GSE41147 processing',processing,flush=True)
    is_log = np.quantile(values,.99)<50
    transformed = values if is_log else np.log2(np.maximum(quantile_normalize(np.maximum(values,1)),1))
    ann = platform.set_index('ID')
    symbolcol = next(c for c in ['Symbol','SYMBOL','Gene Symbol','GENE_SYMBOL'] if c in ann)
    symbols = ann.reindex(frame.index)[symbolcol].fillna('')
    direct,alias = symbol_map('mmusculus')
    native = symbols.map(direct).fillna(symbols.map(alias))
    hs = native.map(orthologs('mmusculus'))
    names = [s['accession'] for s in samples]
    matrix = collapse(hs.to_numpy(),transformed,frame.index.to_numpy(),'gse41147',names)
    write(pd.DataFrame({'probe_id':frame.index,'source_symbol':symbols.to_numpy(),'mouse_id':native.to_numpy(),'human_id':hs.to_numpy()}),'gse41147_ortholog_mapping.tsv.gz')
    meta = pd.DataFrame({'sample':names,'group':['Control' if s['Sample_title'][0].startswith('Control') else 'PAO1' for s in samples],
                         'replicate_unit':'biological pool; epithelial compartment'})
    result = moderate('gse41147',matrix,meta,[contrast('PAO1_vs_Control','PAO1')],'gse41147_mouse_epi_pa_de.tsv.gz',False)
    save_json('gse41147_summary.json',{'raw_probes':len(frame),'mapped_mouse_unique':int(native.nunique()),
        'mapped_human_features':int(hs.notna().sum()),'unique_human_orthologs':len(matrix),
        'source':'existing sealed GEO SOFT processed per-sample table; downloaded RAW.tar contains platform annotations only',
        'input_already_log2':bool(is_log),'source_processing':processing,
        'compartment':'epithelial microarray fallback','replicate_unit':'3 independent biological pools/group',
        'DEG_FDR05_absFC1':int(((result.FDR<.05)&(result.log2FC.abs()>=1)).sum())})


def cat109806():
    # XLOC bridge derives only from annotation, never from differential-expression statistics.
    diff = pd.read_csv(RAW/'GSE109806_MockVsRalt_gene_exp.diff.gz',sep='\t',usecols=['test_id','gene'])
    infected_annotation = pd.read_csv(RAW/'GSE109806_MockFHVvsRaltFHV_gene_exp.diff.gz',sep='\t',usecols=['test_id','gene'])
    assert diff.equals(infected_annotation)
    gtfnames = defaultdict(set)
    legacy = defaultdict(set)
    with gzip.open(RAW/'GSE109806_transcriptome.gtf.gz','rt') as h:
        for line in h:
            a = dict(re.findall(r'(\w+) "([^"]*)"',line.split('\t',8)[8]))
            if a.get('gene_name'):
                gtfnames[a['gene_id']].add(a['gene_name'])
            for k in ['oId','nearest_ref']:
                if a.get(k,'').startswith('ENSFCA'):
                    legacy[a['gene_id']].add(a[k])
    cat = pd.read_csv(ROOT/'data/raw/gate0_5/cat_biomart_fcatus_genes.tsv',sep='\t',header=None,
                      names=['cat_id','symbol','biotype'],keep_default_na=False)
    symgroups = cat[cat.symbol.ne('')].groupby('symbol').cat_id.unique()
    catsymbol = {s:set(v) for s,v in symgroups.items()}
    bridge = pd.read_csv(RAW/'cat116_transcript_synonym_bridge.tsv',sep='\t',header=None,
                         names=['cat_id','transcript_id','symbol','synonym'],keep_default_na=False)
    bridge_lookup = defaultdict(set)
    for b in bridge.itertuples(index=False):
        for token in [b.transcript_id,b.synonym]:
            if token:
                bridge_lookup[token].add(b.cat_id)
    pairs = orthologs('fcatus')
    assert len(pairs)==15324
    idsset = set(cat.cat_id)
    rows = []
    for row in diff.itertuples(index=False):
        tokens = set(re.split(r'[,;]',str(row.gene)))|gtfnames[row.test_id]
        tokens.discard('-')
        candidates = set()
        evidence = set()
        for token in tokens:
            if token in idsset:
                candidates.add(token)
                evidence.add('CURRENT_STABLE_ID')
            if token in catsymbol:
                candidates.update(catsymbol[token])
                evidence.add('EXACT_CAT_SYMBOL')
            elif token in bridge_lookup:
                candidates.update(bridge_lookup[token])
                evidence.add('CAT116_TRANSCRIPT_OR_SYNONYM')
        for token in legacy[row.test_id]:
            if token in bridge_lookup:
                candidates.update(bridge_lookup[token])
                evidence.add('CURRENT_TRANSCRIPT_EXACT_MATCH')
        cid = next(iter(candidates)) if len(candidates)==1 else ''
        hid = pairs.get(cid,'')
        status = 'HUMAN_1TO1' if hid else 'CAT_ID_NO_HUMAN_1TO1' if cid else 'AMBIGUOUS_CAT_ID' if candidates else 'UNRESOLVED_LEGACY_OR_SYMBOL'
        rows.append({'xloc':row.test_id,'source_gene':row.gene,'gtf_symbols':';'.join(sorted(gtfnames[row.test_id])),
                     'legacy_transcript_ids':';'.join(sorted(legacy[row.test_id])),
                     'ensembl116_cat_candidates':';'.join(sorted(candidates)),'cat_id':cid,'human_id':hid,'mapping_status':status,
                     'reconciliation_evidence':';'.join(sorted(evidence)) if cid else 'NO_UNIQUE_CURRENT_CAT_BRIDGE'})
    audit = pd.DataFrame(rows)
    frames = []
    for prefix,condition in [('MockVsRalt','C1'),('MockFHVvsRaltFHV','C2')]:
        tracking = pd.read_csv(RAW/f'GSE109806_{prefix}_genes.read_group_tracking.txt.gz',sep='\t')
        tracking = tracking[tracking.condition==condition]
        assert set(tracking.replicate)=={0,1,2}
        assert not tracking.duplicated(['tracking_id','replicate']).any()
        p = tracking.pivot(index='tracking_id',columns='replicate',values='FPKM')
        p.columns = [condition+'_'+str(c) for c in p.columns]
        frames.append(p)
    counts = pd.concat(frames,axis=1)
    assert counts.notna().all().all()
    counts = counts.reindex(audit.xloc)
    assert counts.notna().all().all()
    values = counts.to_numpy(float)
    keep = (values>=1).sum(axis=1)>=3
    audit['expression_filter_pass'] = keep
    write(audit,'gse109806_cat_annotation_audit.tsv')
    names = counts.columns.tolist()
    matrix = collapse(audit.loc[keep,'human_id'].to_numpy(),np.log2(values[keep]+1),audit.loc[keep,'xloc'].to_numpy(),'gse109806',names)
    meta = pd.DataFrame({'sample':names,'group':['Control' if n.startswith('C1') else 'FHV1' for n in names],
                         'replicate_unit':'culture replicate; animal independence not established'})
    result = moderate('gse109806',matrix,meta,[contrast('FHV1_DMSO_vs_Mock_DMSO','FHV1')],'gse109806_cat_fhv1_comparator.tsv.gz',True)
    save_json('gse109806_summary.json',{'source_XLOC_loci':len(audit),'mapping_status_counts':audit.mapping_status.value_counts().to_dict(),
       'cat116_unique_resolved_genes':int(audit.loc[audit.cat_id.ne(''),'cat_id'].nunique()),
       'human_1to1_unique_before_expression_filter':int(audit.loc[audit.human_id.ne(''),'human_id'].nunique()),
       'expressed_loci':int(keep.sum()),'modeled_unique_human_orthologs':len(matrix),'human_cat_one2one_pairs':len(pairs),
       'legacy_ID_policy':'Exact release116 cat symbols, transcripts and synonyms; no prefix replacement, coordinate lift-over, or direct human-symbol substitution; unresolved ENSFCAG/ENSFCAT and conflicts quarantined',
       'legacy_bridge_evidence_counts':audit.reconciliation_evidence.value_counts().to_dict(),
       'FPKM_scale_caveat':'C1 controls and C2 infected were normalized in two separate Cuffdiff analyses; shared absolute calibration not established; comparator exploratory',
       'replicates':'3 cultures/group; not independent animals',
       'DEG_FDR05_absFC1':int(((result.FDR<.05)&(result.log2FC.abs()>=1)).sum())})


if __name__=='__main__':
    mouse154507()
    mouse41147()
    cat109806()
