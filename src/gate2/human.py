"""Human infection preprocessing, outlier audit and unadjusted limma comparisons."""
import re

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.decomposition import PCA

from common import RAW, annotation, save_json, symbol_map, write
from model import collapse, contrast, moderate, quantile_normalize
from soft import load


def human58291():
    records = load('GSE58291')
    samples = [r for r in records if r['kind']=='SAMPLE']
    raw = pd.read_csv(RAW/'GSE58291_Non-normalized_data_with_Gene_ID.txt.gz',sep='\t',low_memory=False)
    cols = [c for c in raw if c.endswith('.AVG_Signal')]
    labels = [c.removesuffix('.AVG_Signal') for c in cols]
    assert len(cols)==30 and len(samples)==30
    probes = raw.PROBE_ID.astype(str)
    detected = raw[[s+'.Detection Pval' for s in labels]].to_numpy(float)
    signal = raw[cols].to_numpy(float)
    assert np.isfinite(signal).all() and np.isfinite(detected).all()
    matches = []
    references = []
    # Validate every available sample's identity independently using unchanged detection p-values.
    for i,s in enumerate(samples):
        if 'table' not in s:
            matches.append({'sample':s['accession'],'raw_label':labels[i],'identity_evidence':'INFERRED_POSITION_BETWEEN_27_VERIFIED_ORDERED_ARRAYS'})
            continue
        tab = s['table'].set_index('ID_REF')
        common = probes.isin(tab.index)
        p = tab.loc[probes[common],'Detection.Pval'].to_numpy(float)
        errors = np.mean(np.abs(detected[common]-p[:,None]),axis=0)
        best = int(np.argmin(errors))
        assert best==i and errors[best]<1e-6,(s['accession'],i,best,errors[best])
        matches.append({'sample':s['accession'],'raw_label':labels[i],'identity_evidence':'DETECTION_VECTOR_EXACT_MATCH','mean_abs_detection_difference':errors[best]})
        references.append((s['accession'],tab))
    write(pd.DataFrame(matches),'gse58291_array_identity_audit.tsv')
    groups = [('Bacterial' if 'bacter' in s['Sample_title'][0].lower() else 'Fungal' if 'fungal' in s['Sample_title'][0].lower() else 'Control') for s in samples]
    original_excluded = [any('outlier' in v.lower() for v in s.get('Sample_description',[])) for s in samples]
    names = [s['accession'] for s in samples]
    # Filter measurable features before mapping, same universe for full and trimmed sensitivity.
    keep = ((detected<0.01)&(signal>0)).sum(axis=1)>=3
    # No unprovided negative-control beads or invented normexp background model.
    # Floor background/nonpositive intensities at 1; detection filter removes unexpressed background.
    log_raw = np.log2(np.maximum(signal,1))
    normalized = np.log2(np.maximum(quantile_normalize(np.maximum(signal,1)),1))
    corr = np.corrcoef(normalized[keep].T)
    pcs = PCA(n_components=5,svd_solver='full').fit_transform(normalized[keep].T)
    # Objective outlier score uses within-group correlation distance and within-group PC distance.
    q = pd.DataFrame({'sample':names,'raw_label':labels,'group':groups,'original_excluded':original_excluded,
                      'detection_rate_p01':(detected<.01).mean(axis=0),'raw_min':signal.min(axis=0),
                      'raw_log2_q10':np.quantile(log_raw,.1,axis=0),'raw_log2_median':np.median(log_raw,axis=0),
                      'raw_log2_q90':np.quantile(log_raw,.9,axis=0),'raw_nonpositive_fraction':(signal<=0).mean(axis=0)})
    for j in range(5):
        q[f'PC{j+1}'] = pcs[:,j]
    for g in set(groups):
        idx = np.flatnonzero(np.array(groups)==g)
        q.loc[idx,'within_group_median_correlation'] = [np.median(corr[k,np.setdiff1d(idx,[k])]) for k in idx]
        center = np.median(pcs[idx],axis=0)
        q.loc[idx,'within_group_PC_distance'] = np.linalg.norm(pcs[idx]-center,axis=1)
    q['objective_outlier_score'] = np.nan
    for g,rows in q.groupby('group'):
        a = rows.within_group_PC_distance
        b = 1-rows.within_group_median_correlation
        az = (a-a.median())/max(float((a-a.median()).abs().median())*1.4826,1e-9)
        bz = (b-b.median())/max(float((b-b.median()).abs().median())*1.4826,1e-9)
        q.loc[rows.index,'objective_outlier_score'] = (az+bz)/2
    q['within_group_extremeness_rank'] = q.groupby('group').objective_outlier_score.rank(ascending=False,method='first').astype(int)
    q['objective_top_one_per_group'] = q.within_group_extremeness_rank.eq(1)
    q['objective_clear_outlier'] = q.objective_top_one_per_group & q.objective_outlier_score.ge(3)
    link = linkage(pdist(normalized[keep].T,metric='correlation'),method='average')
    order = leaves_list(link)
    q['hierarchical_leaf_order'] = pd.Series(np.arange(30),index=order).reindex(q.index).to_numpy()
    write(pd.DataFrame(link,columns=['left','right','correlation_distance','members']),'gse58291_hierarchical_linkage.tsv')
    write(pd.DataFrame(corr,index=names,columns=names).rename_axis('sample').reset_index(),'gse58291_sample_correlations.tsv')
    # Historical three exclusions are now accession-resolved; use these as primary with explicit QC support audit.
    # The full30 sensitivity remains co-reported, including when objective rankings disagree.
    q['exclude'] = original_excluded
    assert q.exclude.sum()==3 and q.loc[~q.exclude].group.value_counts().to_dict()=={'Control':12,'Fungal':8,'Bacterial':7}
    q['exclusion_basis'] = np.where(q.exclude,'GEO_EXPLICIT_ORIGINAL_OUTLIER_RECORD','RETAINED')
    write(q,'gse58291_qc_outlier_audit.tsv')
    direct,alias = symbol_map()
    syms = raw.loc[keep,'SYMBOL'].fillna('').astype(str)
    ids = syms.map(direct).fillna(syms.map(alias))
    matrix = collapse(ids.to_numpy(),normalized[keep],probes[keep].to_numpy(),'gse58291',names)
    meta = q[['sample','group','exclude']]
    comps = [('Bacterial_vs_Control','Bacterial','Control'),('Fungal_vs_Control','Fungal','Control'),
             ('Combined_Infection_vs_Control','Bacterial;Fungal','Control'),('Bacterial_vs_Fungal','Bacterial','Fungal')]
    contrasts = [contrast(c,p,n,a) for a in ['trimmed27','full30'] for c,p,n in comps]
    result = moderate('gse58291',matrix,meta,contrasts,'gse58291_de_results.tsv.gz',False)
    sensitivity = []
    for c,_,_ in comps:
        z = result[result.contrast==c].pivot(index='gene_id',columns='analysis_set',values='log2FC')
        sensitivity.append({'contrast':c,'n_genes':len(z),'pearson_log2FC':z.trimmed27.corr(z.full30),
                            'spearman_log2FC':spearmanr(z.trimmed27,z.full30).statistic})
    write(pd.DataFrame(sensitivity),'gse58291_full_vs_trimmed_sensitivity.tsv')
    # Independent normalized GEO sample values cross-check; expected shift because historical filtering differed.
    checks = []
    ix = probes[keep].to_numpy()
    for sample,tab in references:
        j = names.index(sample)
        use = pd.Index(ix).intersection(tab.index)
        source = tab.loc[use,'VALUE'].to_numpy(float)
        our = pd.Series(normalized[keep,j],index=ix).loc[use].to_numpy()
        checks.append({'sample':sample,'n_common_probes':len(use),'spearman_with_GEO_normalized':spearmanr(source,our).statistic})
    write(pd.DataFrame(checks),'gse58291_normalized_reference_crosscheck.tsv')
    save_json('gse58291_preprocessing.json',{'raw_probes':len(raw),'detected_probes':int(keep.sum()),'mapped_unique_genes':len(matrix),
       'normalization':'linear quantile normalization across all 30 arrays then log2; signal floor 1; detection p<.01 in >=3 arrays',
       'background_limitation':'negative control bead intensities unavailable; no normexp background correction; nonpositive signal floored to 1',
       'primary_exclusions':q.loc[q.exclude,'sample'].tolist(),'objective_clear_outliers':q.loc[q.objective_clear_outlier,'sample'].tolist(),
       'objective_top_one_per_group':q.loc[q.objective_top_one_per_group,'sample'].tolist(),
       'original_exclusions_independently_supported':bool(q.loc[q.exclude,'objective_clear_outlier'].all()),
       'sensitivity_normalization':'identical full30 quantile target, expression filter and probe choice for both model sets; isolates sample-removal effect'})


def human241715():
    raw = pd.read_csv(RAW/'GSE241715_normal_data.csv.gz',keep_default_na=False)
    cols = [c for c in raw if re.fullmatch(r'(Control|Keratoconus|Viral|Bacterial_fungal)_S\d+',c)]
    assert len(cols)==21 and len(set(cols))==21
    values = raw[cols].to_numpy(float)
    assert np.isfinite(values).all() and (values>=0).all()
    direct,alias = symbol_map()
    annids = set(annotation().gene_id)
    ids = raw.Symbol.map(direct).fillna(raw.Symbol.map(alias))
    # Stable current source ID fallback is unambiguous and audited (symbols can be renamed).
    source = raw.ENSEMBL.str.split('.').str[0]
    conflict = ids.notna() & source.isin(annids) & ids.ne(source)
    ids = ids.mask(conflict)
    fallback = ids.isna() & source.isin(annids) & ~conflict
    ids.loc[fallback] = source[fallback]
    # Restrict to measured genes before moderation: normalized >=1 in at least 3 patients.
    keep = (values>=1).sum(axis=1)>=3
    audit = pd.DataFrame({'feature_id':raw.Symbol,'source_ensembl':source,'mapped_gene_id':ids,
                          'symbol_stable_id_conflict':conflict,'stable_id_fallback':fallback,'expression_filter_pass':keep})
    write(audit,'gse241715_symbol_reconciliation.tsv.gz')
    matrix = collapse(ids[keep].to_numpy(),np.log2(values[keep]+1),raw.index[keep].astype(str).to_numpy(),'gse241715',cols)
    groups = [c.rsplit('_S',1)[0] for c in cols]
    groups = ['HSV' if g=='Viral' else 'BacterialFungal' if g=='Bacterial_fungal' else g for g in groups]
    meta = pd.DataFrame({'sample':cols,'group':groups})
    contrasts = [contrast('BacterialFungal_vs_Control','BacterialFungal'),contrast('HSV_vs_Control','HSV'),
                 contrast('Combined_Infection_vs_Control','BacterialFungal;HSV'),contrast('Keratoconus_vs_Control','Keratoconus')]
    moderate('gse241715',matrix,meta,contrasts,'gse241715_de_results.tsv.gz',True)
    save_json('gse241715_column_audit.json',{'sample_columns':cols,'sample_column_count':21,
       'excluded_derived_columns':[c for c in raw if c.startswith(('mean_','log2FC_','padj_'))],
       'raw_features':len(raw),'expression_filter_pass':int(keep.sum()),'unique_modeled_genes':len(matrix),
       'symbol_stable_id_conflicts':int(conflict.sum()),'transform':'log2(DESeq2-normalized + 1)',
       'model':'limma eBayes trend=TRUE; no DESeq2 refitting','HSV_caveat':'2 active / 3 inactive; patient-level activity labels not resolved in public table'})


if __name__=='__main__':
    human58291()
    human241715()
