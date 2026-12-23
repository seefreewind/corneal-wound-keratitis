"""Independent within-dataset QC, unsupervised clustering and marker annotation."""
import gc
import json

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from common import COMPARTMENTS, LOG, OUT, SEED, STATES


def marker_scores(obj, panels,standardize=True):
    # Gene-standardized log1p(CP10K) marker scores, no differential-expression tests.
    symbols = obj.var.symbol_upper.to_numpy()
    scores = []
    for markers in panels.values():
        indices = np.flatnonzero(np.isin(symbols,markers))
        if not len(indices):
            scores.append(np.full(obj.n_obs,-10.0))
            continue
        x = obj.X[:,indices].toarray()
        if standardize:
            sd = x.std(axis=0)
            x = (x-x.mean(axis=0))/np.maximum(sd,0.2)
        scores.append(x.mean(axis=1))
    return pd.DataFrame(np.array(scores).T,index=obj.obs_names,columns=list(panels))


def qc(path):
    sc.settings.n_jobs = 2
    obj = ad.read_h5ad(path)
    library = str(obj.obs.library.iloc[0])
    dst = OUT/f'{library}_qc.h5ad'
    summary_path = OUT/f'{library}_qc_summary.json'
    if dst.exists() and summary_path.exists():
        previous = json.loads(summary_path.read_text())
        if previous.get('doublet_status')=='AUTOMATIC_THRESHOLD' and previous.get('count_feature_policy')=='ALL_NATIVE_FEATURES_RETAINED':
            return
    x = obj.X
    totals = np.asarray(x.sum(axis=1)).ravel()
    genes = np.asarray((x>0).sum(axis=1)).ravel()
    mt = np.asarray(x[:,obj.var.mt.to_numpy()].sum(axis=1)).ravel()/np.maximum(totals,1)*100
    obj.obs['total_counts'] = totals
    obj.obs['n_genes_by_counts'] = genes
    obj.obs['pct_counts_mt'] = mt
    # Fixed broad thresholds; empirical distributions remain fully saved for audit.
    high = min(10000,max(8000,float(np.quantile(genes,0.995))))
    keep = (genes>=300)&(genes<=high)&(mt<=20)&(totals>0)
    summary = {'library':library,'dataset':str(obj.obs.dataset.iloc[0]),'species':str(obj.obs.species.iloc[0]),
               'condition':str(obj.obs.condition.iloc[0]),'pre_cells':obj.n_obs,'min_genes':300,'max_genes':high,'max_pct_mt':20,
               'pre_median_umi':float(np.median(totals)), 'pre_median_genes':float(np.median(genes)), 'pre_median_pct_mt':float(np.median(mt))}
    obj.obs['basic_qc_pass'] = keep
    obj.obs.to_csv(OUT/f'{library}_cell_qc.tsv.gz',sep='\t')
    obj = obj[keep].copy()
    summary['count_feature_policy'] = 'ALL_NATIVE_FEATURES_RETAINED'
    LOG.info('Scrublet %s (%d retained before doublets)',library,obj.n_obs)
    try:
        sc.pp.scrublet(obj,random_state=SEED,n_prin_comps=min(30,obj.n_obs-2),expected_doublet_rate=0.06,verbose=False)
        predicted = obj.obs.predicted_doublet.to_numpy(dtype=bool)
        summary['doublet_status'] = 'AUTOMATIC_THRESHOLD'
    except (ValueError,RuntimeError) as exc:
        summary['doublet_status'] = 'FAILED_'+str(exc)[:200]
        predicted = np.zeros(obj.n_obs,dtype=bool)
        obj.obs['doublet_score'] = -1.0
        obj.obs['predicted_doublet'] = False
    summary['predicted_doublets'] = int(predicted.sum())
    if 'supplied_doublet' in obj.obs:
        summary['supplied_doublet_labels'] = json.dumps(obj.obs.supplied_doublet.value_counts().to_dict())
        supplied = obj.obs.supplied_doublet.astype(str).str.lower().str.contains('doublet|true|^1$') & ~obj.obs.supplied_doublet.astype(str).str.lower().str.contains('singlet|false')
        summary['supplied_predicted_agreement'] = float((supplied.to_numpy()==predicted).mean())
        pd.crosstab(obj.obs.supplied_doublet,obj.obs.predicted_doublet).to_csv(OUT/f'{library}_doublet_crosscheck.tsv',sep='\t')
    obj = obj[~predicted].copy()
    summary.update({'post_cells':obj.n_obs,'post_median_umi':float(obj.obs.total_counts.median()),
                    'post_median_genes':float(obj.obs.n_genes_by_counts.median()),'post_median_pct_mt':float(obj.obs.pct_counts_mt.median())})
    obj.write_h5ad(dst,compression='gzip')
    (OUT/f'{library}_qc_summary.json').write_text(json.dumps(summary,indent=2))
    del obj
    gc.collect()


def label_clusters(obj,gse,species):
    comp_scores = marker_scores(obj,COMPARTMENTS,standardize=False)
    cluster_comp = comp_scores.groupby(obj.obs.leiden,observed=True).mean()
    assignments = {}
    for cluster,row in cluster_comp.iterrows():
        ranked = row.sort_values(ascending=False)
        assignments[cluster] = ranked.index[0] if ranked.iloc[0]>0.2 and ranked.iloc[0]-ranked.iloc[1]>=0.1 else 'Unresolved'
    # Marker-review amendment: keratin-rich ambient/mixed signals must not override
    # coherent leukocyte or endothelial lineage markers. No wound effects were used.
    detection = {}
    for gene in ['PTPRC','CD3E','CD68','ADGRE1','LY6G','SLC4A11','COL8A2']:
        ids = np.flatnonzero(obj.var.symbol_upper.to_numpy()==gene)
        values = np.asarray(obj.X[:,ids].sum(axis=1)).ravel() if len(ids) else np.zeros(obj.n_obs)
        detection[gene] = values>0
    fractions = pd.DataFrame(detection,index=obj.obs_names).groupby(obj.obs.leiden,observed=True).mean()
    for cluster,row in fractions.iterrows():
        immune = row.PTPRC>=0.25 and (row.CD3E>=0.1 or row.CD68>=0.25 or row.ADGRE1>=0.15 or row.LY6G>=0.1)
        if immune:
            assignments[cluster] = 'Immune'
        elif row.SLC4A11>=0.25 and row.COL8A2>=0.25:
            assignments[cluster] = 'Endothelium'
    fractions['assigned_compartment'] = pd.Series(assignments)
    fractions.to_csv(OUT/f'{gse}_{species}_lineage_guard_audit.tsv',sep='\t')
    obj.obs['compartment'] = obj.obs.leiden.astype(str).map(assignments).astype(str)
    cluster_comp['assigned_compartment'] = pd.Series(assignments)
    cluster_comp.to_csv(OUT/f'{gse}_{species}_compartment_marker_scores.tsv',sep='\t')
    # Epithelial states inferred within epithelial cells only, avoiding lineage-driven score shifts.
    obj.obs['state'] = 'Non_epithelial'
    epi_mask = obj.obs.compartment=='Epithelium'
    epi = obj[epi_mask].copy()
    if epi.n_obs:
        state_scores = marker_scores(epi,STATES)
        means = state_scores.groupby(epi.obs.leiden,observed=True).mean()
        state_assign = {}
        for cluster,row in means.iterrows():
            if row.Proliferating_TAC>0.5 and row.Proliferating_TAC>=row.max()-0.1:
                state_assign[cluster] = 'Proliferating_TAC'
            else:
                r = row.drop('Proliferating_TAC').sort_values(ascending=False)
                state_assign[cluster] = r.index[0] if r.iloc[0]>0.0 and r.iloc[0]-r.iloc[1]>0.05 else 'Unresolved_epithelial'
        obj.obs.loc[epi.obs_names,'state'] = epi.obs.leiden.astype(str).map(state_assign).astype(str)
        means['assigned_state'] = pd.Series(state_assign)
        means.to_csv(OUT/f'{gse}_{species}_state_marker_scores.tsv',sep='\t')
    return epi_mask,int(epi.n_obs)


def annotate(gse,species,paths):
    dst = OUT/f'{gse}_{species}_annotated.h5ad'
    if dst.exists():
        return
    parts = [ad.read_h5ad(p) for p in paths]
    # Native features are identical in an accession/species; retain original var metadata.
    obj = ad.concat(parts,join='outer',merge='first')
    del parts
    gc.collect()
    obj.layers['counts'] = sparse.csr_matrix(obj.X,copy=True)
    sc.pp.normalize_total(obj,target_sum=10000)
    sc.pp.log1p(obj)
    sc.pp.highly_variable_genes(obj,flavor='seurat',n_top_genes=2000)
    sc.pp.pca(obj,n_comps=30,random_state=SEED)
    sc.pp.neighbors(obj,n_neighbors=15,n_pcs=30,random_state=SEED)
    sc.tl.leiden(obj,resolution=0.6,random_state=SEED,flavor='igraph',n_iterations=2,directed=False)
    epi_mask,epi_count = label_clusters(obj,gse,species)
    obj.obs.to_csv(OUT/f'{gse}_{species}_cell_annotations.tsv.gz',sep='\t')
    assert np.equal(obj.layers['counts'].data,np.floor(obj.layers['counts'].data)).all(), 'Pseudobulk layer must retain native integer counts'
    obj.write_h5ad(dst,compression='gzip')
    obj[epi_mask].write_h5ad(OUT/f'{gse}_{species}_epithelium.h5ad',compression='gzip')
    LOG.info('Annotated %s %s: %d total, %d epithelial; %s',gse,species,obj.n_obs,epi_count,obj.obs.state.value_counts().to_dict())
    del obj
    gc.collect()


def main():
    sc.settings.n_jobs = 2
    for path in sorted(OUT.glob('GSM*_counts.h5ad')):
        if not path.name.startswith('._'):
            qc(path)
    summaries = [json.loads(p.read_text()) for p in OUT.glob('GSM*_qc_summary.json') if not p.name.startswith('._')]
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT/'qc_summary_by_library.tsv',sep='\t',index=False)
    for (gse,species),group in summary.groupby(['dataset','species']):
        annotate(gse,species,[OUT/f'{library}_qc.h5ad' for library in group.library])


if __name__=='__main__':
    main()
