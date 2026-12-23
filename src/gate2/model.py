"""Reproducible matrix preparation and calls to established R limma."""
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import OUT, ROOT, annotation, write


def quantile_normalize(x):
    x = np.asarray(x,dtype=float)
    reference = np.sort(x,axis=0).mean(axis=1)
    result = np.empty_like(x)
    for j in range(x.shape[1]):
        # Average reference values over each tied block (not rounded average ranks).
        order = np.argsort(x[:,j],kind='stable')
        _,start,counts = np.unique(x[order,j],return_index=True,return_counts=True)
        block_means = np.add.reduceat(reference,start)/counts
        result[order,j] = np.repeat(block_means,counts)
    return result


def collapse(ids,values,features,tag,samples):
    """Highest pre-collapse mean, then variance, then stable feature ID; log every loss."""
    audit = pd.DataFrame({'feature_id':features,'gene_id':ids})
    audit['mean_expression'] = np.mean(values,axis=1)
    audit['variance'] = np.var(values,axis=1)
    valid = audit.gene_id.notna() & audit.gene_id.ne('')
    audit['mapping_status'] = np.where(valid,'MAPPED','UNMAPPED_OR_AMBIGUOUS')
    ranked = audit[valid].sort_values(['mean_expression','variance','feature_id'],ascending=[False,False,True])
    chosen = ranked.drop_duplicates('gene_id').index
    audit['selected'] = audit.index.isin(chosen)
    audit.loc[valid & ~audit.selected,'mapping_status'] = 'DUPLICATE_LOWER_MEAN_PROBE_OR_LOCUS'
    write(audit,tag+'_mapping_audit.tsv.gz')
    matrix = pd.DataFrame(values[chosen],columns=samples)
    matrix.insert(0,'gene_id',audit.loc[chosen,'gene_id'].to_numpy())
    matrix = matrix.sort_values('gene_id').reset_index(drop=True)
    write(matrix,tag+'_expression.tsv.gz')
    return matrix


def moderate(tag,matrix,meta,contrasts,output,trend):
    write(matrix,tag+'_model_input.tsv.gz')
    write(meta,tag+'_samples.tsv')
    write(pd.DataFrame(contrasts),tag+'_contrasts.tsv')
    subprocess.run(['Rscript',str(ROOT/'src/gate2/moderated.R'),str(OUT/(tag+'_model_input.tsv.gz')),
                    str(OUT/(tag+'_samples.tsv')),str(OUT/(tag+'_contrasts.tsv')),str(OUT/output),
                    str(trend).upper()],check=True)
    result = pd.read_csv(OUT/output,sep='\t')
    symbols = annotation().drop_duplicates('gene_id').set_index('gene_id').symbol
    result['human_symbol'] = result.gene_id.map(symbols).fillna('')
    write(result,output)
    return result


def contrast(name,positive,negative='Control',analysis='all'):
    return {'contrast':name,'positive':positive,'negative':negative,'analysis_set':analysis}


def rank_scores(values,indices):
    ranks = rankdata(values,axis=0)/values.shape[0]
    return ranks[indices].mean(axis=0)
