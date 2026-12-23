"""Unadjusted versus covariate-adjusted bulk associations and strict replication rules."""
import subprocess

import numpy as np
import pandas as pd

from common import G2, OUT, ROOT, core_sets, read, save, wound, write


def run_models():
    outputs = []
    for tag in ['gse58291','gse241715']:
        out = OUT/(tag+'_residual_models.tsv.gz')
        subprocess.run(['Rscript',str(ROOT/'src/gate3/residual.R'),str(G2/(tag+'_expression.tsv.gz')),
                        str(OUT/'model_design_matrices.tsv.gz'),tag,str(out)],check=True)
        outputs.append(read(out.name))
    write(pd.concat(outputs,ignore_index=True),'residual_infection_signatures.tsv.gz')


def summarize():
    allf = read('residual_infection_signatures.tsv.gz')
    core = core_sets()['Core_0.5']
    strict = set(wound().index)
    rows,retention,pergene = [],[],[]
    for (tag,c,a),group in allf.groupby(['cohort','contrast','analysis_set']):
        pivot = group.pivot(index='gene_id',columns='model',values=['log2FC','FDR'])
        f = pd.DataFrame(index=pivot.index)
        for model in ['Model0','Model1','Model2','Model2_sens']:
            f[model+'_log2FC'] = pivot['log2FC'][model]
            f[model+'_FDR'] = pivot['FDR'][model]
        f['M0_DEG'] = (f.Model0_FDR<.05)&f.Model0_log2FC.abs().ge(1)
        f['in_wound_core613'] = f.index.isin(core)
        f['in_strict9373'] = f.index.isin(strict)
        for before,after in [('Model0','Model1'),('Model0','Model2'),('Model1','Model2'),('Model0','Model2_sens')]:
            denom = f[before+'_log2FC'].abs()
            f[before+'_to_'+after+'_attenuation_pct'] = 100*(1-f[after+'_log2FC'].abs()/denom.where(denom>1e-8))
            f[after+'_sign_flip_vs_'+before] = np.sign(f[after+'_log2FC'])!=np.sign(f[before+'_log2FC'])
        f['cohort'],f['contrast'],f['analysis_set'] = tag,c,a
        pergene.append(f.reset_index())
        for universe in ['ALL_COHORT_EXPRESSED','STRICT_SHARED_9373']:
            eligible = f if universe=='ALL_COHORT_EXPRESSED' else f[f.in_strict9373]
            for category in ['WOUND_OVERLAPPING','NON_WOUND','ALL_DEGS']:
                z = eligible[eligible.M0_DEG]
                if category!='ALL_DEGS':
                    z = z[z.in_wound_core613.eq(category=='WOUND_OVERLAPPING')]
                for before,after in [('Model0','Model1'),('Model0','Model2'),('Model1','Model2'),('Model0','Model2_sens')]:
                    values = z[before+'_to_'+after+'_attenuation_pct'].dropna()
                    rows.append({'cohort':tag,'contrast':c,'analysis_set':a,'universe':universe,'gene_group':category,
                       'step':before+'_to_'+after,'n_M0_DEGs':len(z),'n_attenuation_evaluable':len(values),
                       'attenuation_median_pct':values.median(),'attenuation_q25_pct':values.quantile(.25),
                       'attenuation_q75_pct':values.quantile(.75),'negative_attenuation_amplification_n':int(values.lt(0).sum()),
                       'sign_flips_n':int(z[after+'_sign_flip_vs_'+before].sum())})
                for model in ['Model0','Model1','Model2','Model2_sens']:
                    for threshold in [.5,1.]:
                        retained = (z[model+'_FDR']<.05)&z[model+'_log2FC'].abs().ge(threshold)&(np.sign(z[model+'_log2FC'])==np.sign(z.Model0_log2FC))
                        deall = (eligible[model+'_FDR']<.05)&eligible[model+'_log2FC'].abs().ge(threshold)
                        retention.append({'cohort':tag,'contrast':c,'analysis_set':a,'universe':universe,'gene_group':category,
                           'model':model,'absFC_threshold':threshold,'M0_DEG_n':len(z),'retained_same_direction_n':int(retained.sum()),
                           'retention_fraction':retained.mean() if len(z) else np.nan,'all_universe_model_DEG_n':int(deall.sum())})
    wide = pd.concat(pergene,ignore_index=True)
    write(wide,'residual_gene_metrics.tsv.gz')
    write(pd.DataFrame(rows),'residual_model_attenuation_summary.tsv')
    write(pd.DataFrame(retention),'residual_DEG_retention.tsv')
    # Frozen, pathogen-aligned primary bacterial/fungal replication pair.
    h = wide[(wide.cohort=='gse58291')&(wide.contrast=='Combined_Infection_vs_Control')&(wide.analysis_set=='trimmed27')].set_index('gene_id')
    v = wide[(wide.cohort=='gse241715')&(wide.contrast=='BacterialFungal_vs_Control')].set_index('gene_id')
    common = h.index.intersection(v.index)
    merged = pd.concat([h.loc[common].add_prefix('discovery_'),v.loc[common].add_prefix('validation_')],axis=1)
    sign = np.sign(merged.discovery_Model2_log2FC)
    eligible = (merged.discovery_Model2_FDR<.05)&(merged.validation_Model2_FDR<.05)
    eligible &= merged.discovery_Model2_log2FC.abs().ge(.5)&merged.validation_Model2_log2FC.abs().ge(.5)
    eligible &= sign.eq(np.sign(merged.validation_Model2_log2FC))
    eligible &= sign.eq(np.sign(merged.discovery_Model0_log2FC))&sign.eq(np.sign(merged.validation_Model0_log2FC))
    merged['replicated_Model2_residual'] = eligible
    merged['low_attenuation_both'] = merged.discovery_Model0_to_Model2_attenuation_pct.le(50)&merged.validation_Model0_to_Model2_attenuation_pct.le(50)
    w = wound()
    effects = ['human_log2FC','macaque_log2FC','mouse_log2FC','mechanical_macaque_D1_log2FC','mechanical_macaque_D3_log2FC','mechanical_mouse_log2FC']
    sterile = w.reindex(common)[effects]
    merged['six_sterile_contexts_measured'] = sterile.notna().all(axis=1)
    merged['maximum_absolute_sterile_FC'] = sterile.abs().max(axis=1)
    merged['minimal_sterile_response_all_six'] = merged.six_sterile_contexts_measured & sterile.abs().lt(.5).all(axis=1)
    merged['in_core613'] = merged.index.isin(core)
    merged['INJURY_ROBUST_INFECTION_ENRICHED'] = eligible & merged.low_attenuation_both & merged.minimal_sterile_response_all_six & ~merged.in_core613
    merged['minimum_replicated_absFC'] = np.minimum(merged.discovery_Model2_log2FC.abs(),merged.validation_Model2_log2FC.abs())
    merged['replication_sign'] = sign
    merged['human_symbol'] = merged.index.map(w.human_symbol.to_dict()).fillna('')
    # Fill symbols for measured genes outside the strict triplet universe without implying sterile absence.
    ann = pd.read_csv(ROOT/'data/raw/gate1/ensembl116_hsapiens_annotation.tsv',sep='\t',header=None,names=['id','symbol','alias','chr','type']).drop_duplicates('id').set_index('id')
    merged.loc[merged.human_symbol.eq(''),'human_symbol'] = merged.index.to_series().map(ann.symbol)
    merged = merged.sort_values(['minimum_replicated_absFC'],ascending=False)
    write(merged.reset_index(),'residual_replication_audit.tsv.gz')
    write(merged[eligible.reindex(merged.index)].reset_index(),'injury_adjusted_replicated_signature.tsv')
    write(merged[merged.INJURY_ROBUST_INFECTION_ENRICHED].reset_index(),'injury_robust_replicated_signature.tsv')
    save('residual_signature_summary.json',{'replication_shared_genes':len(common),
          'replicated_Model2_residual_genes':int(eligible.sum()),
          'strict_injury_robust_genes':int(merged.INJURY_ROBUST_INFECTION_ENRICHED.sum()),
          'requested_top15_strict_available':min(15,int(merged.INJURY_ROBUST_INFECTION_ENRICHED.sum())),
          'inference_scope':'replicated conditional association; covariate collinearity and expression-derived score prevent causal or pathogen-specific interpretation'})


if __name__=='__main__':
    run_models()
    summarize()
