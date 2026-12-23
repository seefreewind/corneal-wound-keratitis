"""Review tables and diagnostics drawn solely from computed Gate 3 outputs."""
import numpy as np
import pandas as pd

from common import read, save, write


def run():
    scores = read('sample_wound_scores.tsv')
    separation = []
    for tag,cohort in scores.groupby('cohort'):
        for analysis in (['full30','trimmed27'] if tag=='gse58291' else ['all']):
            subset = cohort if analysis!='trimmed27' else cohort[~cohort.excluded_from_primary]
            for group,z in subset.groupby('group'):
                for signature in ['WoundScore_Core613','WoundScore_Tier1B','WoundScore_Tier1A']:
                    separation.append({'cohort':tag,'analysis_set':analysis,'group':group,'signature':signature,
                        'n_samples':len(z),'mean':z[signature].mean(),'median':z[signature].median(),'SD':z[signature].std(ddof=1)})
    write(pd.DataFrame(separation),'wound_score_group_separation.tsv')
    overlap = read('infection_wound_overlap_summary.tsv')
    bounds = read('overlap_sensitivity_bounds.tsv')
    main = overlap[(overlap.direction=='Total')&(overlap.target=='Core_0.5')].copy()
    extra = bounds[bounds.direction=='Total'].pivot(index=['cohort','contrast','analysis_set'],columns='target',values='overlap_pct')
    main = main.set_index(['cohort','contrast','analysis_set']).join(extra.add_suffix('_overlap_pct')).reset_index()
    write(main,'headline_overlap_and_bounds.tsv')
    audit = read('model_collinearity_audit.tsv')
    summary = []
    for key,z in audit.groupby(['cohort','contrast','analysis_set','model']):
        v = z[z.audit_type=='VIF']
        r = z[z.audit_type=='CORRELATION']
        summary.append(dict(zip(['cohort','contrast','analysis_set','model'],key),
              max_VIF=v.value.max(),VIF_over5_n=int(v.flag.sum()),
              infection_group_VIF=float(v.loc[v.variable_1=='Infection_Group','value'].iloc[0]),
              maximum_absolute_pair_correlation=r.value.abs().max() if len(r) else 0.,
              correlation_over_0_85_n=int(r.flag.sum()),design_rank=int(z.design_rank.iloc[0]),
              design_columns=int(z.design_columns.iloc[0]),condition_number=z.condition_number.iloc[0]))
    summary = pd.DataFrame(summary)
    write(summary,'model_collinearity_summary.tsv')
    retained = read('residual_DEG_retention.tsv')
    retained = retained[(retained.universe=='ALL_COHORT_EXPRESSED')&(retained.gene_group=='ALL_DEGS')&retained.absFC_threshold.eq(1)]
    write(retained,'all_gene_model_retention_summary.tsv')
    observed = read('residual_replication_audit.tsv.gz')
    save('gate3_observed_summary.json',{'overlap_contexts':len(main),'main_overlap_rows':len(overlap),'sensitivity_rows':len(bounds),
         'Model2_max_VIF':float(summary.loc[summary.model=='Model2','max_VIF'].max()),
         'Model2_contexts_VIF_gt5':int((summary.loc[summary.model=='Model2','max_VIF']>5).sum()),
         'Model2_contexts':int(summary.model.eq('Model2').sum()),
         'replicated_Model2_genes':int(observed.replicated_Model2_residual.sum()),
         'strict_injury_robust_genes':int(observed.INJURY_ROBUST_INFECTION_ENRICHED.sum()),
         'all_designs_full_rank':bool(summary.design_rank.eq(summary.design_columns).all()),
         'negative_attenuation_values_retained':True,'phase4_started':False})
    assert np.isfinite(summary.max_VIF).all()


if __name__=='__main__':
    run()
