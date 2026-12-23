"""Collect observed effects and gate checks without tuning analyses to expected biology."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import OUT, save_json, write


def run():
    counts = []
    for tag in ['gse58291','gse241715','gse41147','gse109806']:
        name = {'gse58291':'gse58291_de_results.tsv.gz','gse241715':'gse241715_de_results.tsv.gz',
                'gse41147':'gse41147_mouse_epi_pa_de.tsv.gz','gse109806':'gse109806_cat_fhv1_comparator.tsv.gz'}[tag]
        f = pd.read_csv(OUT/name,sep='\t')
        for (c,a),z in f.groupby(['contrast','analysis_set']):
            sig = (z.FDR<.05)&(z.log2FC.abs()>=1)
            counts.append({'cohort':tag,'contrast':c,'analysis_set':a,'n_genes_tested':len(z),
                'n_case':int(z.n_case.iloc[0]),'n_control':int(z.n_control.iloc[0]),
                'DEG_FDR05_absFC1':int(sig.sum()),'up':int((sig&(z.log2FC>=1)).sum()),'down':int((sig&(z.log2FC<=-1)).sum())})
    write(pd.DataFrame(counts),'de_summary_counts.tsv')
    a = pd.read_csv(OUT/'gse58291_de_results.tsv.gz',sep='\t')
    b = pd.read_csv(OUT/'gse241715_de_results.tsv.gz',sep='\t')
    b = b[b.contrast=='BacterialFungal_vs_Control'].set_index('gene_id').log2FC
    correlations = []
    for (c,analysis),group in a[a.contrast!='Bacterial_vs_Fungal'].groupby(['contrast','analysis_set']):
        x = group.set_index('gene_id').log2FC
        use = x.index.intersection(b.index)
        correlations.append({'discovery_contrast':c,'discovery_set':analysis,'validation_contrast':'BacterialFungal_vs_Control',
                             'common_genes':len(use),'pearson_log2FC':x.loc[use].corr(b.loc[use]),
                             'spearman_log2FC':spearmanr(x.loc[use],b.loc[use]).statistic,
                             'direction_agreement':float((np.sign(x.loc[use])==np.sign(b.loc[use])).mean())})
    write(pd.DataFrame(correlations),'human_cross_cohort_effect_correlations.tsv')
    scores = pd.read_csv(OUT/'human_bulk_deconvolution_scores.tsv',sep='\t')
    concordance = pd.read_csv(OUT/'deconvolution_cross_method_concordance.tsv',sep='\t')
    checks = []
    expected = {'gse58291':{'Bacterial':['B_Neutrophil','B_Myeloid'],'Fungal':['B_Neutrophil','B_Myeloid']},
                'gse241715':{'BacterialFungal':['B_Neutrophil','B_Myeloid'],
                              'HSV':['B_Tcell_Lymphoid','B_IFN_I','B_IFN_II']}}
    for tag,groups in expected.items():
        f = scores[(scores.cohort==tag)&~scores.excluded_from_primary_DE]
        normal = f[f.group=='Control']
        for g,measures in groups.items():
            z = f[f.group==g]
            for measure in measures:
                case,control = z[measure].mean(),normal[measure].mean()
                sd = normal[measure].std(ddof=1)
                d = (case-control)/sd if sd>0 else np.nan
                checks.append({'cohort':tag,'group':g,'measure':measure,'case_mean':case,'control_mean':control,
                    'difference':case-control,'control_SD_units':d,'direction_up':bool(case>control),
                    'markedly_elevated_descriptive_ge1_control_SD':bool(np.isfinite(d) and d>=1)})
    write(pd.DataFrame(checks),'deconvolution_biological_sanity_checks.tsv')
    major = concordance[concordance.lineage.isin(['Epithelium','Stroma','Neutrophil','Myeloid','Tcell_Lymphoid'])&concordance.analysis_set.ne('full30')]
    sanity = pd.DataFrame(checks)
    save_json('gate2_biological_gate_observation.json',{'major_lineage_comparisons':len(major),
        'major_lineage_rho_ge_0_70':int(major.rho_ge_0_70.sum()),
        'all_major_rho_ge_0_70':bool(major.rho_ge_0_70.all()),'expected_score_direction_checks':len(sanity),
        'expected_score_direction_up':int(sanity.direction_up.sum()),
        'markedly_elevated_ge1_control_SD':int(sanity.markedly_elevated_descriptive_ge1_control_SD.sum()),
        'mark_definition_note':'1 control SD is a prespecified descriptive operational definition; not an inferential significance claim',
        'all_requested_sanity_conditions_met':bool(major.rho_ge_0_70.all() and sanity.markedly_elevated_descriptive_ge1_control_SD.all())})


if __name__=='__main__':
    run()
