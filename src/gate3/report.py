"""Single Gate 3 report with explicit nonidentifiability and valid empty signatures."""
import json

import pandas as pd

from common import OUT, read, save


def load(name):
    return json.loads((OUT/name).read_text())


def table(frame):
    f = frame.astype(object).fillna('NA')
    def fmt(x):
        if isinstance(x,float):
            return f'{x:.3g}' if abs(x)<.001 and x!=0 else f'{x:.3f}'
        return str(x)
    f = f.map(fmt)
    return '| '+' | '.join(f.columns)+' |\n| '+' | '.join(['---']*len(f.columns))+' |\n'+''.join('| '+' | '.join(row)+' |\n' for row in f.to_numpy())


def run():
    observed = load('gate3_observed_summary.json')
    signature = load('residual_signature_summary.json')
    bio = load('biomarker_selection_summary.json')
    verified = load('verification_observed.json') if (OUT/'verification_observed.json').exists() else {}
    gates = {
      'G3-1':{'status':'PASS','reason':'Exact expressed-universe overlap, direction, Fisher/BH, 10000 gene-label null draws, all thresholds, 467-gene bound, full30 and non-epithelial bounds completed'},
      'G3-2':{'status':'CONDITIONAL','reason':f"Models and diagnostics complete; {observed['Model2_contexts_VIF_gt5']}/{observed['Model2_contexts']} Model2 contexts exceed VIF5; {signature['replicated_Model2_residual_genes']} replicated adjusted genes; infection-specific causal effects not identified"},
      'G3-3':{'status':'CONDITIONAL','reason':'Matched-universe mouse, human and scratch-free feline comparisons complete; species/pathogen/context/platform/FPKM calibration prevent causal scratch attribution; no replicated residual signature is available for animal validation'},
      'G3-4':{'status':'PASS' if verified.get('ruff_exit_code')==0 and verified.get('pytest_exit_code')==0 and verified.get('pytest_skipped')==0 else 'CONDITIONAL',
               'reason':f"Observed lint and full pytest: {verified.get('pytest_passed','pending')} passed, {verified.get('pytest_skipped','pending')} skipped; previous manifests unchanged"}}
    save('gate3_verdicts.json',gates)
    headline = read('headline_overlap_and_bounds.tsv')
    primary = headline[headline.analysis_set!='full30']
    overlaps = primary[['cohort','contrast','universe_n','responsive_n','target_in_universe_n','overlap_n','overlap_pct','sign_concordance_pct','fisher_OR','fisher_p','fisher_BH_FDR','permutation_two_sided_p']]
    bounds = primary[['cohort','contrast','Core_0.25_overlap_pct','Core_0.5_overlap_pct','Core_1.0_overlap_pct','Core_467_replicated_overlap_pct','NonEpi_Union_overlap_pct','NonEpi_AdditionalBeyond613_overlap_pct','Core613_plus_NonEpi_overlap_pct']]
    attenuation = read('residual_model_attenuation_summary.tsv')
    attenuation = attenuation[(attenuation.analysis_set!='full30')&(attenuation.universe=='STRICT_SHARED_9373')&attenuation.gene_group.isin(['WOUND_OVERLAPPING','NON_WOUND'])&attenuation.step.isin(['Model0_to_Model1','Model0_to_Model2'])]
    attenrows = []
    for key,z in attenuation.groupby(['cohort','contrast','gene_group']):
        row = dict(zip(['cohort','contrast','gene_group'],key),n_M0_DEGs=int(z.n_M0_DEGs.iloc[0]))
        for r in z.itertuples(index=False):
            row[r.step+' median [IQR]'] = f'{r.attenuation_median_pct:.2f} [{r.attenuation_q25_pct:.2f}, {r.attenuation_q75_pct:.2f}]'
        attenrows.append(row)
    retention = read('all_gene_model_retention_summary.tsv')
    retention = retention[retention.analysis_set!='full30']
    retained = retention.pivot(index=['cohort','contrast'],columns='model',values='retained_same_direction_n').reset_index()
    diag = read('model_collinearity_summary.tsv')
    diag_primary = diag[(diag.analysis_set!='full30')&(diag.model=='Model2')]
    scores = read('wound_score_group_separation.tsv')
    scores = scores[(scores.analysis_set!='full30')&(scores.signature=='WoundScore_Core613')]
    axis = read('six_axis_disentanglement.tsv')
    axis = axis[(axis.cohort=='gse58291')&(axis.contrast=='Combined_Infection_vs_Control')&(axis.analysis_set=='trimmed27')]
    axis = axis[['axis','available_axis_genes','axis_M0_DEG_n','axis_M0_DEG_core_overlap_n','axis_M0_DEG_wound_overlap_pct','axis_Model2_retained_n','residual_axis_fisher_OR','residual_axis_BH_FDR']]
    animal = read('animal_comparative_disentanglement.tsv')
    matched = animal[(animal.universe_scope=='MATCHED_ALL_ANIMAL_AND_HUMAN_STRICT')&(animal.target=='Core613')]
    matched = matched[['cohort','contrast','universe_n','responsive_n','target_in_universe_n','overlap_n','overlap_pct','sign_concordance_pct','gene_set_OR_descriptive']]
    markers = read('biomarker_confounding_audit.tsv')
    sentinel = markers[markers.selection_sources.str.contains('SENTINEL_')]
    sentinel = sentinel[['human_symbol','primary_tier','discovery_Model0_log2FC','discovery_Model2_log2FC','discovery_Model0_to_Model2_attenuation_pct','validation_Model0_log2FC','validation_Model2_log2FC','validation_Model0_to_Model2_attenuation_pct','classification']]
    correlation = read('infection_wound_continuous_correlations.tsv')
    correlation = correlation[correlation.analysis_set!='full30']
    pearson = correlation.pivot(index=['cohort','contrast'],columns='sterile_context',values='pearson_r').reset_index()
    spearman = correlation.pivot(index=['cohort','contrast'],columns='sterile_context',values='spearman_rho').reset_index()
    full = headline[headline.analysis_set=='full30'][['cohort','contrast','responsive_n','overlap_n','overlap_pct','sign_concordance_pct','fisher_OR','fisher_p']]
    report = f'''# Gate 3 quantitative disentanglement report

**Phase 3 processing is complete; the biological interpretation remains conditional. Phase 4 has not started.** The principal descriptive finding is modest, directionally concordant sterile-core enrichment in bacterial/fungal infection, without comparable evidence of enrichment in HSV or keratoconus. Covariate-adjusted infection associations cannot be separated reliably from immune and wound activity in these small cohorts. There are **{signature['replicated_Model2_residual_genes']} cross-cohort replicated adjusted genes** and **{signature['strict_injury_robust_genes']} strict injury-robust genes** under the fixed rules. A top-15 injury-robust list is unavailable; no genes have been substituted or relabeled to fill it.

## Gate decisions

{table(pd.DataFrame([dict(gate=k,**v) for k,v in gates.items()]))}

The previous G2-2 FAIL is accepted only through the user-authorized design restriction. Primary models use B_Neutrophil_Myeloid and B_Tcell_Lymphoid rank proxies. No prior phase data, scripts, tests, reports or manifests were modified; no Phase 2 panels, QC or deconvolution estimates were tuned or rerun. Historical stop records remain historical records.

## Exact overlap and what its denominator means

The sterile reference is the frozen 9,373 expressed strict human/macaque/mouse triplets. Each overlap denominator is the intersection with the particular Gate 2 modeled human gene universe: **7,461 discovery genes** and **8,717 validation genes**. Only 541/613 core genes are available in discovery and 598/613 in validation. Percentages below are fractions of DEGs **inside that shared universe**, not fractions of all cohort DEGs or fractions of infection biology causally explained by injury. Whole-assay DEG counts and omitted genes remain visible in the machine-readable tables. No significant-gene selection is used to define the background.

DEGs require BH-FDR<0.05 and |log2FC|>=1. Tier 1B has 151 genes, Tier 1A has 462 and their union has 613 globally; their testable subset is cohort-specific. Main outputs separately report Up, Down and Total, all three targets, exact overlap and sign-evaluable denominators. Concordance uses the macaque in vivo core direction, which agrees with the qualifying mouse direction; human ex vivo discordance is not overwritten.

Primary Total-DEG overlaps with Core613:

{table(overlaps)}

Fisher tests are two-sided 2x2 membership tests within the exact shared background. BH is applied over all 90 main rows, including the dependent Up/Down/Total and tier tests; these are exploratory correlated gene-set tests, not patient-level causal evidence. For each row, 10,000 fixed-size random gene-label sets are represented by mathematically equivalent hypergeometric draws. The empirical two-sided p-value counts draws with null PMF no larger than the observed PMF; the upper-tail enrichment p-value is saved separately. Both use a plus-one correction, so the minimum is 1/10001. Seed 314159 is the deterministic starting seed; every row records its seed. These random-label nulls do not preserve gene-gene correlation, expression-dependent power or pathway structure. No cell-level p-values or inferential mouse n=1 effects are claimed.

HSV and keratoconus overlap percentages alone do not establish enrichment: their observed Fisher results and sign concordance need to be read together. In particular, a structural negative control can overlap the sterile core while showing weak or opposing directionality.

## Sensitivity bounds and whole-cornea sterile background

All comparisons repeat at thresholds 0.25/0.5/1.0, corresponding to globally 1,351/613/94 core genes. The replicated bound excludes exactly 146 mouse-pool-only mechanical confirmations, leaving 467. Every test uses its cohort-specific expressed subset of that reference; the global set size is never substituted for the available denominator. Below are percentages of shared-universe DEGs:

{table(bounds)}

Complete sign rates, exact counts, Fisher OR/p/BH and empirical null results for every sensitivity target are in `overlap_sensitivity_bounds.tsv`; sensitivity BH is a separate family from the main 90 tests. The union of sterile Stroma and Immune effects is formed from GSE247392 only, after exact native mouse symbol/synonym mapping to current IDs and then to the frozen strict triplets. Endothelium is excluded from this requested branch. Target membership requires detection and |log2FC|>=0.5. Extra overlap beyond Core613 is counted with the set difference before union; duplicate genes are not counted twice. Conflicting stromal/immune signs are not forced into one concordance direction. The underlying sterile comparator is one four-mouse pool per condition, with only 13 control immune cells, so this is a sparse **descriptive background bound**, not a replicated stromal/macrophage DE test.

Discovery full30 sensitivity:

{table(full)}

The n=27 and n=30 models use the already sealed Gate 2 normalization and filtering, not a new QC selection or a new array normalization. All observed full30 differences remain visible.

## Continuous effect patterns and wound-score coverage

Genome-wide correlations use all shared expressed genes without requiring significance or sterile-core membership. Sterile and infection log2 effects have different platforms, tissues and transformations; these correlations describe patterns rather than a common calibrated biological scale.

Pearson correlations:

{table(pearson)}

Spearman correlations:

{table(spearman)}

Wound scores use signed within-sample percentile ranks: mean rank of available conserved Up genes minus mean rank of available conserved Down genes, divided by the finite-population null SD of the zero-sum rank weights. If N is the complete assay gene universe and u/d are available Up/Down counts, SD=sqrt((N+1)/(12N)*(1/u+1/d)). This is a transparent activity score, not a p-value; gene correlation invalidates a naive standard-normal significance interpretation. The six coverage rows are:

{table(read('wound_score_gene_coverage.tsv'))}

Core613 score group separation, with the three discovery exclusions removed only in the primary descriptive group summary:

{table(scores[['cohort','group','n_samples','mean','median','SD']])}

Ranks are computed over each full assay's modeled genes; score scales and coverage differ by assay. Neither pooled cross-cohort score comparisons nor outcome-driven signature selection are used.

## Model 0 to Model 1 to Model 2

Each requested contrast is a separate unpaired two-group comparison matching Gate 2: discovery Bacterial, Fungal and Combined versus Control, in both trimmed27 and full30; validation BacterialFungal, HSV, Combined and Keratoconus versus Control. Model0 is ~Group. Model1 adds the two authorized broad immune rank proxies. Model2 additionally adds WoundScore_Core613. Model2_sens alone adds B_Epithelium and B_Stroma, explicitly as **uncalibrated structural sensitivity proxies**. Covariates are centered and scaled within the contrast, while infection Group remains 0/1. Centering/scaling does not change the adjusted group coefficient. No unresolved Method A stromal, MACE epithelial or MACE neutrophil fractions enter any primary model. Fit details, design matrices and residual degrees of freedom are retained. R 4.4.3 and limma 3.62.1 are reused, with trend=FALSE for arrays and trend=TRUE for normalized MACE. Limma-reported zero sample residual variances are offset internally by the established package; warning text and prior estimates are saved per fit, and source expression was not jittered. Per-contrast BH correction uses the complete sealed assay gene universe, not only the sterile ortholog subset. Model0 reproduces the Gate 2 effects and FDR numerically.

Primary Model2 diagnostics:

{table(diag_primary[['cohort','contrast','infection_group_VIF','max_VIF','maximum_absolute_pair_correlation','condition_number']])}

All designs are algebraically full rank, but {observed['Model2_contexts_VIF_gt5']}/10 Model2 contexts have VIF>5. Full rank does not establish practical identifiability. All pairwise |r|>0.85 and VIF>5 flags are retained for every model, including the structural branch. The design can absorb genuine infection-induced immune recruitment or wound activity, not only nuisance variation. Wide conditional uncertainty, small sample sizes and lower residual degrees of freedom can eliminate significance without showing that an infection effect was absent.

Attenuation is 100*(1-|adjusted FC|/|baseline FC|). Negative values are retained as amplification, and direction reversals are separately counted. For cumulative Model0 steps the denominator consists of original |FC|>=1 DEGs. Incremental Model1-to-Model2 values use Model1 as the denominator; values near zero are undefined, not stabilized by an invented constant. Both complete-assay and shared-strict-universe summaries are saved. Shared-universe median [IQR] percentage attenuation is:

{table(pd.DataFrame(attenrows))}

Numbers of original whole-assay Model0 DEGs retained at FDR<0.05, |FC|>=1 with unchanged direction:

{table(retained)}

The relaxed |FC|>=0.5 retention table is also saved. Absolute loss of significance does not equal percentage effect attenuation; these metrics are reported separately. Median attenuation is not a variance-explained estimate, and cumulative medians should not be subtracted to infer a causal contribution of immune infiltration versus injury.

### Replication result and circularity limitation

The fixed primary replication pair is discovery Combined bacterial/fungal (trimmed27) and validation BacterialFungal. Across {signature['replication_shared_genes']:,} common modeled human genes, the replicated residual rule requires Model2 FDR<0.05, |FC|>=0.5 in both cohorts, concordant directions and no reversal from either Model0. It yields **{signature['replicated_Model2_residual_genes']} genes**, before any additional strict sterile-absence filter. The strict injury-robust rule also requires <=50% cumulative attenuation in each cohort, measured effects in all six sterile epithelial contexts, |sterile FC|<0.5 in every context and no Core613 membership. It yields **{signature['strict_injury_robust_genes']} genes**. Empty signature tables retain their headers; no unadjusted genes are promoted into an adjusted signature.

WoundScore is computed from expression in the same bulk specimens, and core genes contribute to their own covariate. This creates part-whole correlation and endogeneity. Immune and wound scores may be consequences of infection; conditioning on them can remove biology or induce bias. These models therefore estimate conditional associations under the requested adjustment, not counterfactual infection-specific effects. A large attenuation or zero replicated adjusted genes cannot establish that sterile wounding explains all infection signal. Independent score measurements, larger cohorts and prespecified leave-gene-out or cross-fitted module sensitivity would be needed to strengthen causal interpretation. No such unrequested pipeline was silently substituted.

## Comparative animal branch and scratch-free hypothesis

Animal responsiveness follows the locked Gate 2 units: GSE154507 requires |FC|>=1 plus all nine library-pair directions, with no animal independence or inferential p-value claim; GSE41147 uses pool-level FDR<0.05 and |FC|>=1; cat uses exploratory culture-level FDR<0.05 and |FPKM log2FC|>=1. The cat C1/C2 measurements originate from separate Cuffdiff normalization runs and have substantial legacy mapping loss. These definitions are heterogeneous and do not calibrate biological response magnitudes across species.

Each cohort is reported on its own shared strict background and also on a **matched 4,514-gene background common to all animal branches and discovery human Combined**. The same core subset is available to every matched comparison. Descriptive odds ratios are reported without animal inference. Matched-background results are:

{table(matched)}

{table(read('scratch_free_hypothesis_audit.tsv'))}

Feline overlap is lower in these matched descriptive comparisons, which is compatible with the proposed scratch-confounding hypothesis. It does not isolate a scratch effect: species, viral versus bacterial infection, tissue versus culture, time, platform, expression filtering, FPKM normalization and response-set size all differ. No percentage difference is attributed causally to scratching. Since no cross-cohort replicated residual signature exists, animal overlap with such a signature is correctly zero and **does not constitute validation**.

## Biomarker re-audit

The audit covers all 23 sentinels, the available top 20 overlapping wound/infection genes ranked by the smaller absolute unadjusted effect in the fixed replication pair, and up to 20 strict injury-robust genes. The available counts are {bio}. The union has {bio['unique_audited_genes']} distinct genes because sources can overlap. An additional adjusted-candidate selection is allowed only when actual replicated candidates exist; it does not fabricate strict injury robustness.

Classification is operational and fixed before analysis: sterile support plus replicated Model2 retention is WOUND_AMPLIFIED_MIXED; sterile support or >=50% attenuation in both cohorts otherwise gives HIGH_WOUND_CONFOUNDING; the strict residual/sterile-absence rule gives INJURY_ROBUST_INFECTION_ENRICHED; remaining genes are INSUFFICIENT_OR_CONTEXT_DEPENDENT. Sterile support includes core membership or |FC|>=0.5 with qualifying all-pair consistency in an observed sterile context; single-pool mechanical evidence is explicitly descriptive. Both upregulation and barrier-loss/downregulation qualify as wound responsiveness. Native sentinel effects preserve missing mouse 1:1 orthologs such as CXCL8 and unavailable assay features; missing measurement is never zero response. Classification denotes susceptibility to injury-related interpretation, not proof that a clinical biomarker is causally confounded, nor validation of diagnostic specificity.

Sentinel primary effects and classifications:

{table(sentinel)}

Full native Human/Macaque/Mouse/mechanical effects, their consistency/availability, every human infection contrast, full30 sensitivity and animal directions are retained in the audit and its long context table. Historical MMP9/IL1B Tier2A assignments are preserved; mechanical responsiveness does not relabel them Tier1A/1B. **No sentinel qualifies as injury-robust under the fixed cross-cohort Model2 rule.**

## Six biological axes

The six axes use transparent fixed canonical panels assembled from prior project barrier, inflammation, interferon, ECM and cell-cycle markers plus the prior broad immune-lineage panels. Gene definitions are saved in `six_axis_marker_definitions.tsv`. Panels are nonexhaustive, may overlap, and are not presented as complete GO or MSigDB pathways. Current stable IDs are matched exactly; each reported denominator is the expressed shared subset. For each context the output reports axis DEGs, their sterile-core overlap, direction-retained Model2 associations at |FC|>=0.5 and Fisher/BH enrichment of those residual associations. Fisher/BH here concerns bulk gene-set membership, not cells or animal replicates. Discovery primary Combined results are:

{table(axis)}

All seven primary contrasts plus three full30 contrasts are included in `six_axis_disentanglement.tsv`. An empty residual axis result is retained as a negative result and not converted to pathway activation evidence.

## Reproducibility and scope boundary

The prospective design is in `analysis_contract.json`. Scripts, outputs and tests are new Gate 3 files only. All seven historical manifest files and every referenced historical file are verified before analysis. The final seal covers new source, analysis tables, this report, actual verification observations and tests; OS AppleDouble files, __pycache__ and command logs are excluded. No raw data download, prior-phase rerun, cell-level inference or unverified GSE154507 inference was performed.

Actual verification: {json.dumps(verified)}. Required commands are `.venv/bin/ruff check src/ tests/` and `.venv/bin/pytest -v`; the verification runner records their actual exits and counts, refreshes this report and seal, then runs final post-report manifest checks. The complete analysis can be replayed with `.venv/bin/python src/gate3/run.py`, followed by `.venv/bin/python src/gate3/verify.py`. Existing `.venv`, R and limma are reused. Prior tests and manifests are preserved byte-for-byte.

Gate 3 supports descriptive conserved-wound overlap and a conditional comparative scratch hypothesis. It does not establish an identifiable injury-independent infection signature, causal decomposition, clinical biomarker specificity or experimental validation. **Stop here and obtain explicit user approval before Phase 4 publication figures, tables or manuscript drafting.**
'''
    (OUT/'GATE3_DISENTANGLEMENT_REPORT.md').write_text(report)


if __name__=='__main__':
    run()
