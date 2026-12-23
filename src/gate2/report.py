"""One Gate 2 report: observed findings, failed criteria and a hard Phase 3 boundary."""
import json

import pandas as pd

from common import OUT, save_json


def table(frame):
    f = frame.copy().fillna('NA')
    for col in f:
        f[col] = f[col].map(lambda x:f'{x:.3f}' if isinstance(x,float) else str(x))
    return '| '+' | '.join(f.columns)+' |\n| '+' | '.join(['---']*len(f.columns))+' |\n'+''.join('| '+' | '.join(row)+' |\n' for row in f.to_numpy())


def read(name):
    return pd.read_csv(OUT/name,sep='\t')


def load(name):
    return json.loads((OUT/name).read_text())


def run():
    counts = read('de_summary_counts.tsv')
    corr = read('human_cross_cohort_effect_correlations.tsv')
    sensitivity = read('gse58291_full_vs_trimmed_sensitivity.tsv')
    concord = read('deconvolution_cross_method_concordance.tsv')
    shifts = read('human_deconvolution_group_shifts.tsv')
    sanity = read('deconvolution_biological_sanity_checks.tsv')
    bio = load('gate2_biological_gate_observation.json')
    qc = load('gse58291_preprocessing.json')
    mace = load('gse241715_column_audit.json')
    reference = load('gse186433_reference_summary.json')
    animal = {s:load(s+'_summary.json') for s in ['gse154507','gse41147','gse109806']}
    verified = load('gate2_verification_observed.json') if (OUT/'gate2_verification_observed.json').exists() else {}
    verification_pass = verified.get('ruff_exit_code')==0 and verified.get('pytest_exit_code')==0
    verdicts = {
       'G2-1':{'status':'PASS','reason':'30 array identities audited (27 direct detection-vector matches, three ordered-gap inferences); three objective outliers agree with explicit GEO exclusions; both n=27/n=30 modeled; exactly 21 MACE patient columns, actual limma-trend; effect correlations reported'},
       'G2-2':{'status':'PASS' if bio['all_requested_sanity_conditions_met'] else 'FAIL',
               'reason':f"Only {bio['major_lineage_rho_ge_0_70']}/{bio['major_lineage_comparisons']} major lineage/cohort comparisons reach rho>=0.70; {bio['expected_score_direction_up']}/9 expected marker changes are upward, {bio['markedly_elevated_ge1_control_SD']}/9 reach the descriptive one-control-SD definition"},
       'G2-3':{'status':'CONDITIONAL','reason':'All three branches processed under locked statistical units; cat mapping loses many legacy loci and C1/C2 FPKM originate in separately normalized Cuffdiff runs; feline inference is exploratory'},
       'G2-4':{'status':'PASS' if verification_pass else 'CONDITIONAL','reason':f"Observed ruff and full pytest pass ({verified.get('pytest_passed','pending')} passed, {verified.get('pytest_skipped','pending')} skipped); all previous manifest files unchanged" if verification_pass else 'Full verification has not yet completed'},
    }
    save_json('gate2_verdicts.json',verdicts)
    primary_concord = concord[concord.analysis_set.ne('full30')].pivot(index='lineage',columns='cohort',values='spearman_rho').reset_index()
    primary_shift = shifts[shifts.analysis_set.ne('full30')]
    def shift_table(measures,scale=1):
        f = primary_shift[primary_shift.measure.isin(measures)].pivot(index=['cohort','group'],columns='measure',values='difference_vs_control')
        f = f.reindex(columns=measures)*scale
        return f.reset_index()
    normal = primary_shift[primary_shift.group.eq('Control')&primary_shift.measure.isin(['A_Epithelium','A_Stroma','A_Endothelium','A_Leukocyte'])][['cohort','measure','mean']]
    animal_rows = [
       {'cohort':'GSE154507','source_features':animal['gse154507']['source_features'],'human_1to1_features':animal['gse154507']['human_1to1_mapped_features'],
        'unique_modeled_human_genes':animal['gse154507']['modeled_unique_human_orthologs'],'unit':'12 unresolved NL libraries; descriptive only'},
       {'cohort':'GSE41147','source_features':animal['gse41147']['raw_probes'],'human_1to1_features':animal['gse41147']['mapped_human_features'],
        'unique_modeled_human_genes':animal['gse41147']['unique_human_orthologs'],'unit':'3 epithelial biological pools/group'},
       {'cohort':'GSE109806','source_features':animal['gse109806']['source_XLOC_loci'],'human_1to1_features':animal['gse109806']['mapping_status_counts']['HUMAN_1TO1'],
        'unique_modeled_human_genes':animal['gse109806']['modeled_unique_human_orthologs'],'unit':'3 DMSO cultures/group; exploratory'},
    ]
    text = f'''# Gate 2 audit report

Phase 2 processing is complete. **Gate 2 is not fully cleared: G2-2 fails the requested cross-method criterion. Phase 3 has not started and remains blocked pending explicit approval and an agreed treatment of unresolved composition estimates.** Gate 0, 0.5, 1 and 1B files, scientific results, tests and manifest files were read without modification. The accepted 613-gene wound program was not intersected, enriched or used as a predictor.

## Gate decisions

{table(pd.DataFrame([dict(gate=k,**v) for k,v in verdicts.items()]))}

## Human cohort integrity and preprocessing

GSE58291 contains 47,323 probes on 30 Illumina HumanHT-12 v4 arrays. The sealed GEO SOFT metadata explicitly identify GSM1406007 (fungal), GSM1406009 (bacterial) and GSM1406015 (control) as original outlier exclusions, resolving the ambiguity in the paper prose. An independently calculated QC score identifies the same three arrays as the most extreme within each disease group. The score averages robust within-group deviations in five-PC distance and median sample-correlation distance, using a top-one-per-group rule and a score threshold of 3. These rules were fixed before DE modeling. Scores are 7.941, 10.721 and 3.543 respectively. Another control (GSM1406004, score 3.191) is retained; the selection is not presented as a unique biological truth.

Raw array order is validated against every available normalized GEO sample using its unchanged detection-p-value vector (27 direct matches, mean absolute difference below 1e-6). The three excluded arrays have no GEO normalized sample tables; their GSM correspondence is inferred from the three gaps in the independently verified ordered 30-array sequence. This remaining identity limitation is explicit in `gse58291_array_identity_audit.tsv`.

Background handling floors nonpositive intensities at 1; negative-control beads are unavailable, so no normexp background model is asserted. Probes with detection p<0.01 and positive signal in at least three arrays are retained ({qc['detected_probes']:,}). Linear-scale quantile normalization across all 30 arrays is followed by log2 transformation. Both n=27 and n=30 models use the same normalization target, gene universe and probe choices to isolate the sample-removal effect. The primary model has seven bacterial, eight fungal and twelve controls. Both analyses use actual R limma empirical-Bayes moderation, with separate two-group fits for each contrast, no covariate adjustment and BH correction within each contrast. The highest-mean probe per current unique human ID is retained, then highest variance and stable feature ID break ties. {qc['mapped_unique_genes']:,} unique Ensembl 116 genes are modeled. Full feature losses are retained in the mapping audit. Available GEO normalized sample tables are rank-correlated against the reprocessed signals; separately supplied pairwise normalized tables were downloaded and retained as reference inputs, not substituted for patient-level modeling.

GSE241715 has {mace['raw_features']:,} source features. Exactly 21 patient expression columns are isolated: 7 control, 4 keratoconus, 5 HSV and 5 bacterial/fungal. Ten appended group-mean/log2FC/padj columns are excluded. The source DESeq2-normalized non-integer values are transformed using log2(value+1) and modeled using **limma eBayes trend=TRUE**, with no DESeq2 refitting. Features at normalized abundance>=1 in at least three patients are retained ({mace['expression_filter_pass']:,}); {mace['unique_modeled_genes']:,} unique current human genes are modeled. Current unique symbol mapping is preferred, unique synonym mapping follows, and a valid source stable ID is a fallback; {mace['symbol_stable_id_conflicts']} symbol/current-ID conflicts are quarantined. Mapping, filtering and representative selection denominators are separate. Some contrast subsets have zero residual variances: limma reports and offsets these internally; source values were not jittered. HSV pools two active and three inactive cases; the public expression table does not resolve individual activity labels. Keratoconus is a structural disease comparator, not an uninjured control.

All specimen groups are unpaired. Age, sex, treatment, disease duration and procurement are not fully adjusted. Cadaver healthy tissue versus surgical infected tissue, FFPE preservation, assay platform and mixed whole-cornea cellularity limit causal and cross-cohort interpretation.

## Differential expression and sensitivity

DEG means FDR<0.05 and absolute log2FC>=1. Counts are descriptive summaries of the specified models, not independent validation of clinical usefulness.

{table(counts)}

n=27 versus n=30 effect correlations:

{table(sensitivity)}

The bacterial-versus-fungal contrast is more sensitive to exclusions than infection-versus-control contrasts; it should not be described as equally stable. Cross-cohort comparisons use only shared, uniquely mapped human genes and compare the independent MACE bacterial/fungal group with discovery contrasts, without selecting significant genes first:

{table(corr)}

## Reference and cellular composition estimates

The healthy GSE186433 reference contains {reference['metadata_cells']:,} cells across 12 libraries from eight donors. Donors 07+08 are pooled, yielding seven identifiable donor units. Source `Layers` annotations define Epi, Stroma and Endo; total counts>=1000, mitochondrial fraction<20% and no detected PTPRC define clean structural cells. Source Rest cells require PTPRC and at least two detected markers among the loaded immune-identification panel to enter the immune reference. The resulting cells are {reference['compartment_cells']}. Only 29 resident leukocytes across six donor units support the pan-leukocyte reference; some units have one to three cells, so immune composition is sparsely anchored. Donor-balanced means give equal weight to donor units after within-unit averaging of per-cell CPM. The pooled limbus is one unit, and dissected layers from the same cornea are not independent donors. No reclustering or modification of earlier phase atlases is performed.

Method A is two-stage weighted NNLS. The structural-plus-resident-leukocyte reference uses the 60 most specific genes per compartment, excluding all Method B genes. Published LM22 expression profiles from a commit-pinned public mirror are collapsed into six broad immune groups, fitted separately, and multiplied by the corneal pan-leukocyte weight. Reference columns are normalized on shared signature genes; weighted least squares uses inverse square-root mean reference abundance, and nonnegative coefficients are normalized to sum one. **These are relative transcript/signature mixture weights, not calibrated cell-number fractions.** Cell size, RNA content, healthy-versus-infected states, sparse resident leukocytes, cross-platform scales and reference incompleteness can bias them. NK is grouped with T/lymphoid; other immune includes mast cells/eosinophils. No CIBERSORT algorithm or significance score is claimed.

Method B computes within-sample mean percentile ranks from predeclared canonical compartment, lineage and interferon panels. All those symbols are excluded from both Method A fits. `B_rank_z_*` additionally standardizes these means using the finite-population random-rank mean and variance; it is an activity score, not an enrichment p-value because marker independence is unverified. Panels, available genes, held-out signatures and per-sample outputs are saved. Scores are compared within each cohort; assay-specific gene universes prevent direct absolute-score comparisons across cohorts. Labels were not used to choose panels or maximize concordance.

Normal baseline Method A weights (fractions of the reference transcript signature):

{table(normal)}

Mean Method A shifts versus the cohort-specific normal control, in percentage points of relative signature weight:

{table(shift_table(['A_Epithelium','A_Stroma','A_Neutrophil_Myeloid','A_Tcell_Lymphoid'],100))}

Mean Method B shifts versus normal, in percentile-rank points (100 x rank difference); positive means higher panel activity:

{table(shift_table(['B_Epithelium','B_Stroma','B_Neutrophil','B_Myeloid','B_Tcell_Lymphoid','B_IFN_I','B_IFN_II'],100))}

Cross-method Spearman correlations, computed separately within primary cohort sets rather than pooling case/control groups across assays:

{table(primary_concord)}

**G2-2 fails.** Only {bio['major_lineage_rho_ge_0_70']}/10 major lineage/cohort comparisons reach rho>=0.70. Stroma fails in both cohorts; MACE epithelium and neutrophil estimates also fail. Endothelium, B/plasma and dendritic estimates show additional poor agreement. Combined neutrophil/myeloid activity is better supported than the MACE neutrophil split, but combining lineages does not erase failure of the requested individual-lineage checks. Disease-versus-normal separation can itself inflate cross-method correlations; passing rho is not accuracy against cell counts.

All {bio['expected_score_direction_up']}/9 requested directional marker checks are upward. A descriptive definition of markedly elevated is at least one control SD above the control mean; {bio['markedly_elevated_ge1_control_SD']}/9 meet it. This operational definition is explicitly separate from inferential significance.

{table(sanity)}

## Animal sensitivity branches

{table(pd.DataFrame(animal_rows))}

GSE154507 is restricted to NL 0h/6h/1d/3d, three libraries each. The original Partek EM-count matrix has fractional values, not integer raw counts. Its .fmt gene order is asserted identical to the annotation table. Full native-feature library totals define CPM before log2(CPM+1); genes require CPM>=1 in three NL libraries. Library independence remains unresolved. Each contrast reports differences of mean log2 expression and all nine infected/control library-pair directions; no inferential p-values, FDR or imported source DEG claims are emitted. Counts with absolute FC>=1 and all-pair agreement are {animal['gse154507']['descriptive_absFC_ge1_allpair_counts']}. The source precomputed DESeq2-named table is archived but its inferential columns are not used. The current one-to-one human/mouse table has {animal['gse154507']['human_mouse_one2one_reference_pairs']:,} uniquely paired endpoints (all accepted biotypes, not the historical strict three-species subset).

GSE41147 uses six existing sealed GEO processed sample tables; its newly downloaded RAW.tar contains platform annotations rather than sample intensities. Processed values are already in the log-expression range and have source quantile normalization. Three independent epithelial biological pools/group are fitted using limma (PAO1 vs control), excluding flagellin pretreatment. This is an epithelial-compartment microarray fallback, not whole-cornea RNA-seq. All mapped processed probes are eligible; absent detection-p-value filtering can retain background probes and limits comparison with the stricter human array filter.

GSE109806 uses only C1_0/1/2 (Mock+DMSO) and C2_0/1/2 (FHV1+DMSO), excluding raltegravir arms. The two Cuffdiff annotation tables must agree exactly on XLOC-to-gene labels. Exact project-GTF symbols, release-116 cat symbols, transcript IDs and synonyms bridge to accepted ENSFCTG IDs. No prefix replacement, cross-assembly coordinate matching or direct human-symbol substitution is used. Of {animal['gse109806']['source_XLOC_loci']:,} XLOC loci, status counts are {animal['gse109806']['mapping_status_counts']}. There are {animal['gse109806']['cat116_unique_resolved_genes']:,} resolved current cat genes and {animal['gse109806']['human_1to1_unique_before_expression_filter']:,} unique human orthologs before expression filtering; FPKM>=1 in at least three cultures plus representative-locus selection leaves {animal['gse109806']['modeled_unique_human_orthologs']:,} modeled genes. The frozen protein-coding human/cat one-to-one universe remains 15,324. `gse109806_cat_annotation_audit.tsv` records every source locus and reason for loss. Archived REST spot checks show that old ENSFCAT records may refer to another cat assembly; they are not silently equated to the accepted ENSFCTG assembly. Broad legacy ID losses remain unresolved. C1 and C2 FPKM originate from different Cuffdiff normalization runs, so cross-run calibration is unverified. The log2(FPKM+1) limma-trend result is an exploratory culture comparator; it does not establish an animal-level viral response or causal mechanism.

GSE345831 remains permanently excluded. No infection-versus-wound overlap, pathway enrichment, residual adjustment or biomarker re-audit was run.

## Reproduction, integrity and boundary

Scripts: `src/gate2/`; immutable downloads: `data/raw/gate2/`; tables: `results/gate2/`; tests: `tests/test_gate2_integrity.py`. The existing Python .venv and existing user R/limma are reused. R session/version, prior parameters, all model matrices, contrast specifications and sample units are saved beside each result. Old phase manifests are hash-verified before downloads, retained byte-for-byte, and checked again by the full test suites. SHA256 covers new scripts, outputs, this report, tests and raw-download seal; the large downloads have a separate seal. OS AppleDouble files, __pycache__ and command logs are excluded from scientific manifest coverage. No old test or old manifest amendment is needed in Phase 2.

Verification observed: {json.dumps(verified,ensure_ascii=False)}. Tests check actual patient-column exclusion, source transforms, real group means versus limma effects, moderated-t tail probabilities, BH correction, all-pair library signs, mapping denominators, disjoint marker panels, real cross-method correlations and explicit failed-gate reporting. Test success means the analyses and audit records are internally reproducible; it does not convert a failed biological criterion to PASS. Final report sealing is followed by a focused post-report manifest check.

Commands: `.venv/bin/python src/gate2/run.py` reproduces the authorized data-processing stages; `.venv/bin/python src/gate2/verify.py` runs `.venv/bin/ruff check src/ tests/` and `.venv/bin/pytest -v`, records actual exit codes, refreshes this report and seals outputs. Phase 3 requires separate explicit approval. The present evidence supports using reproducible human unadjusted effects and broad myeloid/lymphoid composition proxies as candidates for later review; unresolved stromal, epithelial and neutrophil separation needs an agreed sensitivity strategy before composition-adjusted claims.

## Source provenance

- [GSE58291](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58291) and its sealed sample-level SOFT records; [original article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5435826/).
- [GSE241715](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241715); the exact normalized table and original sample metadata are archived.
- [GSE186433](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186433); [LM22 source publication](https://doi.org/10.1038/nmeth.3337) and the commit-pinned mirror URL in `data/raw/gate2/LM22.provenance.json`.
- [GSE154507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154507), [GSE41147](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41147), [GSE109806](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109806).
- Release-116 Ensembl source files are read from previous sealed phases; the additional [archived BioMart](https://jun2026.archive.ensembl.org/biomart/martservice) transcript/synonym query is saved with its exact URL and hash.
'''
    (OUT/'GATE2_AUDIT_REPORT.md').write_text(text)


if __name__=='__main__':
    run()
