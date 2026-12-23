"""Generate one evidence-driven Gate 1 audit report, including hard stops."""
import importlib.metadata
import json

import pandas as pd

from common import OUT


def table(frame):
    frame = frame.fillna('NOT_ESTIMABLE')
    return '| '+' | '.join(frame.columns)+' |\n|'+'|'.join(['---']*len(frame.columns))+'|\n'+'\n'.join('| '+' | '.join(str(v).replace('|','/') for v in row)+' |' for row in frame.itertuples(index=False,name=None))


def main():
    versions = {name:importlib.metadata.version(name) for name in ['numpy','scipy','pandas','anndata','scanpy','scrublet','leidenalg','igraph','requests','ruff','pytest']}
    (OUT/'runtime_versions.json').write_text(json.dumps(versions,indent=2))
    qc = pd.read_csv(OUT/'qc_summary_by_library.tsv',sep='\t')
    proportions = pd.read_csv(OUT/'epithelial_state_proportions.tsv',sep='\t')
    compartments = pd.read_csv(OUT/'cell_compartment_proportions.tsv',sep='\t')
    controls = pd.read_csv(OUT/'positive_control_check.tsv',sep='\t',keep_default_na=False)
    hard_stop = (OUT/'BIOLOGICAL_HARD_STOP.json').exists()
    mappings = []
    for name in ['macaque_symbol_mapping_audit.tsv','gse247392_symbol_audit.tsv','GSE276184_mfascicularis_feature_audit.tsv']:
        frame = pd.read_csv(OUT/name,sep='\t',keep_default_na=False)
        for status,n in frame.mapping_status.value_counts().items():
            mappings.append({'audit':name,'status':status,'features':int(n),'total_features':len(frame),'fraction':n/len(frame)})
        direct_upper = frame.mapping_status.eq('DIRECT_SYMBOL')&frame.uppercase_symbol
        mappings.append({'audit':name,'status':'SUMMARY_CLEAN_UPPERCASE_DIRECT_SYMBOL','features':int(direct_upper.sum()),'total_features':len(frame),'fraction':direct_upper.mean()})
        if 'strict_threeway_retained' in frame:
            mappings.append({'audit':name,'status':'SUMMARY_STRICT_THREEWAY_RETAINED','features':int(frame.strict_threeway_retained.sum()),'total_features':len(frame),'fraction':frame.strict_threeway_retained.mean()})
    mapped = pd.DataFrame(mappings)
    mapped.to_csv(OUT/'feature_mapping_denominators.tsv',sep='\t',index=False)
    markers = pd.read_csv(OUT/'state_marker_validation.tsv',sep='\t')
    marker_summary = markers.groupby(['dataset','species','state'],observed=True).agg(libraries=('library','nunique'),marker_native_coverage=('native_feature_present','mean'),mean_marker_detection=('pct_expressed','mean')).reset_index()
    marker_summary.to_csv(OUT/'marker_annotation_review.tsv',sep='\t',index=False)
    doublet_ok = qc.doublet_status.eq('AUTOMATIC_THRESHOLD').all()
    g11 = 'CONDITIONAL'  # marker scoring is transparent annotation, not externally verified labels.
    verification_path = OUT/'verification_observed.json'
    verification = json.loads(verification_path.read_text()) if verification_path.exists() else {}
    g14 = 'PENDING_VERIFICATION'
    if verification:
        g14 = 'FAIL' if verification['ruff_exit_code'] or verification['pytest_exit_code'] else 'CONDITIONAL' if verification.get('skipped',0) else 'PASS'
    verdicts = {'G1-1':g11,'G1-2':'FAIL' if hard_stop else 'PASS','G1-3':'FAIL' if hard_stop else 'CONDITIONAL','G1-4':g14}
    (OUT/'gate1_verdicts.json').write_text(json.dumps(verdicts,indent=2))
    report = ['# Gate 1 cross-species sterile wound audit', '',
              'Scope amendment accepted: animal infection cohorts are later-phase descriptive/sensitivity comparators, and GSE345831 remains excluded. Only GSE146276, GSE276184 and GSE247392 were analyzed. GSE278797 was not used as independent validation. No infection DE, deconvolution or single-cell biological-inference p-values were calculated.', '',
              '**Status: '+('BIOLOGICAL HARD STOP; do not launch Phase 2.' if hard_stop else 'Phase 1 computation complete; await explicit Phase 2 approval.')+'**', '',
              '| Gate | Status | Evidence / limits |','|---|---|---|',
              f'| G1-1 | {g11} | Exact feature denominators/QC recorded. Marker-based cluster annotation requires review; no externally verified ground truth. Automated doublet detection successful for all libraries: {doublet_ok}. |',
              f'| G1-2 | {verdicts["G1-2"]} | Native pan-epithelial canonical controls are reported below; no labels were reversed or thresholds tuned to force expected directions. |',
              f'| G1-3 | {verdicts["G1-3"]} | '+('Conservation tiers/pathway profiles withheld because the required positive-control gate failed.' if hard_stop else 'Effect-size tiers and threshold sensitivity calculated descriptively; no causal isolation of species or culture effects.')+' |',
              f'| G1-4 | {g14} | Library-level CPM/log2(CPM+1) effects only; '+(f'ruff exit={verification["ruff_exit_code"]}; pytest exit={verification["pytest_exit_code"]}, passed={verification.get("passed",0)}, skipped={verification.get("skipped",0)}. A biological block is not counted as a fully executed conservation validation.' if verification else 'Final lint, integrity tests and manifests pending.')+' |', '',
              '## Data and QC', '',
              'Processed counts were downloaded from official GEO URLs with byte-size validation, streaming SHA256 and complete gzip CRC checks. Data are stored sparsely. Chunked parsing validates finite, nonnegative integer input; no gene-expression normalization is applied before saving counts. Seed sample labels are read from official GSM characteristics; GSE247392 grouping uses supplied orig.ident, not assumptions from row order.', '',
              'Basic thresholds: at least 300 detected genes, at most max(8000, 99.5th-percentile genes) capped at 10000; mitochondrial fraction <=20%. Mitochondrial features use Ensembl116 chromosome MT or native MT- symbols. These broad thresholds are fixed before wound comparisons. Scrublet uses expected rate 0.06 and fixed seed146276; failed automatic runs are reported and never treated as successful doublet removal. Supplied mouse doublet calls are cross-tabulated but not substituted silently.', '',
              table(qc[['dataset','species','library','condition','pre_cells','post_cells','post_median_umi','post_median_genes','post_median_pct_mt','predicted_doublets','doublet_status']]), '',
              '## Feature mapping denominators', '', table(mapped), '',
              'Mappings are case-sensitive within native species and pinned to the June2026 Ensembl116 archive. `_p` features are quarantined, never blindly stripped. Multiple candidate IDs, duplicate feature names and multiple features mapping to the same stable ID are quarantined in the primary ortholog branch. Mouse legacy symbols can use only unambiguous native-species synonyms. All quarantine records remain in native expression data for sensitivity reporting. Mapping denominators count original feature rows, not only post-QC expressed features.', '',
              'GSE247392 is ingested directly as cells x genes into AnnData; no accidental second transpose is applied. Supplied metadata are transposed separately and cell identity equality is asserted. Counts.obs always denotes cells.', '',
              '## Compartments and epithelial states', '',
              table(compartments[compartments.dataset=='GSE247392']), '',
              'An unassigned compartment has no estimable compartment-specific wound effect; zero annotated cells is not proof of biological absence. In particular, do not interpret a missing immune/endothelial contrast as a measured zero response. Cluster-level individual compartment-marker means and detection fractions are available in compartment_marker_validation.tsv.', '',
              'Libraries are combined only within dataset/species for unintegrated log1p(CP10K), 2000 highly-variable genes, 30-PC neighbors, Leiden resolution0.6, fixed random seed. No batch correction or cross-species integration is used. Initial compartments use cluster-mean canonical log-expression panels (top score >0.2, margin >=0.1); low-score or near-tied clusters remain unresolved. Marker review identified coherent leukocyte signatures obscured by keratin-rich mixed/ambient signals, so an annotation-rule amendment was applied before examining wound effect directions. Immune precedence requires PTPRC detection >=25% plus CD3E >=10%, CD68 >=25%, ADGRE1 >=15% or LY6G >=10%; endothelial precedence requires both SLC4A11 and COL8A2 >=25%. The revision and exact changed cell counts are recorded in annotation_rule_revision.json and lineage_guard_audit tables. No count correction or ambient-RNA subtraction was applied; these remain operational, potentially mixed populations.', '',
              'Gene-standardized state scores are recomputed inside the reviewed epithelium. Proliferating/TAC requires elevated cycling score; basal, differentiating and superficial labels use marker-score separation. Missing/ambiguous states are retained explicitly, not forced into four labels.', '',
              table(proportions.groupby(['dataset','species','state'],observed=True).agg(cells=('n_cells','sum'),mean_library_proportion=('proportion','mean'),sparse_library_states=('sparse_lt30','sum')).reset_index()), '',
              'These annotations are operational functional states, not proof of lineage identity. Full marker means/detection and cluster signatures are saved for manual assessment. A >=30-cell library/subset threshold controls primary epithelial pseudobulk eligibility. Non-epithelial mouse effects are saved independently; n=1 pool of four mice per condition permits descriptive effects only. Non-epithelial subsets below30 cells are retained solely in this descriptive branch, with explicit min_control_cells, min_wound_cells and sparse_lt30 flags; they never enter epithelial tiers. In the reviewed GSE247392 immune/mixed compartment, control=13 cells and wound=771 cells, so immune intrinsic effects are particularly unstable and cannot support biological-replicate inference.', '',
              '## Required biological positive-control checkpoint', '', table(controls), '',
              'Expected directions: KRT12 down, KRT16/KRT6A/KRT17 up in native symbols. Missing features are marked NOT_ESTIMABLE. This is a checkpoint, not a reason to change library labels or equate paralogs. GSE146276 human tissue is ex vivo and all species combine laser injury with limbal excision; background and cell composition can modify pan-epithelial effects.', '',
              '## Effect-size definitions and conservation', '',
              'For each library/subset, native counts are summed then normalized to CPM using all retained native-gene counts in that subset, before strict ortholog filtering. log2FC is the mean wounded library log2(CPM+1) minus mean control library log2(CPM+1), with equal library weights. delta_pct is the difference between equally library-weighted detection fractions; duplicate native-symbol features are explicitly marked not estimable for detection shifts. Directional consistency requires every wounded library to exceed every control library (or all to trail); n=1 never yields an independent consistency claim.', '',
              'Strict primary mappings use the original 14,281 three-edge protein-coding triples. A feature must have measured nonzero pseudobulk counts in all three core species to enter N_expressed_denominator. Unmeasured/sparse contrasts remain missing, not zero. Tier2B is a context sensitivity category and cannot causally isolate ex vivo culture from species because these factors are confounded. Likewise Tier1B means unconfirmed by the available mechanical comparators, not proof that laser/limbal excision caused the signal.', '']
    report += [table(pd.read_csv(OUT/'strict_ortholog_expression_denominators.tsv',sep='\t')), '']
    if hard_stop:
        labels = pd.read_csv(OUT/'label_orientation_audit.tsv',sep='\t')
        failed = controls[~controls.direction_pass.astype(str).eq('True')].copy()
        failed['diagnosis'] = failed.log2FC.astype(str).map(lambda x:'Exact native feature unavailable; expression direction cannot be verified' if x=='NOT_ESTIMABLE' else 'Observed pan-epithelial effect has the opposite required sign; inspect composition/state-specific effects')
        failed.to_csv(OUT/'positive_control_diagnosis.tsv',sep='\t',index=False)
        native = pd.read_csv(OUT/'native_wound_effects.tsv.gz',sep='\t',keep_default_na=False,low_memory=False)
        diagnostic = native[(native.dataset=='GSE146276')&(native.species=='hsapiens')&
                            native.state.isin(['pan_epithelial','Basal_Limbal','Proliferating_TAC','Superficial'])&native.symbol_upper.isin(['KRT16','KRT6A'])]
        diagnostic.to_csv(OUT/'canonical_control_state_diagnostics.tsv',sep='\t',index=False)
        report += ['The mandatory biological gate failed. Tiers, pathway counts and sensitivity-grid outputs are deliberately not computed. Reporting invented zero counts here would misrepresent an unexecuted stage.', '',
                   f'Label/orientation diagnosis: {int(labels.label_check.eq("PASS").sum())}/{len(labels)} libraries match official condition labels. All ingested matrices have obs=cells, var=native features, unique cell IDs and sampled nonnegative integer counts; GSE247392 supplied metadata match cell IDs exactly. These checks did not identify a label reversal or transpose error. They do not establish that marker annotation is biologically correct.', '',
                   table(failed[['species','gene','native_features','log2FC','diagnosis']]), '',
                   table(diagnostic[['state','symbol_upper','log2FC','control_cpm','wound_cpm','n_control_libraries','n_wound_libraries','directional_consistency']]), '',
                   'Human KRT16 decreases in basal and proliferating/TAC subsets and increases modestly in superficial cells; KRT6A decreases in all three estimable states. All-pair library concordance supports these observed directions. The inverted pan-epithelial response is not corrected by a simple global label swap, because KRT12 decreases in the expected direction in every species. State composition and ex vivo context remain possible explanations, not established causes.', '',
                   'The source feature audit distinguishes unavailable symbols from measured zero expression. Do not replace missing native KRT6A with another keratin or strip `_p` to force a checkpoint pass. State-specific native effects, cell composition, marker coverage and original intervention context remain the next diagnostic evidence. No conserved-program construction or Phase 2 analysis was run after this checkpoint.', '']
    else:
        sensitivity = pd.read_csv(OUT/'tier_threshold_sensitivity.tsv',sep='\t')
        report += [table(sensitivity), '']
    sentinel = pd.read_csv(OUT/'sentinel_23_native_wound_response.tsv',sep='\t',keep_default_na=False)
    report += ['## Native sentinel branch', '',
               'All 23 requested sentinels plus native CXCL1/CXCL2 sensitivity rows are recorded separately from strict orthologs. Human source IL8 is resolved to CXCL8 only in the native sentinel branch after verifying its unique exact Ensembl116 synonym association with ENSG00000169429; the alias audit records this and the primary direct-symbol mapping denominator is unchanged. No mouse chemokine is substituted for CXCL8. No_ortholog reflects Ensembl homology coverage, not demonstrated biological absence. Native `_p` candidates remain distinguishable; unavailable exact canonical symbols cannot be silently treated as their candidate paralogs.', '',
               table(sentinel[(sentinel.dataset=='GSE146276')&(sentinel.state=='pan_epithelial')][['species','gene','native_features','log2FC','delta_pct','ortholog_retention_status']]), '',
               'The sterile response is heterogeneous. In the core atlas, S100A8/S100A9 increase in macaque and mouse while decreasing in human ex vivo tissue. Human CCL20, MMP9, IL1B and CXCL8/IL8 increase despite the inverted KRT16/KRT6A checkpoint. FOS and JUN show no shared positive pan-epithelial response at this sampling time; interferon-related sentinels also differ across species. These observations identify markers that can respond during sterile injury, without establishing infection specificity or a conserved program.', '',
               'Mechanical-comparator native effects provide an additional descriptive check. Mouse comparator estimates use one pooled library per condition; macaque time points retain their separate library units. Full23-marker results, detection shifts, native IDs/symbols and sparsity/availability flags are in sentinel_23_native_wound_response.tsv and native_wound_effects.tsv.gz.', '',
               table(sentinel[(sentinel.dataset!='GSE146276')&(sentinel.state=='pan_epithelial')&sentinel.gene.isin(['KRT12','KRT16','KRT6A','KRT17','S100A8','S100A9','MMP9','IL1B'])][['dataset','contrast','gene','log2FC','delta_pct','measurement_status']]), '',
               '## Reproducibility and authorized integrity compatibility', '',
               'Environment reused: workspace .venv; package versions saved in runtime_versions.json. Run download.py, ingest.py, process.py, refresh_audits.py, effects.py, report.py, seal.py from src/gate1 with OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=2 MPLBACKEND=Agg. All random operations use seed146276. The biological hard-stop checkpoint runs before construction of conserved programs.', '',
               'The user explicitly authorized fixing the old recursive all-phase source-coverage tests and resealing affected manifests. Original tests/manifests were saved under data/raw/gate1/previous_integrity_snapshots. Gate0 coverage now targets its own namespace; Gate0.5 permits only the recorded authorized test-hash amendments. Every previous raw file, parsed scientific output, analytical script and report remains hash-verified against its historical manifest. No prior scientific conclusion was edited.', '',
               'Large raw counts are hashed in manifests/gate1_raw_data_sha256.json; Gate1 scripts, processed data, outputs and this report are sealed by gate1_sha256.json. No phase2 analysis or deconvolution is authorized by this report. Stop and await user approval.']
    (OUT/'GATE1_AUDIT_REPORT.md').write_text('\n'.join(report)+'\n')


if __name__=='__main__':
    main()
