"""One Gate1B addendum with exact counts, sensitivity, rankings and limitations."""
import json

import pandas as pd

from common import OUT, STATES, TIERS
from stratify import PANELS


def table(frame):
    def cell(value):
        return (f'{value:.4g}' if isinstance(value,float) else str(value)).replace('|',' / ')
    return '| '+' | '.join(frame.columns)+' |\n|'+'|'.join(['---']*len(frame.columns))+'|\n'+'\n'.join('| '+' | '.join(cell(v) for v in row)+' |' for row in frame.itertuples(index=False,name=None))


def main():
    pan = pd.read_csv(OUT/'cross_species_wound_program_tiers.tsv',sep='\t',keep_default_na=False)
    states = pd.read_csv(OUT/'gate1b_state_wound_program_tiers.tsv',sep='\t',keep_default_na=False)
    sensitivity = pd.read_csv(OUT/'tier_threshold_sensitivity.tsv',sep='\t')
    top = pd.read_csv(OUT/'tier_pathway_highlights.tsv',sep='\t',keep_default_na=False)
    controls = pd.read_csv(OUT/'gate1b_amended_positive_controls.tsv',sep='\t')
    verification_path = OUT/'gate1b_verification_observed.json'
    verification = json.loads(verification_path.read_text()) if verification_path.exists() else {}
    verdicts = {'G1-1':'CONDITIONAL','G1-2_AMENDED':'CONDITIONAL','G1-3':'PASS','G1-4':'PASS' if verification and not verification['ruff_exit_code'] and not verification['pytest_exit_code'] else 'PENDING_VERIFICATION'}
    (OUT/'gate1b_verdicts.json').write_text(json.dumps(verdicts,indent=2))
    counts = sensitivity[sensitivity.threshold==0.5].pivot(index='state',columns='tier',values='genes').reindex(list(STATES))[TIERS]
    counts['Combined_in_vivo_core'] = counts.Tier_1A+counts.Tier_1B
    counts['N_expressed'] = pd.Series(STATES)
    grid = sensitivity.pivot(index=['state','threshold'],columns='tier',values='genes')[TIERS].reset_index()
    grid['Combined_in_vivo_core'] = grid.Tier_1A+grid.Tier_1B
    pan_stability = sensitivity[sensitivity.state.eq('pan_epithelial')].drop_duplicates('threshold').set_index('threshold')
    replicated = controls.directional_consistency.ne('NOT_ESTIMABLE_N1')
    concordant = controls.directional_consistency.eq('UP_ALL_PAIRS')
    marker_tiers = pan[pan.human_symbol.isin(['KRT16','S100A8','MMP9','IL1B'])]
    text = ['# Gate 1B addendum — amended sterile-wound conservation programs','',
            'Gate1B was authorized after the historical Gate1 technical audit. Human ex vivo divergence is accepted as observed biological/context divergence. Species and culture setting remain confounded, so this acceptance does not identify a causal ex vivo effect. Phase2 infection cohorts and deconvolution were not started. No download, cell QC, doublet detection or clustering was rerun.','',
            'The historical GATE1_AUDIT_REPORT.md, BIOLOGICAL_HARD_STOP.json, native controls, sparse AnnData and all previous scientific outputs retain their original hashes. A snapshot preserves the historical integrity test and manifest. Only the historical test scope was amended to recognize the formally authorized Gate1B outputs; only that test hash changed in the historical Gate1 manifest.','',
            '## Amended gate decisions','',
            '| Gate | Status | Evidence / limit |','|---|---|---|',
            '| G1-1 | CONDITIONAL | Existing 20-library metadata/QC audit reused. Three-species expressed denominators: pan9373, basal8671, superficial8521. Marker-based mixed-lineage annotations retain their original review limits; TAC and differentiating states remain outside the shared-state analysis. |',
            f'| G1-2_AMENDED | CONDITIONAL | Mean wound direction positive for {int(controls.mean_direction_pass.sum())}/{len(controls)} available native in-vivo marker/contrast checks. All-pair agreement: {int(concordant.sum())}/{int(replicated.sum())} replicated checks; seven n=1 mouse-pool checks cannot establish replication. Three weak/inconsistent core contrasts prevent a universal replicated-control PASS. |',
            '| G1-3 | PASS | Exclusive tiers, both requested states, threshold grid, overlap stability and local-panel highlights computed. This is a completed descriptive analysis, not causal or clinical validation. |',
            f'| G1-4 | {verdicts["G1-4"]} | '+(f'ruff exit={verification["ruff_exit_code"]}; pytest exit={verification["pytest_exit_code"]}; passed={verification["passed"]}, skipped={verification.get("skipped",0)}. Full hash tests validate historical and Gate1B artifacts. Zero cell-level inference p-values.' if verification else 'Final lint/tests/hash verification pending; no cell-level inference p-values computed.')+' |','',
            '## Canonical controls and human-context divergence','',
            f'All34 available in-vivo native controls have positive mean log2FC; {int(controls.effect_ge_0_5.sum())}/34 also reach0.5. Core macaque MMP9 (+0.293657) and IL1B (+0.127045), and core mouse IL1B (+0.486550), fail all-pair library agreement. Macaque core KRT6A remains unavailable; it was checked in the two mechanical macaque contrasts instead. Mechanical mouse KRT6A is positive (+0.335466) but below0.5. These facts are retained explicitly.','',
            'The requested expectation that MMP9 and IL1B belong to Tier1A/1B conflicts with the required core macaque threshold and consistency criteria. Their actual primary assignments are reported below and tested without relaxing either requirement. Tier2A records human activity outside the qualifying in-vivo core; same-sign animal mechanical responses can remain present. This category must not be interpreted as human biological uniqueness or infection specificity.','',
            table(marker_tiers[['human_symbol','primary_tier','human_log2FC','macaque_log2FC','mouse_log2FC','macaque_consistency','human_same_sign_animal_cohorts']]),'',
            'The dedicated exvivo_vs_invivo_divergence_summary.tsv records the human KRT16/KRT6A/S100A8/S100A9 decreases and MMP9/IL1B/IL6/CXCL8/CCL20 increases alongside every available in-vivo comparison. Human CXCL8 retains the validated native IL8 alias; mouse CXCL8 remains NO_MOUSE_1TO1_ORTHOLOG. KRT17/S100A9/KRT6A and other non-strict sentinels stay in the native branch.','',
            '## Locked classification contract','',
            'Effects are recalculated only by stable ID from the sealed library_pseudobulk.tsv.gz. The existing CPM denominator contains all native features. Equal-library mean log2(CPM+1) differences, detection-fraction shifts and all wounded-versus-control library pairs are retained. All analyzed epithelial library/subsets contain at least30 cells. No cells are treated as biological replicates.','',
            'At each threshold0.25/0.5/1.0, qualifying support requires absolute log2FC at or above threshold and sign-matched all-pair consistency for replicated contrasts. Only the GSE247392 mechanical mouse n=1 pool may provide descriptive mechanical corroboration without estimable replicate consistency. Pool-only corroboration is flagged gene by gene. Macaque D1 and D3 share their D0 baseline; they are alternative time-context confirmations, not independent replication studies.','',
            'Priority is Tier1B, Tier1A, Tier2B, Tier2A, Tier3, then Tier4, as confirmed by the user. Tier1B requires the three core species plus mechanical support; Tier1A requires the two core animal species plus mechanical support and excludes Tier1B. Same-direction core support lacking mechanical confirmation is retained in Tier4 with unconfirmed/discordant reasons. Tier2B requires human and at least one macaque context, with no same-direction qualifying response in either mouse context. Absence of qualifying support means below threshold, inconsistent or unavailable evidence; it does not establish gene or biological absence. Tier2A covers remaining qualifying human activity outside the validated animal core. Tier3 is restricted to one species and may span datasets within that species. Mixed multi-species support that does not meet the required core pairing stays in Tier4 with an explicit reason.','',
            '## Primary counts at absolute log2FC >=0.5','',table(counts.reset_index()),'',
            'Each expressed ortholog has exactly one tier. The master table contains9373 pan-epithelial rows with basal/superficial tier and direction flags. gate1b_state_wound_program_tiers.tsv separately retains the8671 and8521 state-specific rows; a gene outside a state denominator is marked NOT_IN_STATE_EXPRESSED_DENOMINATOR, not assigned a zero effect.','',
            '## Threshold sensitivity','',table(grid),'',
            table(sensitivity[['state','threshold','combined_invivo_core_genes','combined_invivo_jaccard_vs_0_5']].drop_duplicates()),'',
            f'The pan-epithelial combined core contains {int(pan_stability.loc[0.25,"combined_invivo_core_genes"])} / {int(pan_stability.loc[0.5,"combined_invivo_core_genes"])} / {int(pan_stability.loc[1.0,"combined_invivo_core_genes"])} genes at thresholds0.25 /0.5 /1.0. Its Jaccard overlap with0.5 is {pan_stability.loc[0.25,"combined_invivo_jaccard_vs_0_5"]:.3f} at0.25 and {pan_stability.loc[1.0,"combined_invivo_jaccard_vs_0_5"]:.3f} at1.0. Program size and membership depend substantially on the effect threshold; the full primary set cannot be described as threshold-stable.','',
            'Per-tier Jaccard overlap, reference retention fractions and relative count changes are in tier_threshold_sensitivity.tsv. Combined-core overlap uses the union of1A and1B, so a context-driven transition between them does not count as loss of the in-vivo core. Jaccard is defined as1 for two empty sets.','']
    profiles = []
    for state,frame in {'pan_epithelial':pan,**{state:states[states.state==state] for state in ['Basal_Limbal','Superficial']}}.items():
        for tier in ['Tier_1B','Tier_1A','Tier_2A']:
            for panel,genes in PANELS.items():
                selected = frame[(frame.primary_tier==tier)&frame.human_symbol.isin(genes.split())]
                profiles.append({'state':state,'tier':tier,'local_panel':panel,'genes':len(selected),'symbols':'|'.join(sorted(selected.human_symbol)) or 'NONE'})
    profiles = pd.DataFrame(profiles)
    profiles.to_csv(OUT/'gate1b_local_panel_profiles.tsv',sep='\t',index=False)
    text += ['## Local functional profiles and ranked genes','',
             'Functional labels are limited to the canonical panels already present in the project. These are descriptive membership counts with incomplete coverage, not GO/pathway enrichment. Unannotated genes are explicitly labeled NO_LOCAL_PANEL_ANNOTATION; no pathway p-values are computed or inferred.','',
             table(profiles[profiles.state=='pan_epithelial'][['tier','local_panel','genes','symbols']]),'',
             'Ranking uses the weakest shared-core absolute effect together with the best qualifying mechanical confirmation: score=min(shared-core absolute effects, maximum qualifying mechanical absolute effect). Tier1B includes human in the shared-core minimum; Tier1A uses the two core animals. Stable human ID breaks ties. Tier2A highlights are ranked by absolute human effect. This ranking prioritizes descriptive cross-context effect support, not statistical significance.','']
    for tier in ['Tier_1B','Tier_1A']:
        for direction,title in [(1,'upregulated, requested top15'),(-1,'downregulated, requested top10')]:
            sub = top[(top.primary_tier==tier)&top.program_direction.eq(direction)]
            text += [f'### {tier} {title} (available={len(sub)})','',table(sub[['rank','human_symbol','hsapiens','human_log2FC','macaque_log2FC','mouse_log2FC','mechanical_macaque_D1_log2FC','mechanical_macaque_D3_log2FC','mechanical_mouse_log2FC','ranking_score','local_functional_annotation']]),'']
    pool_only = pan[pan.primary_tier.isin(['Tier_1A','Tier_1B'])&pan.mechanical_support_pool_only]
    text += ['## Key findings, interpretation boundaries and next step','',
             f'1. The primary combined in-vivo core contains{int(counts.loc["pan_epithelial","Combined_in_vivo_core"])} genes; {len(pool_only)} rely on mouse pooled mechanical support without replicated macaque mechanical confirmation. These genes carry a pool-only flag.','',
             '2. Species, intervention and human culture context remain confounded. Effect-size tiers summarize qualifying evidence under this contract; they do not identify causal species/culture effects or clinical biomarkers. State labels remain operational, and small native non-epithelial subsets retain the original sparse/descriptive warnings.','',
             '3. The next analysis requires explicit user approval for Phase2; infection DE and deconvolution remain unexecuted.','',
             'Reproduce with workspace .venv: src/gate1b/prepare.py, stratify.py, compatibility.py, report.py, seal.py. Original input hashes are verified before analysis. Historical Gate1 integrity tests now recognize the formal amendment while checking the unchanged historical report/stop record. Gate1B tests verify numerical thresholds, mutual exclusivity, native-control limitations, state flags, rankings, sensitivity and manifests.']
    (OUT/'GATE1B_CONSERVED_PROGRAM_REPORT.md').write_text('\n'.join(text)+'\n')


if __name__=='__main__':
    main()
