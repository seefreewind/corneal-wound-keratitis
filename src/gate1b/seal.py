"""Seal new Gate1B artifacts while preserving every historical scientific hash."""
import json

from common import AUDIT, OUT, ROOT, sha

OUTPUTS = ['gate1b_input_seal_verification.json','gate1b_stable_id_wound_effects.tsv.gz','gate1b_amended_positive_controls.tsv',
           'exvivo_vs_invivo_divergence_summary.tsv','cross_species_wound_program_tiers.tsv','gate1b_state_wound_program_tiers.tsv',
           'tier_threshold_sensitivity.tsv','tier_pathway_highlights.tsv','gate1b_local_panel_profiles.tsv','gate1b_amendment.json',
           'gate1b_verdicts.json','GATE1B_CONSERVED_PROGRAM_REPORT.md']


def main():
    original = json.loads((AUDIT/'manifests__gate1_sha256.json').read_text())
    current = json.loads((ROOT/'manifests/gate1_sha256.json').read_text())
    assert set(original)==set(current)
    assert all(original[p]==current[p] for p in original if p!='tests/test_gate1_integrity.py')
    assert sha(OUT/'GATE1_AUDIT_REPORT.md')==original['results/gate1/GATE1_AUDIT_REPORT.md']
    paths = [OUT/name for name in OUTPUTS]
    if (OUT/'gate1b_verification_observed.json').exists():
        paths.append(OUT/'gate1b_verification_observed.json')
    for folder in [ROOT/'src/gate1b',AUDIT]:
        paths.extend(p for p in folder.rglob('*') if p.is_file() and not p.name.startswith('._') and '__pycache__' not in p.parts)
    paths += [ROOT/'tests/test_gate1b_tiers.py',ROOT/'tests/test_gate1_integrity.py',ROOT/'manifests/gate1_sha256.json']
    (ROOT/'manifests/gate1b_sha256.json').write_text(json.dumps({str(p.relative_to(ROOT)):sha(p) for p in sorted(set(paths))},indent=2)+'\n')


if __name__=='__main__':
    main()
