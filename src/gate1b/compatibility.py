"""Scope historical hard-stop tests to their original gate plus formal Gate1B."""
import json

from common import AUDIT, OUT, ROOT, sha


def main():
    authorization = json.loads((AUDIT/'authorization.json').read_text())
    amendment = {
        'authorization':'User Gate1B request explicitly amends biological controls and authorizes stratification from sealed pseudobulk',
        'historical_report_sha256':authorization['historical_report_sha256'],
        'historical_stop_record_preserved':True,'phase2_started':False,
        'precedence':['Tier_1B','Tier_1A','Tier_2B','Tier_2A','Tier_3','Tier_4'],
        'unconfirmed_multicohort_concordance':'Tier_4 with explicit reason',
        'qualification':'|log2FC|>=threshold plus sign-matched all-pair library consistency for replicated contrasts; mouse mechanical n=1 pool accepted descriptively only',
        'tier2B_mouse_rule':'No same-sign qualifying support in either core mouse or mechanical mouse',
        'tier2A_scope':'Human-active outside qualifying in-vivo core after Tier2B; may retain same-sign animal comparator responses, not necessarily human-specific',
        'tier3_scope':'Qualifying responses restricted to one species; may span that species datasets',
        'ranking':'Descending minimum of shared-core absolute effects and best qualifying mechanical absolute effect; stable human ID breaks ties',
    }
    (OUT/'gate1b_amendment.json').write_text(json.dumps(amendment,indent=2))
    path = ROOT/'tests/test_gate1_integrity.py'
    before = (AUDIT/'tests__test_gate1_integrity.py').read_text()
    helper = '''def amended_gate_active():
    path = OUT/'gate1b_amendment.json'
    if not path.exists():
        return False
    amendment = json.loads(path.read_text())
    assert not amendment['phase2_started'] and amendment['historical_stop_record_preserved']
    assert digest(OUT/'GATE1_AUDIT_REPORT.md')==amendment['historical_report_sha256']
    return True


'''
    text = before.replace('def test_positive_control_and_hard_stop_policy():',helper+'def test_positive_control_and_hard_stop_policy():')
    text = text.replace("        assert not (OUT/'cross_species_wound_program_tiers.tsv').exists()",
                        "        if amended_gate_active():\n            assert len(read('cross_species_wound_program_tiers.tsv'))==9373\n        else:\n            assert not (OUT/'cross_species_wound_program_tiers.tsv').exists()")
    text = text.replace("def test_tier_table_or_explicit_biological_block():\n",'''def test_tier_table_or_explicit_biological_block():
    if amended_gate_active():
        rows = read('cross_species_wound_program_tiers.tsv')
        assert len(rows)==9373 and all(r['state']=='pan_epithelial' for r in rows)
        assert len(read('tier_threshold_sensitivity.tsv'))==3*3*6
        assert not any(k.lower() in {'p','pval','p_value','p-value','pvals','padj','pvals_adj'} for k in rows[0])
        return
''')
    assert text!=before
    path.write_text(text)
    original = json.loads((AUDIT/'manifests__gate1_sha256.json').read_text())
    original_test_sha = original['tests/test_gate1_integrity.py']
    assert sha(AUDIT/'tests__test_gate1_integrity.py')==original_test_sha
    original['tests/test_gate1_integrity.py'] = sha(path)
    (ROOT/'manifests/gate1_sha256.json').write_text(json.dumps(original,indent=2)+'\n')
    (AUDIT/'test_scope_amendment.json').write_text(json.dumps({
        'file':'tests/test_gate1_integrity.py','before_sha256':original_test_sha,'after_sha256':sha(path),
        'reason':'Historical gate remains FAIL; formal Gate1B authorizes new 9373-row tiers. Preserve original tests/manifest; change only this test hash in historical manifest.',
        'historical_report_sha256':authorization['historical_report_sha256']},indent=2))


if __name__=='__main__':
    main()
