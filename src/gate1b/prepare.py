"""Snapshot historical integrity rules and verify every sealed input before analysis."""
import json

from common import AUDIT, OUT, ROOT, sha


def main():
    AUDIT.mkdir(exist_ok=True)
    for relative in ['tests/test_gate1_integrity.py','manifests/gate1_sha256.json']:
        target = AUDIT/relative.replace('/','__')
        if not target.exists():
            target.write_bytes((ROOT/relative).read_bytes())
    snapshot = json.loads((AUDIT/'manifests__gate1_sha256.json').read_text())
    (AUDIT/'authorization.json').write_text(json.dumps({
        'scope':'User formally authorized Gate1B from sealed effects only; no downloads, QC, clustering or Phase2',
        'classification_precedence':'1B -> 1A -> 2B -> 2A -> 3 -> 4; user confirmed 2B precedence and Tier4 unconfirmed multicohort support',
        'historical_report_sha256':snapshot['results/gate1/GATE1_AUDIT_REPORT.md'],
        'test_scope_amendment':'Historical hard-stop tests may recognize the formal Gate1B amendment; retain historical report, controls, stop record and all scientific outputs unchanged'},indent=2))
    paths = dict(snapshot)
    amendment_path = AUDIT/'test_scope_amendment.json'
    if amendment_path.exists():
        amendment = json.loads(amendment_path.read_text())
        assert paths['tests/test_gate1_integrity.py']==amendment['before_sha256']
        paths['tests/test_gate1_integrity.py'] = amendment['after_sha256']
    for name in ['gate0_sha256.json','gate0_5_sha256.json','gate1_raw_data_sha256.json']:
        paths.update(json.loads((ROOT/'manifests'/name).read_text()))
    for relative,expected in paths.items():
        assert sha(ROOT/relative)==expected, relative
    (OUT/'gate1b_input_seal_verification.json').write_text(json.dumps({
        'verified':True,'files':len(paths),'bytes':sum((ROOT/p).stat().st_size for p in paths),
        'historical_report_sha256':snapshot['results/gate1/GATE1_AUDIT_REPORT.md']},indent=2))
    print('All sealed Gate0/Gate0.5/Gate1 and raw input hashes verified',flush=True)


if __name__=='__main__':
    main()
