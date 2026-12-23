"""User-authorized stage-scoped coverage amendment; snapshot before editing."""
import hashlib
import json

from common import RAW, ROOT


def main():
    targets = ['tests/test_gate0_integrity.py','tests/test_gate0_5_integrity.py',
               'manifests/gate0_sha256.json','manifests/gate0_5_sha256.json']
    snapshot = RAW/'previous_integrity_snapshots'
    snapshot.mkdir(exist_ok=True)
    for relative in targets:
        dst = snapshot/relative.replace('/','__')
        if not dst.exists():
            dst.write_bytes((ROOT/relative).read_bytes())
    path = ROOT/targets[0]
    text = path.read_text()
    old = "['data/raw/metadata', 'results/gate0', 'src', 'tests']"
    new = "['data/raw/metadata', 'results/gate0', 'src/gate0']"
    if old in text:
        text = text.replace(old,new)
        text += '\n\ndef test_original_test_source_is_sealed():\n    hashes = json.loads((ROOT / "manifests/gate0_sha256.json").read_text())\n    name = "tests/test_gate0_integrity.py"\n    assert hashes[name] == hashlib.sha256((ROOT / name).read_bytes()).hexdigest()\n'
        path.write_text(text)
    path = ROOT/targets[1]
    text = path.read_text()
    old = 'assert all(current[k]==v for k,v in original.items())'
    new = '''amendment = json.loads((ROOT/'data/raw/gate1/manifest_scope_amendment.json').read_text())
    allowed = amendment['authorized_changed_tests']
    assert all(current[k]==v for k,v in original.items() if k not in allowed)
    assert all(current[k]==allowed[k]['after_sha256'] for k in allowed if k in current)'''
    if old in text:
        path.write_text(text.replace(old,new))
    changed = {}
    for relative in targets[:2]:
        before = (snapshot/relative.replace('/','__')).read_bytes()
        changed[relative] = {'before_sha256':hashlib.sha256(before).hexdigest(),'after_sha256':hashlib.sha256((ROOT/relative).read_bytes()).hexdigest()}
    (RAW/'manifest_scope_amendment.json').write_text(json.dumps({
        'authorization':'User explicitly approved fixing stage-scoped coverage and resealing affected manifests in this turn',
        'authorized_changed_tests':changed,
        'protected':'All previous raw data, parsed outputs, scientific scripts and reports remain byte-identical'},indent=2))


if __name__=='__main__':
    main()
