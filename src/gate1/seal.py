"""Reseal only authorized compatibility changes, preserving historical hashes."""
import hashlib
import json

from common import OUT, RAW, ROOT


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def main():
    snapshot = RAW/'previous_integrity_snapshots'
    allowed = {'tests/test_gate0_integrity.py','tests/test_gate0_5_integrity.py','manifests/gate0_sha256.json'}
    for phase in ['gate0','gate0_5']:
        hashes = json.loads((snapshot/f'manifests__{phase}_sha256.json').read_text())
        for name,expected in hashes.items():
            if name not in allowed:
                assert sha(ROOT/name)==expected, f'Protected previous-stage artifact changed: {name}'
            else:
                hashes[name] = sha(ROOT/name)
        (ROOT/f'manifests/{phase}_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    verdicts = json.loads((OUT/'gate1_verdicts.json').read_text())
    # Lint/tests are executed after sealing. Their final observed outcome is kept in logs.
    paths = []
    for folder in [ROOT/'src/gate1',RAW,OUT]:
        paths.extend(p for p in folder.rglob('*') if p.is_file() and not p.name.startswith('._')
                     and '__pycache__' not in p.parts and p.suffix not in {'.log','.pyc','.part'}
                     and not (folder==RAW and p.stat().st_size>100*1024*1024))
    paths += [ROOT/'tests/test_gate1_integrity.py',ROOT/'manifests/gate1_raw_data_sha256.json']
    (ROOT/'manifests/gate1_sha256.json').write_text(json.dumps({str(p.relative_to(ROOT)):sha(p) for p in sorted(set(paths))},indent=2)+'\n')
    assert verdicts


if __name__=='__main__':
    main()
