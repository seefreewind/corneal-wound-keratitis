"""Seal only new Gate 2 files; never edit or reseal a prior phase."""
import json

from common import OUT, RAW, ROOT, sha


def main():
    paths = []
    for folder in [ROOT/'src/gate2',OUT]:
        paths += [p for p in folder.rglob('*') if p.is_file() and not p.name.startswith('._')
                  and '__pycache__' not in p.parts and not p.name.endswith('.log')]
    paths += [ROOT/'tests/test_gate2_integrity.py',ROOT/'manifests/gate2_raw_data_sha256.json']
    raw_seal = json.loads((ROOT/'manifests/gate2_raw_data_sha256.json').read_text())
    for p in RAW.iterdir():
        if p.is_file() and not p.name.startswith('._'):
            assert str(p.relative_to(ROOT)) in raw_seal,p
            assert sha(p)==raw_seal[str(p.relative_to(ROOT))],p
    previous = json.loads((OUT/'prior_manifest_verification.json').read_text())
    for name,entry in previous.items():
        assert sha(ROOT/'manifests'/name)==entry['manifest_sha256'],name
    manifest = {str(p.relative_to(ROOT)):sha(p) for p in sorted(set(paths))}
    (ROOT/'manifests/gate2_sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(f'Sealed {len(manifest)} Gate 2 artifacts and verified {len(raw_seal)} raw files',flush=True)


if __name__=='__main__':
    main()
