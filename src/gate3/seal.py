"""Seal only Gate 3 artifacts while preserving all earlier manifests byte-for-byte."""
import json

from common import OUT, ROOT, sha


def main():
    prior = json.loads((OUT/'prior_manifest_verification.json').read_text())
    for name,evidence in prior.items():
        assert sha(ROOT/'manifests'/name)==evidence['manifest_sha256'],name
    paths = [ROOT/'tests/test_gate3_integrity.py']
    for folder in [ROOT/'src/gate3',OUT]:
        paths += [p for p in folder.rglob('*') if p.is_file() and not p.name.startswith('._')
                  and '__pycache__' not in p.parts and not p.name.endswith('.log')]
    hashes = {str(p.relative_to(ROOT)):sha(p) for p in sorted(paths)}
    (ROOT/'manifests/gate3_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')
    print('Gate3 sealed',len(hashes),'artifacts; prior manifests unchanged',flush=True)


if __name__=='__main__':
    main()
