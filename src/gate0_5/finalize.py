"""Preserve Gate 0 hashes, add new source coverage, and seal Gate 0.5."""
import hashlib
import json

from common import OUT, RAW, ROOT


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    for name in ['results_publications_gate0_5.log','results_peek_gate0_5.log']:
        path = ROOT/name
        if path.exists():
            path.rename(OUT/name)
    old_path = ROOT/'manifests/gate0_sha256.json'
    snapshot = RAW/'gate0_original_manifest.json'
    if not snapshot.exists():
        snapshot.write_bytes(old_path.read_bytes())
    original = json.loads(snapshot.read_text())
    for name, expected in original.items():
        assert digest(ROOT/name)==expected, f'Original Gate 0 file changed: {name}'
    expanded = dict(original)
    new_paths = sorted((ROOT/'src/gate0_5').glob('*.py')) + [ROOT/'tests/test_gate0_5_integrity.py']
    for path in new_paths:
        if path.name.startswith('._'):
            continue
        expanded[str(path.relative_to(ROOT))] = digest(path)
    old_path.write_text(json.dumps(expanded,indent=2)+'\n')
    (RAW/'gate0_manifest_extension.json').write_text(json.dumps({
        'policy':'Add new source/test entries only; preserve every original path/hash',
        'original_manifest_sha256':digest(snapshot),
        'added_paths':sorted(set(expanded)-set(original))},indent=2))
    paths = []
    for folder in ['src/gate0_5','data/raw/gate0_5','results/gate0_5']:
        paths.extend(p for p in (ROOT/folder).rglob('*') if p.is_file()
                     and not p.name.startswith('._') and '__pycache__' not in p.parts
                     and p.suffix not in {'.pyc','.log'})
    paths += [ROOT/'tests/test_gate0_5_integrity.py',old_path]
    hashes = {str(p.relative_to(ROOT)):digest(p) for p in sorted(paths)}
    (ROOT/'manifests/gate0_5_sha256.json').write_text(json.dumps(hashes,indent=2)+'\n')


if __name__=='__main__':
    main()
