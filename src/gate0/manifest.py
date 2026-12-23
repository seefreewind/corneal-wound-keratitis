"""SHA256 of immutable fetched evidence and project artifacts; excludes itself."""
import hashlib
import json

from fetch import ROOT


def main():
    paths = []
    for folder in ['data/raw/metadata', 'results/gate0', 'src', 'tests']:
        paths.extend(p for p in (ROOT / folder).rglob('*') if p.is_file()
                     and not p.name.startswith('._') and '__pycache__' not in p.parts
                     and p.suffix not in {'.pyc', '.log'})
    paths += [ROOT / 'pyproject.toml', ROOT / 'requirements.txt']
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in sorted(paths)}
    (ROOT / 'manifests/gate0_sha256.json').write_text(json.dumps(hashes, indent=2)+'\n')


if __name__ == '__main__':
    main()
