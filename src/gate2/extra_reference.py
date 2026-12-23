"""Fetch a version-pinned published leukocyte expression reference for NNLS."""
import json

import requests

from common import RAW, ROOT, sha


def main():
    api = 'https://api.github.com/repos/Moonerss/CIBERSORT/commits?path=inst/extdata/LM22.txt&per_page=1'
    response = requests.get(api,timeout=60)
    response.raise_for_status()
    commit = response.json()[0]['sha']
    url = f'https://raw.githubusercontent.com/Moonerss/CIBERSORT/{commit}/inst/extdata/LM22.txt'
    r = requests.get(url,timeout=60)
    r.raise_for_status()
    p = RAW/'LM22.txt'
    p.write_bytes(r.content)
    provenance = {'url':url,'repository_commit':commit,'sha256':sha(p),
       'original_reference':'Newman et al 2015, doi:10.1038/nmeth.3337',
       'use':'NNLS reference only; CIBERSORT software not run; relative leukocyte transcript mixture, not validated cell fractions'}
    (RAW/'LM22.provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    path = ROOT/'manifests/gate2_raw_data_sha256.json'
    hashes = json.loads(path.read_text())
    for p in [p,RAW/'LM22.provenance.json']:
        hashes[str(p.relative_to(ROOT))] = sha(p)
    path.write_text(json.dumps(hashes,indent=2)+'\n')


if __name__=='__main__':
    main()
