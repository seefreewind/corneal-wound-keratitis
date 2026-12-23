"""Pin a release-116 transcript/synonym bridge; never infer across assemblies by prefix."""
import json

import requests

from common import RAW, ROOT, sha


def main():
    url = 'https://jun2026.archive.ensembl.org/biomart/martservice'
    attrs = ['ensembl_gene_id','ensembl_transcript_id','external_gene_name','external_synonym']
    xml = '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="fcatus_gene_ensembl" interface="default">'+''.join(f'<Attribute name="{a}" />' for a in attrs)+'</Dataset></Query>'
    r = requests.get(url,params={'query':xml},timeout=180)
    r.raise_for_status()
    assert r.text.startswith('ENSFCTG'),r.text[:300]
    path = RAW/'cat116_transcript_synonym_bridge.tsv'
    path.write_bytes(r.content)
    evidence = {'release':116,'url':r.url,'bytes':len(r.content),'sha256':sha(path),'policy':'Exact current gene/transcript/synonym match only; multi-gene matches quarantined'}
    tests = {}
    for old in ['ENSFCAG00000024737','ENSFCAT00000011707']:
        response = requests.get('https://rest.ensembl.org/archive/id/'+old,params={'content-type':'application/json'},timeout=60)
        response.raise_for_status()
        tests[old] = response.json()
    evidence['legacy_history_spot_checks_not_systematic_mapping'] = tests
    evidence['history_caveat'] = 'REST can describe Felis_catus_9.0 while accepted fcatus BioMart uses ENSFCTG; do not equate assemblies or substitute these REST endpoints'
    (RAW/'cat116_transcript_synonym_bridge.provenance.json').write_text(json.dumps(evidence,indent=2)+'\n')
    manifest = ROOT/'manifests/gate2_raw_data_sha256.json'
    h = json.loads(manifest.read_text())
    for p in [path,RAW/'cat116_transcript_synonym_bridge.provenance.json']:
        h[str(p.relative_to(ROOT))] = sha(p)
    manifest.write_text(json.dumps(h,indent=2)+'\n')


if __name__=='__main__':
    main()
