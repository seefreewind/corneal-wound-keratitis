"""Live BioMart homology metadata with reciprocal three-edge validation."""
import concurrent.futures
import csv
import io
import json

from fetch import RAW, fetch
from parse import write

GENES = 'KRT12 KRT6A KRT16 KRT17 S100A8 S100A9 MMP9 CXCL8 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4 ISG15 IFIT1 IRF7 STAT1 FOS JUN KLF4'.split()
SPECIES = ['hsapiens', 'mfascicularis', 'mmusculus']
URL = 'https://www.ensembl.org/biomart/martservice'


def query(source, target=None):
    attrs = ['ensembl_gene_id', 'external_gene_name', 'gene_biotype']
    if target:
        attrs = ['ensembl_gene_id', 'external_gene_name']
        attrs += [target + '_homolog_ensembl_gene', target + '_homolog_orthology_type']
    xml = '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="' + source + '_gene_ensembl" interface="default">' + ''.join(f'<Attribute name="{a}" />' for a in attrs) + '</Dataset></Query>'
    name = f'biomart_v2_{source}_{target or "genes"}.tsv'
    blob = fetch(URL, name, {'query': xml})
    text = blob.decode()
    if 'ERROR' in text or 'Query ERROR' in text or '<html' in text.lower():
        raise ValueError(text[:1000])
    rows = list(csv.reader(io.StringIO(text), delimiter='\t'))
    if target:
        rows = [r[:2] + [''] + r[2:] for r in rows]
    return rows


def main():
    fetch(URL, 'biomart_registry.xml', {'type': 'registry'})
    fetch(URL, 'biomart_datasets.tsv', {'type': 'datasets', 'mart': 'ENSEMBL_MART_ENSEMBL'})
    fetch('https://www.ensembl.org/info/website/archives/index.html', 'ensembl_archives.html')
    jobs = [(s, None) for s in SPECIES] + [(SPECIES[a], SPECIES[b]) for a,b in [(0,1),(0,2),(1,2)]]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        results = dict(zip(jobs, pool.map(lambda pair: query(*pair), jobs)))
    pc = {s: {r[0] for r in results[s,None] if len(r)>=3 and r[2]=='protein_coding'} for s in SPECIES}
    edges = {}
    counts = []
    for source,target in jobs[3:]:
        edges[source,target] = {(r[0],r[3]) for r in results[source,target] if len(r)>=5 and r[4]=='ortholog_one2one' and r[0] in pc[source] and r[3] in pc[target]}
        counts.append({'comparison': source+'--'+target, 'protein_coding_one2one':len(edges[source,target])})
    hm, hu, mu = [edges[j] for j in jobs[3:]]
    mouse_by_human = dict(hu)
    triples = [(h,m,mouse_by_human[h]) for h,m in hm if h in mouse_by_human and (m,mouse_by_human[h]) in mu]
    write('ortholog_threeway.tsv', [dict(zip(SPECIES,t)) for t in sorted(triples)], SPECIES)
    rows = []
    for gene in GENES:
        row = {'gene':gene}
        ids = {r[0] for r in results['hsapiens',None] if len(r)>1 and r[1]==gene}
        row['human_ensembl_ids'] = '|'.join(sorted(ids))
        for target in SPECIES[1:]:
            matches = [r for r in results['hsapiens',target] if r[0] in ids and len(r)>=5 and r[3]]
            row[target+'_status'] = '|'.join(sorted({r[4] for r in matches})) or 'no_ortholog'
            row[target+'_ids'] = '|'.join(sorted({r[3] for r in matches}))
        row['strict_threeway_retained'] = any(t[0] in ids for t in triples)
        rows.append(row)
    write('ortholog_sentinel_audit.tsv', rows)
    (RAW.parent.parent.parent / 'results/gate0/ortholog_counts.json').write_text(json.dumps({'release':json.loads((RAW/'ensembl_info_data.json').read_text()), 'protein_coding_genes':{s:len(pc[s]) for s in SPECIES},'pairwise':counts,'strict_threeway':len(triples)},indent=2))


if __name__ == '__main__':
    main()
