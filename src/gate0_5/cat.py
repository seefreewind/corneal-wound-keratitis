"""Release-116 cat ortholog extension, restricted to protein-coding endpoints."""
import concurrent.futures
import csv
import io
import json
import re

from common import RAW, ROOT, fetch, write

URL = 'https://jun2026.archive.ensembl.org/biomart/martservice'
GENES = 'KRT12 KRT6A KRT16 KRT17 S100A8 S100A9 MMP9 CXCL8 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4 ISG15 IFIT1 IRF7 STAT1 FOS JUN KLF4'.split()


def query(source,target=None):
    attrs = ['ensembl_gene_id','external_gene_name']
    attrs += [target+'_homolog_ensembl_gene',target+'_homolog_orthology_type'] if target else ['gene_biotype']
    xml = '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="'+source+'_gene_ensembl" interface="default">'+''.join(f'<Attribute name="{a}" />' for a in attrs)+'</Dataset></Query>'
    text = fetch(URL,f'cat_biomart_{source}_{target or "genes"}.tsv',{'query':xml}).decode()
    if 'ERROR' in text or '<html' in text.lower():
        raise ValueError(text[:300])
    return list(csv.reader(io.StringIO(text),delimiter='\t'))


def main():
    registry = fetch(URL,'cat_registry.xml',{'type':'registry'}).decode()
    assert re.search(r'ensembl_mart_116\b',registry)
    jobs = [('fcatus',None),('hsapiens','fcatus')]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        cat, pairs = list(pool.map(lambda pair:query(*pair),jobs))
    with (ROOT/'data/raw/metadata/biomart_v2_hsapiens_genes.tsv').open() as f:
        human = list(csv.reader(f,delimiter='\t'))
    hpc = {r[0] for r in human if len(r)>2 and r[2]=='protein_coding'}
    cpc = {r[0] for r in cat if len(r)>2 and r[2]=='protein_coding'}
    edges = {(r[0],r[2]) for r in pairs if len(r)>3 and r[3]=='ortholog_one2one' and r[0] in hpc and r[2] in cpc}
    write('human_cat_one2one.tsv',[{'human':h,'cat':c} for h,c in sorted(edges)],['human','cat'])
    rows = []
    for gene in GENES:
        ids = {r[0] for r in human if r[1]==gene}
        matched = [r for r in pairs if r[0] in ids and len(r)>3 and r[2]]
        rows.append({'gene':gene,'human_ids':'|'.join(sorted(ids)), 'cat_ids':'|'.join(sorted({r[2] for r in matched})),
                     'cat_orthology_status':'|'.join(sorted({r[3] for r in matched})) or 'no_ortholog',
                     'protein_coding_one2one_retained':any(h in ids for h,c in edges),'release':116})
    write('cat_ortholog_audit.tsv',rows)
    (RAW/'cat_ortholog_counts.json').write_text(json.dumps({'release':116,'archive_url':URL,'cat_protein_coding_genes':len(cpc),'human_cat_protein_coding_one2one':len(edges)},indent=2))


if __name__=='__main__':
    main()
