"""Additional metadata-field peek after the initial conservative text cap."""
import csv

from common import ROOT, write
from peek import peek


def main():
    # Preserve initial peek; request a fresh cache key through a harmless query string
    # is unnecessary: the transposed metadata has only six complete rows in the cap.
    # Record additional fields from the tiny header representation by bounded line streaming.
    import gzip
    import json
    import requests
    from common import RAW
    url = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE247nnn/GSE247392/suppl/GSE247392_Cornea_metadata.txt.gz'
    rows = []
    with requests.get(url,stream=True,headers={'Range':'bytes=0-4194303','Accept-Encoding':'identity'},timeout=60) as r:
        r.raise_for_status()
        assert int(r.headers['Content-Length']) < 5*1024*1024
        with gzip.GzipFile(fileobj=r.raw) as f:
            for i in range(30):
                line = f.readline(2*1024*1024)
                if not line:
                    break
                rows.append({'row_index':i,'first_field':line.split(b' ',1)[0].decode(),'row_bytes':len(line),'complete_row':line.endswith(b'\n')})
        (RAW/'GSE247392_metadata_field_peek.json').write_text(json.dumps({'url':url,'status':r.status_code,'fields':rows},indent=2))
    write('metadata_field_peek.tsv',rows)
    with (ROOT/'results/gate0/supplementary_files.tsv').open() as f:
        files = list(csv.DictReader(f,delimiter='\t'))
    for r in files:
        if r['GSE']=='GSE109806' and r['url'].endswith(('gene_exp.diff.gz','transcriptome.gtf.gz')):
            peek((r['GSE'],r['url'],30))


if __name__=='__main__':
    main()
