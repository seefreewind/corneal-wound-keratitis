"""Download only Gate 2 processed data; validate exact sizes and gzip CRC."""
import concurrent.futures
import gzip
import json
import time

import pandas as pd
import requests

from common import OUT, RAW, ROOT, save_json, sha, verify_prior


def download(row):
    dest = RAW/row['url'].rsplit('/',1)[-1]
    expected = int(row['bytes'])
    if not dest.exists() or dest.stat().st_size!=expected:
        for attempt in range(4):
            try:
                with requests.get(row['url'],stream=True,timeout=(30,120)) as r:
                    r.raise_for_status()
                    with dest.with_suffix(dest.suffix+'.part').open('wb') as f:
                        for block in r.iter_content(2**20):
                            f.write(block)
                temp = dest.with_suffix(dest.suffix+'.part')
                assert temp.stat().st_size==expected
                temp.rename(dest)
                break
            except (requests.RequestException, AssertionError):
                if attempt==3:
                    raise
                time.sleep(3)
    if dest.suffix=='.gz':
        with gzip.open(dest,'rb') as f:
            while f.read(2**20):
                pass
    return dict(row, sha256=sha(dest), gzip_crc_verified=dest.suffix=='.gz')


def main():
    RAW.mkdir(parents=True,exist_ok=True)
    OUT.mkdir(parents=True,exist_ok=True)
    if not (OUT/'prior_manifest_verification.json').exists():
        save_json('prior_manifest_verification.json',verify_prior())
    files = pd.read_csv(ROOT/'results/gate0/supplementary_files.tsv',sep='\t',keep_default_na=False)
    wanted = {
        'GSE58291_Non-normalized_data_with_Gene_ID.txt.gz',
        'GSE58291_Bacterial_v_Control_normalized.txt.gz','GSE58291_Fungal_v_Control_normalized.txt.gz',
        'GSE58291_Bacterial_v_Fungal_normalized.txt.gz','GSE241715_normal_data.csv.gz',
        'GSE186433_filtered_counts.csv.gz','GSE186433_metadata_percell.csv.gz',
        'GSE154507_DeSeq2-Rs-7-7-2020.txt.gz','GSE154507_Partek_quantification_annotation.tar.gz',
        'GSE41147_RAW.tar',
        'GSE109806_MockFHVvsRaltFHV_gene_exp.diff.gz','GSE109806_MockFHVvsRaltFHV_genes.read_group_tracking.txt.gz',
        'GSE109806_MockVsRalt_gene_exp.diff.gz','GSE109806_MockVsRalt_genes.read_group_tracking.txt.gz',
        'GSE109806_transcriptome.gtf.gz'}
    rows = files[files.url.map(lambda u:u.rsplit('/',1)[-1] in wanted)][['GSE','accession','url','bytes']].to_dict('records')
    assert len(rows)==len(wanted)
    print(f'Downloading {len(rows)} files, {sum(int(r["bytes"]) for r in rows)/1e6:.1f} MB',flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        inventory = list(executor.map(download,rows))
    save_json('download_inventory.json',inventory)
    (ROOT/'manifests/gate2_raw_data_sha256.json').write_text(json.dumps(
        {str((RAW/r['url'].rsplit('/',1)[-1]).relative_to(ROOT)):r['sha256'] for r in inventory},indent=2)+'\n')
    print('All download sizes and CRCs verified',flush=True)


if __name__=='__main__':
    main()
