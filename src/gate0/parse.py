"""Lossless SOFT metadata parsing and supplementary HEAD verification."""
import concurrent.futures
import csv
import json
from collections import defaultdict

import requests

from fetch import RAW, ROOT, SEEDS

OUT = ROOT / 'results/gate0'
MISSING = 'MISSING_IN_GEO_SOFT'


def records(path):
    result = []
    record = None
    for line in path.read_text().splitlines():
        if line.startswith('^'):
            kind, accession = line[1:].split(' = ', 1)
            record = defaultdict(list)
            record['kind'] = [kind]
            record['accession'] = [accession]
            result.append(record)
        elif line.startswith('!') and ' = ' in line and record is not None:
            key, value = line[1:].split(' = ', 1)
            record[key].append(value)
    return result


def write(name, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open('w') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def head(url):
    url = url.replace('ftp://', 'https://')
    try:
        response = requests.head(url, timeout=40, allow_redirects=True)
        return {'url': url, 'status': response.status_code,
                'bytes': response.headers.get('Content-Length', 'MISSING_HTTP_HEAD'),
                'headers': json.dumps(dict(response.headers))}
    except requests.RequestException as exc:
        return {'url': url, 'status': 'UNVERIFIED', 'bytes': '', 'headers': str(exc)}


def main():
    summary, files = [], []
    for path in sorted(RAW.glob('GSE*.soft')):
        gse = path.stem
        recs = records(path)
        series = next(r for r in recs if r['kind'] == ['SERIES'])
        samples = [r for r in recs if r['kind'] == ['SAMPLE']]
        rows = []
        for sample in samples:
            row = {'GSE': gse, 'GSM': sample['accession'][0]}
            for field in ['title', 'source_name_ch1', 'organism_ch1', 'taxid_ch1',
                          'characteristics_ch1', 'treatment_protocol_ch1', 'extract_protocol_ch1',
                          'description', 'data_processing', 'platform_id', 'library_strategy',
                          'library_source']:
                row[field] = ' | '.join(sample.get('Sample_' + field, [MISSING]))
            row['independent_donor_count'] = MISSING
            row['pooling_status'] = MISSING
            characteristics = dict(v.split(': ', 1) for v in sample.get('Sample_characteristics_ch1', []) if ': ' in v)
            for field in ['sample number', 'gender', 'age', 'dissected tissue', 'treatment', 'diagnosis', 'organism cultured from ulcer']:
                row[field.replace(' ', '_')] = characteristics.get(field, MISSING)
            row['original_paper_verification_required'] = True
            if gse == 'GSE247392':
                row['independent_donor_count'] = '4 mice per condition; 1 independent pooled library'
                row['pooling_status'] = 'Within-condition cells combined before sequencing'
            if gse == 'GSE186433':
                row['independent_donor_count'] = '2 pooled donors' if characteristics.get('sample number') == '07+08' else '1 donor, shared across layers where present'
                row['pooling_status'] = characteristics.get('dissected tissue', MISSING)
            rows.append(row)
        write(f'gsm_audit_{gse}.tsv', rows)
        summary.append({'GSE': gse, 'seed': gse in SEEDS,
                        'title': ' | '.join(series['Series_title']),
                        'geo_reported_samples': len(series['Series_sample_id']),
                        'parsed_samples': len(samples),
                        'species': ' | '.join(sorted({r['organism_ch1'] for r in rows})),
                        'platform': ' | '.join(series['Series_platform_id']),
                        'platform_titles': ' | '.join(' | '.join(r.get('Platform_title', [])) for r in recs if r['kind'] == ['PLATFORM']),
                        'design': ' | '.join(series.get('Series_overall_design', [MISSING])),
                        'pmid': ' | '.join(series.get('Series_pubmed_id', [MISSING]))})
        for record in recs:
            for key, values in record.items():
                if 'supplementary_file' in key:
                    files.extend({'GSE': gse, 'accession': record['accession'][0], 'original_url': u}
                                 for u in values if u.startswith(('ftp:', 'http:','https:')))
    write('seed_datasets_summary.tsv', [r for r in summary if r['seed']])
    write('all_datasets_summary.tsv', summary)
    cache_path = RAW / 'supplementary_head_responses.json'
    cache = {r['url']:r for r in json.loads(cache_path.read_text())} if cache_path.exists() else {}
    def cached_head(url):
        return cache.get(url.replace('ftp://', 'https://')) or head(url)
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        heads = list(pool.map(cached_head, [r['original_url'] for r in files]))
    write('supplementary_files.tsv', [dict(r, **h) for r, h in zip(files, heads)])
    (RAW / 'supplementary_head_responses.json').write_text(json.dumps(heads, indent=2))


if __name__ == '__main__':
    main()
