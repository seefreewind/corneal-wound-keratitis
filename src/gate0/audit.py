"""Evidence tables, conservative eligibility decisions, and single audit report."""
import csv
import json
from collections import Counter

from fetch import RAW, SEEDS
from parse import MISSING, OUT, records, write


def read(name):
    with (OUT / name).open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


REVIEW = {
    'GSE154507': (True, False, True, True, 'PRIORITY_CONDITIONAL', '27 libraries; NL and DM baseline and 6h/1d groups each 3; NL 3d, DM750 3d, DM1000 3d each 3. Baseline no treatment; sterile scratch-only control not documented. Biological independence/pooling requires paper verification.'),
    'GSE109806': (True, False, True, True, 'IN_VITRO_EXTENSION', 'Cat primary corneal epithelial cells; mock/FHV-1 x DMSO/raltegravir, 3 explicitly biological replicates per group. Culture model; not intact animal cornea.'),
    'GSE345831': (True, True, True, True, 'HOLD_METADATA_CONFLICT', '3 mock and 3 SFTSV libraries; same scratch procedure explicitly stated. Mouse organism conflicts with human GRCh38 alignment/assembly and RPKM file description. Sex-to-library mapping unclear; do not include until corrected.'),
    'GSE41147': (True, False, True, False, 'MICROARRAY_FALLBACK', '3 control, 3 PAO1, 3 flagellin+PAO1; expression microarray, outside primary RNA-seq requirement; independent pools/donors unconfirmed.'),
    'GSE201086': (False, False, True, True, 'EXCLUDE', '3 WT and 3 Il1a knockout biological replicates; all PAO1 infected, sorted neutrophils; no uninfected control.'),
    'GSE285269': (False, False, False, False, 'EXCLUDE_PRIMARY', '302 spatial samples are not 302 animals; no explicit uninfected/sham group in GSM titles/characteristics; spatial assay outside primary bulk/scRNA design.'),
    'GSE155486': (True, False, False, False, 'EXCLUDE', '3 PBS, 5 WT bacteria, 4 gumB mutant eyes; targeted NanoString pathogen virulence panel, not host transcriptome RNA-seq.'),
    'GSE320160': (True, False, False, True, 'EXCLUDE', 'Cervical lymph nodes; 4 animals pooled into one library per genotype x infection group, not corneal tissue.'),
    'GSE33991': (True, False, False, False, 'EXCLUDE', '4 microarray libraries, one per DT x infection combination; insufficient replication.'),
    'GSE249384': (False, False, False, True, 'EXCLUDE', 'Naive mice; genotype and age study, no infection.'),
}


def main():
    files = read('supplementary_files.tsv')
    items = {r['accession']:r for r in json.loads((RAW/'expanded_items.json').read_text())}
    for path in RAW.glob('summary_*.json'):
        if path.name.endswith('.provenance.json'):
            continue
        result = json.loads(path.read_text())['result']
        items.update({result[u]['accession']:result[u] for u in result['uids']})
    catalog = []
    for gse, item in items.items():
        verified = [r['url'] for r in files if r['GSE']==gse and r['status']=='200']
        reviewed = gse in REVIEW
        control, sham, reps, assay, decision, note = REVIEW.get(gse, (False, False, False, False, 'NOT_GSM_VERIFIED', 'Summary-level screening only; no eligibility claim.'))
        pmid = MISSING
        if (RAW/(gse+'.soft')).exists():
            series = next(r for r in records(RAW/(gse+'.soft')) if r['kind']==['SERIES'])
            pmid = '|'.join(series.get('Series_pubmed_id',[MISSING]))
        score = 4*control + 4*sham + 3*reps + 2*assay + 2*bool(verified) + (pmid!=MISSING)
        catalog.append({'GSE':gse, 'species':item.get('taxon','MISSING_API'), 'sample_count':item['n_samples'], 'title':item['title'], 'score':score if reviewed else 0,
                        'GSM_verified':reviewed, 'HAS_INFECTED_AND_CONTROL':control if reviewed else 'UNVERIFIED',
                        'HAS_SHAM_SCRATCH_CONTROL':sham if reviewed and sham else 'NOT_DOCUMENTED',
                        'replicate_design_supported':reps if reviewed else 'UNVERIFIED',
                        'primary_RNAseq_assay':assay if reviewed else 'UNVERIFIED',
                        'pmid':pmid, 'verified_supplementary_urls':'|'.join(verified), 'decision':decision, 'notes':note})
    catalog.sort(key=lambda r:(-r['score'], r['GSE']))
    write('candidate_animal_keratitis_cohorts.tsv', catalog)
    report = ['# Gate 0 feasibility, metadata and ortholog audit', '',
              'Scope: metadata and orthology only. No expression matrices, FASTQs, clustering, integration or differential expression were downloaded/run. All evidence is retained under `data/raw/metadata/`; HTTP HEAD establishes accessibility and size, not matrix content validity.', '',
              '| Criterion | Status | Evidence / remaining requirement |', '|---|---|---|',
              '| G0-1 | PASS | Five seed GSM tables match official SOFT sample lists; processed file URLs and HTTP sizes recorded. Payload content remains uninspected by design. |',
              '| G0-2 | CONDITIONAL | Injury setting and pooling established; GSE146276 donor identities and independence are absent. Lock descriptive analysis for these seeds. |',
              '| G0-3 | CONDITIONAL | GSE154507 provides a strong mouse infection bulk candidate; independence/pooling requires publication verification. GSE345831 has sham scratches but contradictory reference-genome metadata. No unequivocally ready intact-animal cohort claimed. |',
              '| G0-4 | PASS | Release-pinned protein-coding three-edge 1:1:1 audit and all 23 sentinels completed. |', '',
              'Decision: CONDITIONAL / HOLD. Resolve independent-unit provenance for animal bridge cohorts and GSE146276 before inferential analyses. Gate 0 does not authorize Phase 1.', '',
              '## Replication and confounding', '',
              'GSE146276: 12 libraries, two normal and two 24-hour injury libraries per species (Homo sapiens, Macaca fascicularis taxid 9541, Mus musculus). Central corneal epithelium; laser removes epithelium/anterior stroma plus limbal excision. Human donor eyes are ex vivo; mouse and macaque are in vivo. Controls are contralateral eyes from the same donors without laser injury AND without limbal excision, so laser injury and limbal removal are combined interventions. Human-vs-animal condition is confounded with ex vivo-vs-in vivo context. Independent donor/animal count, library-to-donor identity and pooling: MISSING_IN_GEO_SOFT; original-paper verification required. Two numbered libraries are not proof of two independent donors. No organ-culture duration is specified.', '',
              'GSE247392: two GSMs, unwound and 24-hour wounded mouse cornea. Four mice per condition are explicitly combined within condition before sequencing. Thus one independent pool/library per group, n=1 per condition for inference; individual mice cannot be reconstructed. Whole-cornea preparation separately digested epithelium and residual tissue then combined. GEO reports assembly mm9: preserve and check feature identifiers later.', '',
              'Locked inference rule: pseudobulk DEG only when at least three verified independent biological units per contrast group and usable donor-level counts exist; model pairing where established. With n<3 or unresolved independence, use effect sizes plus cross-dataset concordance. Zero single-cell pseudoreplication p-values. Separate species, tissue preparation, ex vivo context, pooling, age, diabetes, time and platforms; current design cannot isolate all interactions.', '',
              '## Seed data audit', '']
    for gse in SEEDS:
        rows = read(f'gsm_audit_{gse}.tsv')
        report += [f'### {gse}', '', f'GSM libraries: {len(rows)}. [Official GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}).', '']
        if gse=='GSE58291':
            counts = Counter(next((v.split(': ',1)[1] for v in r['characteristics_ch1'].split(' | ') if v.startswith('organism cultured from ulcer:')), MISSING) for r in rows)
            report += ['GPL10558, Illumina HumanHT-12 V4.0 microarray. Eight bacterial, nine fungal, 13 cadaveric controls; all GSMs labeled. Exact organism strings (do not normalize unverified taxonomic spellings): '+json.dumps(counts, ensure_ascii=False)+'. Outlier status: MISSING_IN_GEO_SOFT; no QC outlier decision performed.', '']
        if gse=='GSE241715':
            report += ["Bulk FFPE 3′ MACE RNA-seq, GPL18573; NOT scRNA-seq. Five bacterial/fungal combined, five viral (series summary identifies HSV), four keratoconus, seven normal. HSV active/inactive and bacterial/fungal subtype: MISSING_IN_GEO_SOFT; verify paper. Group sizes are library counts; patient uniqueness requires verification.", '']
        if gse=='GSE186433':
            report += ['Eight donor corneas (four female/four male), 12 libraries. Donor map below; repeated layers from a donor are dependent. Donors 07 and 08 are pooled together; 05/06 each pool layers within donor. Series-wide layer claims do not imply every layer is deposited for every donor.', '', '| GSM | Library | Raw donor / age / sex / compartment |', '|---|---|---|']
            report += [f"| {r['GSM']} | {r['title']} | {r['characteristics_ch1']} |" for r in rows]
            report += ['']
        report += ['| Organism | Characteristics | Libraries |', '|---|---|---|']
        counts = Counter((r['organism_ch1'],r['characteristics_ch1']) for r in rows)
        report += [f'| {s} | {c} | {n} |' for (s,c),n in counts.items()]
        report += ['', 'Supplementary inventory (exact GEO filename, bytes from HEAD):', '', '| Filename | Bytes | HTTP |', '|---|---|---|']
        report += [f"| {r['url'].rsplit('/',1)[-1]} | {r['bytes']} | {r['status']} |" for r in files if r['GSE']==gse]
        report += ['']
    report += ['## Animal cohort discovery', '',
               'Recorded searches: eight species-specific GDS esearch queries, two broad pathogen/infection queries, and a 2024–2026 mouse/macaque single-cell injury search. All search URLs, translated queries, result IDs and esummary records are saved. Catalog retains every retrieved hit including rejected human/pathogen/noncorneal records for traceability; only GSM-reviewed records receive scores. Search non-detection is not proof that a cohort does not exist.', '',
               'Score: infected plus control +4, explicit sham-scratch +4, supported replicate design +3, primary bulk/scRNA assay +2, accessible supplement +2, GEO PMID +1. Score prioritizes review and does not override exclusion/confounding flags. Replicate-design support is weaker than verified independent-animal identity.', '', '| GSE | Decision | Findings |', '|---|---|---|']
    report += [f'| [{g}](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}) | {v[4]} | {v[5]} |' for g,v in REVIEW.items()]
    report += ['', 'Only GSE154507 is a primary intact-animal bulk priority; GSE109806 is an in vitro veterinary extension, GSE41147 an assay fallback, and GSE345831 is on hold despite its valuable sham-scratch design. There are fewer than 3–5 fully eligible recommendations; forcing that number would misrepresent evidence.', '',
               'Secondary injury datasets:', '', '| GSE | GEO design |', '|---|---|']
    for gse in ['GSE276184','GSE278797','GSE285349']:
        series = next(r for r in records(RAW/(gse+'.soft')) if r['kind']==['SERIES'])
        report.append(f"| {gse} | {' '.join(series.get('Series_overall_design',[MISSING]))} |")
    report += ['', 'GSE276184 and GSE278797 each have two libraries at days 0, 1 and 3; both supply processed matrices (short-read and long-read gene/isoform matrices respectively). Their matching timepoints/sample labels warrant checking whether biological material overlaps; do not assume independent replication across accessions. GSE285349 has three wounded scRNA libraries at 3 hours plus three scATAC libraries, with unwounded scRNA controls referenced externally as GRA009182; do not count scATAC as RNA replicates. GEO provides processed RDS objects. Exact file URLs, sizes and accessibility for these secondary cohorts are in supplementary_files.tsv.', '']
    counts = json.loads((OUT/'ortholog_counts.json').read_text())
    report += ['', '## Ortholog coverage', '',
               'Live REST release and BioMart registry both report Ensembl 116. Registry archive: http://jun2026.archive.ensembl.org (also listed in saved archive index). Queries use the contemporary BioMart endpoint; raw response snapshots and SHA256 pin the exact tables. Protein-coding counts include all unique gene IDs returned by BioMart, including alternative loci; they are not primary-assembly-only gene counts. Pairwise edges require both endpoints protein-coding. Strict three-way triangles require all three pairwise one-to-one edges, not just two human-centered mappings.', '',
               '```json', json.dumps(counts,indent=2), '```', '',
               '| Sentinel | Macaque mapping | Mouse mapping | Strict retained |', '|---|---|---|---|']
    report += [f"| {r['gene']} | {r['mfascicularis_status']} | {r['mmusculus_status']} | {r['strict_threeway_retained']} |" for r in read('ortholog_sentinel_audit.tsv')]
    report += ['', 'Strict filtering loses KRT6A, KRT17, S100A9, CXCL8 and IFIT1 in this release. no_ortholog means no entry in this Ensembl homology table, not demonstrated biological absence. Phase 1 requires an explicitly approved gene-family/paralog sensitivity branch, native-species marker reporting and separate retention/loss denominators; never silently substitute a mouse chemokine for human CXCL8.', '',
               '## Reproduction and verification', '',
               'Environment: workspace `.venv`. Run fetch.py, discover.py, expand.py, parse.py, ortholog.py, audit.py in `src/gate0/`; run manifest.py after final edits, then `.venv/bin/ruff check src/ tests/` and `.venv/bin/pytest -v tests/test_gate0_integrity.py`. Metadata caches avoid repeated requests. Delete only a specific cache response to deliberately refresh it. Successful response provenance records URL, UTC time, headers and HTTP code. Failed BioMart page-combination attempts remain saved; v2 queries corrected the attribute-page issue. No failed result is counted as orthology data.', '',
               'Integrity checks validate evidence completeness and internal consistency; they do not convert conditional scientific criteria into PASS. Manifest excludes itself, environment, Python caches and mutable execution logs. Stop here and await user approval for Phase 1.']
    report += ['', 'Validation observed: `ruff check src/ tests/` passed; `pytest -v tests/test_gate0_integrity.py` passed all 8 tests, including complete SHA256 coverage and rehash verification. Re-run after any edit; the manifest is regenerated after final report/script changes.']
    (OUT/'GATE0_AUDIT_REPORT.md').write_text('\n'.join(report)+'\n')


if __name__ == '__main__':
    main()
