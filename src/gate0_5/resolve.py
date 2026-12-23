"""Evidence-backed conservative roster; no expression analysis."""
import json
import re
import xml.etree.ElementTree as ET

from common import OUT, RAW, ROOT, read, write

UNKNOWN = 'UNREPORTED_IN_PUBLICATION'


def soft_records(gse):
    text = (ROOT/f'data/raw/metadata/{gse}.soft').read_text()
    return [s for s in text.split('^SAMPLE = ')[1:]]


def xmltext(pmcid):
    root = ET.parse(RAW/(pmcid+'_ncbi.xml'))
    return ' '.join(' '.join(root.getroot().itertext()).split())


def main():
    links = {r['gse']:r for r in read('publication_links.tsv')}
    # Facts are section/table-linked. Absence never becomes an inferred donor count.
    facts = {
        'GSE146276': [UNKNOWN,UNKNOWN,'Contralateral donor eyes per official GSM treatment protocol; library-to-donor pairing '+UNKNOWN,
                      'Human ex vivo; macaque/mouse in vivo. Laser removes epithelium/anterior stroma; limbal epithelium and underlying stroma excised. Organ-culture duration '+UNKNOWN,
                      'Contralateral eyes without laser injury or limbal excision','Original publication not securely identified; accession-search hits are reviews/reuse',
                      'Normal central corneas from contralateral eyes from the same donors', 'Official GSM treatment_protocol_ch1'],
        'GSE154507': [UNKNOWN,'Paper describes within-mouse bilateral cornea pooling for specific disease/treatment experiments, but RNA-seq library-level pooling '+UNKNOWN,
                      'RNA-seq individual/library pairing '+UNKNOWN,'Needle scarification and Pseudomonas infection in publication; dosage varies by diabetes/timepoint. Do not assign assay-specific animal n to RNA-seq',
                      'GEO NL/DM 0h: no treatment. Publication calls controls uninfected; explicit RNA-seq sham scratch '+UNKNOWN,
                      '27 libraries; 3 per disease/time/dose stratum. n=3 independent RNA-seq mice not verified',
                      'corneas from the same mouse were pooled','PMC10249682: Bacterial Inoculation; Introduction GSE154507 mention'],
        'GSE41147': ['3 biological pools per condition','Two corneas per tube/sample; six corneas per condition. Individual mouse identities and eyes-per-mouse '+UNKNOWN,
                     UNKNOWN,'Corneal epithelial cells scraped after PA01 infection with or without flagellin pretreatment',
                     'Naive CECs with no injury and no infection; not a sterile scratch sham',
                     'Microarray epithelial compartment; 3 control, 3 infected, 3 flagellin+infected',
                     'two pooled into one tube as one sample','PMC3722258: RNA Isolation and Real-Time PCR; Results first section'],
        'GSE58291': ['27 analyzed participants: 7 bacterial, 8 fungal, 12 controls','No cross-patient pooling described',UNKNOWN,
                    'Culture-positive severe keratitis undergoing corneal transplantation','Cadaver corneas unsuitable for transplantation due to low endothelial count; exact death-to-preservation window '+UNKNOWN,
                    '30 deposited; 3 outliers removed: 1 bacterial, 1 fungal, 1 control. Exact GSM exclusions not specified by primary article prose; do not import secondary-paper IDs without verification',
                    'Hierarchical clustering revealed three outlier specimens that were excluded from further analyses',
                    'PMC5435826: Results participant characteristics; Participant enrolment; Microarray experiment'],
        'GSE241715': ['14 patients with transplantation specimens plus 7 control patients; 21 study samples, no pooled specimens described',
                     'Patient-level samples; no pooling reported',UNKNOWN,'Histologically confirmed keratitis, FFPE bulk 3-prime MACE',
                     '7 enucleated eyes for choroidal melanoma without anterior-segment involvement; histologically healthy corneas',
                     'HSV active 2, inactive 3 (Figure 1). Table 1 explicitly fungal S2 and bacterial S1/S3/S4; S5 acute keratitis untyped in histology. Specific bacterial/fungal species '+UNKNOWN,
                     '2 of the 5 viral cases demonstrated active inflammation','PMC10808294: Human corneal tissue procurement; Table 1; Figure 1 caption'],
        'GSE276184': ['6 female cynomolgus monkeys; 2 per D0/D1/D3','10x cDNA split into PacBio and Illumina preparations; no independent-validation credit for long-read accession without identity resolution',
                     'Three separate groups; no longitudinal sampling implied','Superficial mechanical epithelial debridement with AlgerBrush II; central epithelium removed 2 mm from limbus. Limbal dissection is tissue collection, not a reported combined limbal-excision injury',
                     'D0 no operation','Shared cohort with GSE278797 strongly suspected from cDNA split and matching design; exact donor/barcode identity '+UNKNOWN,
                     'half of the purified cDNA was used for PacBio library preparation','PMC11437678: Animal Model; 10x capture/library preparation'],
        'GSE278797': ['6 female cynomolgus monkeys; 2 biological replicates per D0/D1/D3','Same-cohort identity with GSE276184 '+UNKNOWN+'; conservatively treat as dependent',
                     '3 groups, no donor-level cross-accession map','AlgerBrush II superficial keratectomy, approximately 6-mm wound, 2 mm from limbus; no combined limbal excision stated',
                     'D0 uninjured','Same ethics number, ages, sex, sample labels/timepoints and investigator overlap support caution, not proof of identity',
                     'with 2 biological replicates per time point','PMC13589402: Animal Experiments; Corneal Epithelial Wound Model; Long-Read Sequencing'],
        'GSE345831': ['3 mock + 3 infected libraries; animal-to-library mapping '+UNKNOWN,UNKNOWN,UNKNOWN,
                     'GEO: scratched mouse cornea with SFTSV; publication confirming mouse genome alignment not found',
                     'Explicit identical scarification with uninfected cell culture supernatant',
                     'PERMANENTLY_EXCLUDE_REFERENCE_CONFLICT: mouse ENSMUSG features and integer MTX do not resolve GRCh38 methods conflict without paper confirmation',
                     'Assembly: GRCh38','Official GSM data_processing; feature/matrix peeks'],
        'GSE109806': ['GEO explicitly reports 3 independent biological replicates in each of 4 culture conditions; animal donor identities '+UNKNOWN,
                     UNKNOWN,UNKNOWN,'Primary feline corneal epithelial cell culture FHV-1 versus mock crossed with DMSO/raltegravir',
                     'Mock infected cultured cells; no intact animal sham-scratch contrast','Felis_catus_6.2, Cuffdiff XLOC identifiers with gene symbols/ENSFCAG in annotation; all 12 GSMs mapped through Sample_description',
                     'For each sample, 3 independent biological replicates were performed','Official GEO overall_design, GSM description/data_processing; PubMed/Europe PMC abstract only'],
    }
    rows = []
    fields = ['independent_units_per_group','pooling_details','pairing_structure','injury_or_infection_protocol','control_definition','known_exclusions_or_subtypes','verbatim_evidence_snippet','evidence_section']
    for gse, values in facts.items():
        link = links[gse]
        row = {k:link[k] for k in ['gse','pmid','pmcid','fulltext_accessible']}
        row.update(dict(zip(fields,values)))
        row['evidence_file'] = f'data/raw/gate0_5/{link["pmcid"]}_ncbi.xml' if link['fulltext_accessible']=='True' else f'data/raw/metadata/{gse}.soft'
        row['source_url'] = f'https://pmc.ncbi.nlm.nih.gov/articles/{link["pmcid"]}/' if link['fulltext_accessible']=='True' else f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}'
        source = xmltext(link['pmcid']) if link['fulltext_accessible']=='True' else ' '.join((ROOT/f'data/raw/metadata/{gse}.soft').read_text().split())
        assert values[6] in source, (gse,values[6])
        rows.append(row)
    write('publication_provenance_audit.tsv',rows)
    maps = []
    for gse in ['GSE109806','GSE276184','GSE278797']:
        for sample in soft_records(gse):
            maps.append({'gse':gse,'gsm':sample.splitlines()[0], 'title':re.search(r'^!Sample_title = (.*)',sample,re.M)[1],
                         'biosample':'|'.join(re.findall(r'^!Sample_relation = BioSample: (.*)',sample,re.M)),
                         'file_library_mapping':'|'.join(re.findall(r'^!Sample_description = (.*)',sample,re.M)) or UNKNOWN})
    write('library_provenance_mapping.tsv',maps)
    table = ET.parse(RAW/'PMC10808294_ncbi.xml').find('.//table')
    table_rows = [{'cells':' | '.join(' '.join(' '.join(cell.itertext()).split()) for cell in tr)} for tr in table.findall('.//tr')]
    write('GSE241715_publication_table1.tsv',table_rows)
    peeks = []
    for path in sorted(RAW.glob('*.peek.json')):
        if path.name.startswith('._'):
            continue
        row = json.loads(path.read_text())
        gse = row['gse']
        if gse=='GSE146276':
            interpretation = 'Genes x cell barcodes, CSV; symbols, not Ensembl IDs. Macaque includes ZNF692 and ZNF672_p; do not assert human-transferred annotation solely from symbol capitalization. Require macFas5 symbol-to-stable-ID mapping and ambiguity audit.'
        elif gse=='GSE247392':
            interpretation = 'Count table is cells x genes (transpose before standard import), quoted mouse symbols; visible values are nonnegative integers. Metadata is fields x cells, includes clusters/doublet fields; no explicit curated cell-type label among its 15 rows.'
        elif gse=='GSE241715':
            interpretation = 'Genes x 21 patient columns plus group means and log2FC/padj results. Fractional values prove not raw integer counts; publication describes DESeq2-normalized reads. Exclude derived columns. Use log2(normalized+offset) limma-trend with explicit scale checks; no DESeq2 on this table.'
        elif gse=='GSE58291':
            interpretation = 'Probe rows, PROBE_ID/SYMBOL, per-array AVG_Signal and Detection Pval with bead/QC fields. Non-normalized intensity, not RNA counts; use appropriate Illumina preprocessing and limma. Do not include excluded arrays by default.'
        elif gse=='GSE109806':
            interpretation = 'Cuffdiff long-form tracking_id=XLOC, condition, replicate, raw_frags and FPKM; gene_exp.diff maps XLOC to symbols/ENSFCAG; GTF links transcripts. Exact 12-library C1/C2/C3/C4-replicate mapping in library_provenance_mapping.tsv. FPKM expression comparator; raw_frags is not automatically a modern gene-count matrix. Reconcile old Felis_catus_6.2 identifiers before Ensembl116 mapping.'
        else:
            interpretation = 'Mouse versioned ENSMUSG features; MatrixMarket coordinate integer general, shape 61449 x 1470088 with 46800045 entries. Column count is barcode dimension, not verified cell count. GRCh38 conflict remains unresolved; permanently excluded under task criterion.'
        row['format_interpretation'] = interpretation
        peeks.append(row)
    write('matrix_header_peek.tsv',peeks)
    search = read('second_pass_animal_keratitis_search.tsv')
    for row in search:
        if row['gse']=='GSE22882':
            row['eligibility'] = 'EXCLUDE: baseline ocular miRNA atlas; no infection contrast; not bulk/scRNA host transcriptome'
        else:
            row['eligibility'] = 'NO_NEW_ELIGIBLE_COHORT: previously catalogued; strict intact-cornea/control/n>=3/processed-RNAseq requirements not newly established'
    write('second_pass_animal_keratitis_search.tsv',search)
    roster = [
        ('GSE146276','Core Cross-Species Injury','2 libraries per species x condition; independent donor n '+UNKNOWN,'DESCRIPTIVE_ONLY','Effect sizes/concordance; no inferential p-values; human ex vivo and laser+limbal-excision confounding retained'),
        ('GSE247392','Core Cross-Species Injury','1 pooled library per condition, 4 mice per pool','DESCRIPTIVE_ONLY','Effect sizes only; no cell-level or pseudobulk replication claims'),
        ('GSE276184','Injury External Validation / Timecourse','2 monkeys per D0/D1/D3','DESCRIPTIVE_ONLY','Timecourse concordance only; no DEG p-values with n=2'),
        ('GSE278797','Injury External Validation / Timecourse','2 biological replicates per D0/D1/D3; overlap unresolved','DEPENDENT_COMPANION','Isoform/feature support only; never count as independent external replication'),
        ('GSE58291','Human Infection Discovery','7 bacterial, 8 fungal, 12 control after original QC','QC_ID_MAPPING_HOLD','Illumina preprocessing and limma; identify the three excluded GSMs before execution'),
        ('GSE241715','Human Infection Validation + Keratoconus Negative Control','5 HSV (2 active/3 inactive), 5 bacterial/fungal, 4 KC, 7 control','ELIGIBLE_NORMALIZED_ONLY','Log-normalized limma-trend after scale checks; activity strata n=2/3 descriptive; no DESeq2 on normalized table'),
        ('GSE154507','Intact Animal Infection Bridge','3 libraries per stratum; independent mice/pool n '+UNKNOWN,'HOLD','No inferential DE until unit provenance established; naive controls cannot separate scratch from infection'),
        ('GSE41147','Intact Animal Infection Bridge','3 biological pools/condition; 2 corneas/pool; epithelium microarray','FALLBACK_OUTSIDE_PRIMARY_ASSAY','limma for pool-level microarray contrast; naive baseline confounds scratch/infection; no whole-cornea claim'),
        ('GSE345831','Intact Animal Infection Bridge','3+3 libraries, mouse feature IDs','PERMANENTLY_EXCLUDE_REFERENCE_CONFLICT','No analysis; paper-confirmed mouse reference alignment unavailable'),
        ('GSE109806','Veterinary Epithelium-Intrinsic Virus Comparator','3 culture biological replicates per 4 conditions; distinct donor n '+UNKNOWN,'COMPARATOR_WITH_LOCKED_CONSTRAINTS','FPKM log-expression comparison; source/animal independence caveat; 12-library map available'),
        ('GSE186433','Deconvolution Reference','8 donors / 12 libraries; pooled limbus 07+08','REFERENCE_ONLY','Reference only after future approval; donor/layer dependence retained; no deconvolution in Gate0.5'),
    ]
    write('locked_cohort_roster.tsv',[dict(zip(['gse','role','verified_n_and_limits','status','locked_inference'],r)) for r in roster])
    cat = json.loads((RAW/'cat_ortholog_counts.json').read_text())
    report = ['# Gate 0.5 unlock audit', '',
              '**Overall: HOLD. Phase 1 is not cleared for the complete proposed inferential design. No Phase 1 work was started.**', '',
              '| Criterion | Verdict | Reason |','|---|---|---|',
              '| G0-2 | PASS_WITH_LOCKED_CONSTRAINTS | Unresolved donor/library provenance is explicitly locked to descriptive analyses; GSE247392 is n=1 pool/group. GSE146276 original publication and organ-culture duration remain unresolved. |',
              '| G0-3 | FAIL | No fully verified primary bulk/scRNA intact-animal infection bridge with independent n>=3 per group. GSE154507 library-level animal independence is unreported; GSE345831 fails required paper confirmation. |', '',
              '## Publication provenance', '',
              'Publications were retrieved as NCBI PMC XML, using Europe PMC core JSON to resolve identifiers. Europe PMC fullTextXML attempts returned server errors; NCBI efetch succeeded for six primary papers. GSE146276 searches returned reuse/review papers, not a securely matched original report. GSE109806 has a PubMed record but no retrievable PMC full text in the resolved record. Missing details are marked UNREPORTED_IN_PUBLICATION, including details inaccessible behind publication access limits. This label never implies proof that the experiment was not done.', '']
    for row in rows:
        report += [f"### {row['gse']}", '', f"Source: [{row['pmid']} / {row['pmcid']}]({row['source_url']}); {row['evidence_section']}.", '']
        report += [f"- **{field.replace('_',' ')}:** {row[field]}" for field in fields[:6]]
        report += ['', f"Verbatim evidence (XML whitespace normalized): “{row['verbatim_evidence_snippet']}”.", '']
    report += ['## Locked cohort roster', '', '| Dataset | Role | Replication | Status and method |','|---|---|---|---|']
    report += [f'| {g} | {role} | {n} | {status}: {method} |' for g,role,n,status,method in roster]
    report += ['', '## Matrix and annotation locks', '',
               'All expression peeks use streaming and close responses early. Standard peeks retain at most 30 lines (50 for GSE345831), with compressed bytes capped at 4 MiB and decompressed text capped at 12 MiB. The metadata-field reader visits at most 30 bounded lines; it reached EOF after 15 metadata rows and saves only field names/row sizes. No complete large matrix is retained. A 200 response instead of 206 is documented and the stream still stops at the cap. Gene identifier/capitalization alone cannot prove reference alignment or ortholog identity.', '']
    seen = set()
    for row in peeks:
        if row['gse'] not in seen:
            report += [f"- **{row['gse']}:** {row['format_interpretation']}"]
            seen.add(row['gse'])
    report += ['', 'GSE241715 confirms 21 expression columns, with separate derived means and prior DEG statistics. Fractional values such as CICP27 Control_S3=0.791892637685467 refute raw integer-count interpretation. Do not reuse supplied differential-expression statistics as new analysis. HSV activity is 2 active/3 inactive from Figure 1; Table 1 maps clinical/histological diagnoses but does not identify every active sample unambiguously. Do not infer bacterial species from histology or call all remaining samples bacterial merely because one fungus is marked.', '',
               'The macaque symbol suffix `_p` must be treated as an unresolved annotation feature, not stripped automatically. The public file does not prove human-transferred symbols. Establish macFas5-to-current mapping, retain unmapped/ambiguous identifiers, and separately track feature losses before applying Ensembl116 strict orthologs.', '',
               '## Animal second pass', '',
               f"Six recorded mouse/rabbit fungal, HSV and PAMP/bacterial searches returned {len(search)} unique GSE hits. The only new accession versus Gate 0 was GSE22882, a baseline miRNA atlas, excluded after official SOFT inspection. No newly eligible fungal/HSV/LPS intact-cornea RNA-seq bridge was identified. Therefore there were no 3–5 newly eligible cohorts for further GSM validation. Existing false positives include ganglia/brain/spleen, sorted neutrophils, microarrays, spatial assays and inadequate replication; absence from these query results is not proof of universal absence.", '',
               'GSE345831 final classification: **PERMANENTLY_EXCLUDE_REFERENCE_CONFLICT** under the task rule. The first mock sample has mouse ENSMUSG features and an integer sparse matrix, but the required paper confirmation of mouse reference alignment is unavailable. This is an evidential exclusion, not a claim that the data were definitely aligned to human. No wet-lab infection work is proposed.', '',
               '## Companion-animal ortholog extension', '',
               f"Ensembl {cat['release']} archive: {cat['archive_url']}. Cat protein-coding unique gene IDs: {cat['cat_protein_coding_genes']:,}; human–cat protein-coding one-to-one edges: {cat['human_cat_protein_coding_one2one']:,}. These counts use all BioMart loci as in Gate 0, including alternate loci where returned. All 23 sentinels were checked. KRT6A, KRT16 and KRT17 have no cat homology entry in this release and fail strict filtering; this does not establish biological absence. The remaining 20 sentinels retain a protein-coding one-to-one cat match.", '',
               'Cat processed files contain XLOC rather than stable gene IDs as primary row keys. Official GSM descriptions explicitly map C1/C2/C3/C4 and zero-based replicate labels to each of 12 libraries. `gene_exp.diff` includes symbols/ENSFCAG, while read_group_tracking includes raw_frags, scaled fragments and FPKM. The live release116 cat ortholog table uses ENSFCTG identifiers, a further mismatch with the old ENSFCAG annotation. Annotation reconciliation to release116 is a separate requirement; ortholog coverage alone does not establish matrix feature coverage.', '',
               '## Integrity and reproduction', '',
               'Reuse workspace `.venv`. Run publications.py, fulltext.py, cat.py, search.py, peek.py, extra_peeks.py, resolve.py, finalize.py from src/gate0_5. Source inputs from Gate 0 are read without rewriting. Gate 0’s coverage test recursively requires all src/tests files in its manifest, so finalize.py preserves every original hash entry and additively registers new Gate0.5 src/test files; the original manifest snapshot and extension record are retained. No original Gate 0 evidence, scripts or tests are changed.', '',
               'Run `.venv/bin/ruff check src/ tests/` and `.venv/bin/pytest -v tests/test_gate0_integrity.py tests/test_gate0_5_integrity.py`. Gate0.5 hashes cover all new raw evidence, scripts, parsed tables, report and tests; execution logs and filesystem resource-fork sidecars are excluded. Checks verify recorded evidence and constraints, not scientific eligibility.', '',
               'Stop: await explicit approval before any Phase 1 launch. Even with approval, unresolved bridge provenance requires resolution or an explicitly revised study design.']
    (OUT/'GATE0_5_UNLOCK_REPORT.md').write_text('\n'.join(report)+'\n')


if __name__=='__main__':
    main()
