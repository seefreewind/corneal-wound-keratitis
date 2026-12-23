# Corneal wound responses and microbial keratitis

Analysis software for comparing epithelial transcription after sterile injury with host gene expression in human keratitis and animal models. The reference distinguishes injury responses shared in vivo from those also observed in human explants. The comparisons describe overlap and direction. They cannot isolate the causal contribution of scratching across species or establish diagnostic specificity.

## Scope of this version

This is a source-only archive. Raw and processed data, third-party reference signatures, manuscript files, original run logs and internal integrity snapshots are excluded. The original stages use separate Python processes and a study-specific directory layout. They include checks against historical files. A fresh clone supports the synthetic tests below. Full reconstruction requires additional inputs and cannot be performed from this repository alone.

## Quick start

The study environment used Python 3.14, R 4.4.3 and Bioconductor limma 3.62.1 on macOS. Run from the repository root. For the four data-independent tests only NumPy, SciPy, pandas and pytest are needed.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy scipy pandas pytest
python -m pytest -q tests
```

For analysis, install the Python packages in requirements.txt and make Rscript with limma available. Use a separate working copy for each run. Stage scripts can download large public resources and write outputs.

## Source studies and code map

Public expression studies are available from [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/). Respect all source licences and access conditions.

| Path | Purpose | Main inputs |
|---|---|---|
| src/gate0 and src/gate0_5 | Cohort eligibility, provenance, ortholog mapping | GEO metadata, publications, Ensembl annotations |
| src/gate1 | Epithelial processing and library pseudobulk | GSE146276, GSE276184, GSE247392 |
| src/gate1b/stratify.py | Amended injury classification and threshold comparisons | Library-level expression and strict orthologs |
| src/gate2 | Human profiles, immune scores and animal comparisons | GSE58291, GSE241715, GSE186433, GSE154507, GSE41147, GSE109806 and separately obtained LM22 |
| src/gate3 | Overlap, conditional models, animal comparisons and marker audit | Expression matrices, reference and composition scores |
| src/gate4b and src/gate5/tables.py | Intermediate tables and marker summaries | Cohort roster, mapping and model tables |
| src/gate5/analysis.R | Stratified bootstrap, moderated intervals and gene omission checks | Processed matrices, sample labels, model designs, reference tiers, marker audit and fitted models |
| src/gate6/plots.py | Five composite figures | Derived estimates and stability analyses |

GSE278797 is a dependent companion and GSE345831 was excluded. The unamended classifications in gate1 are historical. Use gate1b for the final reference. Table reference numbers in the historical formatting scripts refer to the earlier article draft.

## Reanalysis from processed inputs

INPUTS.sha256 lists the relative paths and checksums of the study's processed input bundle before the resampling step. These checksums identify files and do not grant access to data. For a matching bundle, place results/ under the repository root. On macOS use the following commands in a clean copy.

```sh
shasum -a 256 -c INPUTS.sha256
mkdir -p results/gate5 figures/gate6
Rscript src/gate5/analysis.R
python src/gate6/plots.py
```

The R script verifies the reconstructed wound score, coefficients and adjusted probabilities against the input fits before resampling. It uses four forked processes on Unix. The bootstrap holds the expression preprocessing and reference fixed. Its percentile ranges describe sample stability. Model intervals are pointwise. The omission analysis removes the tested gene from the wound weights and retains the rank universe.

## Citation and licensing

Cite [version 1.0.0 on Zenodo](https://doi.org/10.5281/zenodo.25563375) for this analysis. The [all-versions DOI](https://doi.org/10.5281/zenodo.25563374) follows subsequent releases. Creator metadata is supplied in CITATION.cff and .zenodo.json. The MIT licence covers the authors' software only.
