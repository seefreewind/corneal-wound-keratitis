"""Healthy corneal reference NNLS and held-out rank-panel scores, without disease-label tuning."""
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import rankdata, spearmanr

from common import OUT, RAW, save_json, symbol_map, write

# Locked before inspecting bulk scores. B genes are excluded from both A fits.
PANELS = {
 'Epithelium':'KRT3 KRT12 KRT14 EPCAM KRT19 KRT5 KRT15 DSG1 DSP CLDN1',
 'Stroma':'KERA LUM DCN COL1A1 COL1A2 COL5A1 COL6A1 OGN PRELP FBLN1',
 'Endothelium':'SLC4A11 COL8A2 AQP1 ATP1A1 TJP1 CA3',
 'Neutrophil':'FCGR3B CSF3R CEACAM8 CXCR2 FPR1 FPR2 S100A12 ELANE MPO LTF',
 'Myeloid':'LST1 AIF1 TYROBP FCER1G CTSS CD68 CD14 CSF1R MSR1 C1QA',
 'Tcell_Lymphoid':'CD3D CD3E CD3G TRAC CD247 LCK CD2 CD7 IL7R CD8A',
 'B_Plasma':'MS4A1 CD79A CD79B CD19 CD37 MZB1 JCHAIN IGKC',
 'Dendritic':'CD1C CLEC10A FCER1A CLEC9A XCR1 LILRA4',
 'IFN_I':'ISG15 IFIT1 IFIT2 IFIT3 MX1 OAS1 OAS2 OAS3 IFI6 IFI44L',
 'IFN_II':'STAT1 IRF1 CXCL9 CXCL10 CXCL11 GBP1 GBP2 GBP5 IDO1 HLA-DRA',
 'Leukocyte':'PTPRC CORO1A LAPTM5 PTPN7 ARHGAP9 DOCK2 ITGAL',
}
PANELS = {k:v.split() for k,v in PANELS.items()}
HOLDOUT = set(g for genes in PANELS.values() for g in genes)


def build_reference():
    meta = pd.read_csv(RAW/'GSE186433_metadata_percell.csv.gz',index_col=0,dtype=str)
    source = RAW/'GSE186433_filtered_counts.csv.gz'
    markers = set(HOLDOUT)|{'VWF','PECAM1','MLANA','PMEL','COL8A1','HLA-DPA1'}
    total = np.zeros(len(meta))
    mt = np.zeros(len(meta))
    selected = {}
    native_genes = 0
    for chunk in pd.read_csv(source,index_col=0,chunksize=128):
        assert chunk.columns.equals(meta.index)
        arr = chunk.to_numpy(dtype=float)
        assert (arr>=0).all()
        total += arr.sum(axis=0)
        mt += arr[chunk.index.str.startswith('MT-')].sum(axis=0)
        native_genes += len(chunk)
        for g in set(chunk.index)&markers:
            selected[g] = chunk.loc[g].to_numpy(float)
    marker = pd.DataFrame(selected,index=meta.index).fillna(0)
    clean = (total>=1000)&(mt/total<.2)
    immune_markers = ['LST1','TYROBP','FCER1G','LYZ','CD74','CD3D','MS4A1','CTSS']
    # Includes extra immune-identification genes not present in scoring panels.
    # PTPRC + two independent immune markers avoids naming all Rest cells immune.
    immune_detected = marker.reindex(columns=immune_markers,fill_value=0).gt(0).sum(axis=1)
    compartment = pd.Series('Excluded',index=meta.index)
    for layer,label in [('Epi','Epithelium'),('Stroma','Stroma'),('Endo','Endothelium')]:
        eligible = clean & meta.Layers.eq(layer) & marker.PTPRC.eq(0)
        compartment.loc[eligible] = label
    immune = clean & meta.Layers.eq('Rest') & marker.PTPRC.gt(0) & immune_detected.ge(2)
    compartment.loc[immune] = 'Leukocyte'
    meta['compartment'] = compartment
    meta['total_counts'] = total
    meta['mitochondrial_fraction'] = mt/total
    meta['reference_used'] = compartment.ne('Excluded')
    write(meta.reset_index(names='cell'),'gse186433_cell_reference_audit.tsv.gz')
    units = []
    for (donor,label),group in meta[meta.reference_used].groupby(['Samplenr','compartment']):
        units.append({'donor_unit':donor,'compartment':label,'n_cells':len(group),
                      'libraries':';'.join(sorted(set(group.Filename))),
                      'pooled_donors':donor=='07+08'})
    units = pd.DataFrame(units)
    write(units,'gse186433_reference_donor_units.tsv')
    immune_units = units[units.compartment=='Leukocyte']
    immune_ok = int(immune_units.n_cells.sum())>=20 and len(immune_units)>=2
    if not immune_ok:
        meta.loc[meta.compartment=='Leukocyte','reference_used'] = False
    eligible_units = units[units.compartment.ne('Leukocyte')|immune_ok]
    groups = [(row.donor_unit,row.compartment) for row in eligible_units.itertuples()]
    indices = [np.flatnonzero((meta.Samplenr==d)&(meta.compartment==c)) for d,c in groups]
    rows = []
    for chunk in pd.read_csv(source,index_col=0,chunksize=128):
        values = chunk.to_numpy(float)/total*1e6
        ag = np.column_stack([values[:,ix].mean(axis=1) for ix in indices])
        rows.append(pd.DataFrame(ag,index=chunk.index,columns=pd.MultiIndex.from_tuples(groups)))
    bydonor = pd.concat(rows)
    # Equal donor-unit weights, not equal cell-count weights; 07+08 remains one pooled unit.
    profiles = bydonor.T.groupby(level=1).mean().T
    direct,aliases = symbol_map()
    ids = profiles.index.to_series().map(direct).fillna(profiles.index.to_series().map(aliases))
    valid = ids.notna()
    profiles = profiles.loc[valid].copy()
    profiles.insert(0,'gene_id',ids[valid].to_numpy())
    profiles.insert(1,'symbol',profiles.index)
    # Different legacy symbols that resolve to same stable ID are summed, preserving transcript abundance.
    profiles = profiles.groupby('gene_id',as_index=False).agg({c:('first' if c=='symbol' else 'sum') for c in profiles if c!='gene_id'})
    write(profiles,'gse186433_donor_balanced_reference.tsv.gz')
    save_json('gse186433_reference_summary.json',{'native_features':native_genes,'metadata_cells':len(meta),
        'donor_units':int(meta.Samplenr.nunique()),'biological_donors':8,'libraries':int(meta.Filename.nunique()),
        'compartment_cells':meta.loc[meta.reference_used].compartment.value_counts().to_dict(),
        'resident_immune_reference_sufficient':bool(immune_ok),
        'resident_immune_donor_units':len(immune_units),
        'selection':'source Layers Epi/Stroma/Endo, total>=1000, mito<20%, PTPRC=0 for structural; Rest + PTPRC>0 + >=2 immune markers for resident immune',
        'normalization':'CPM per cell across all native genes, mean within donor unit/compartment, equal donor-unit mean',
        'mapping_unique_human_genes':len(profiles),'limitation':'07+08 pooled limbus cannot be split; healthy resident leukocytes may underrepresent infiltrating neutrophils'})
    return profiles


def fit_reference(reference,mixture):
    """Nonnegative weighted LS on linear expression; normalized relative signature weights."""
    reference = reference.loc[reference.index.intersection(mixture.index)]
    reference = reference.loc[reference.sum(axis=1)>0]
    assert len(reference)>20
    x = reference.to_numpy(float)
    x /= x.sum(axis=0,keepdims=True)
    weights = 1/np.sqrt(np.maximum(x.mean(axis=1),1e-6))
    outputs,residuals = [],[]
    for c in mixture:
        y = np.maximum(np.exp2(mixture.loc[reference.index,c].to_numpy(float))-1,0)
        y /= max(y.sum(),1e-12)
        coef,residual = nnls(x*weights[:,None],y*weights,maxiter=10000)
        outputs.append(coef/max(coef.sum(),1e-12))
        residuals.append(residual)
    return pd.DataFrame(outputs,index=mixture.columns,columns=reference.columns),residuals,len(reference)


def run():
    # Reference construction is independent of disease data and group labels.
    profiles = build_reference()
    ref = profiles.set_index('gene_id').drop(columns='symbol')
    symbol_by_id = profiles.set_index('gene_id').symbol
    # Top 60 specificity genes per compartment; independent B panel genes held out.
    rank = np.log2((ref+1)/(ref.sum(axis=1).to_numpy()[:,None]-ref+1))
    selections = []
    for c in ref:
        candidates = rank.loc[~symbol_by_id.isin(HOLDOUT),c].sort_values(ascending=False)
        selected = candidates.head(60).index
        selections.extend({'gene_id':g,'compartment':c,'specificity_log2_ratio':rank.loc[g,c]} for g in selected)
    selected = pd.DataFrame(selections)
    write(selected,'method_a_corneal_signature_genes.tsv')
    corneal = ref.loc[selected.gene_id.unique()]
    lm = pd.read_csv(RAW/'LM22.txt',sep='\t',index_col=0)
    lm = lm.loc[~lm.index.isin(HOLDOUT)]
    immune = pd.DataFrame(index=lm.index)
    immune['Neutrophil'] = lm.Neutrophils
    immune['Myeloid'] = lm[[c for c in lm if c.startswith(('Monocytes','Macrophages'))]].mean(axis=1)
    immune['Tcell_Lymphoid'] = lm[[c for c in lm if c.startswith(('T cells','NK cells'))]].mean(axis=1)
    immune['B_Plasma'] = lm[[c for c in lm if c.startswith(('B cells','Plasma cells'))]].mean(axis=1)
    immune['Dendritic'] = lm[[c for c in lm if c.startswith('Dendritic cells')]].mean(axis=1)
    immune['Other_immune'] = lm[[c for c in lm if c.startswith(('Mast cells','Eosinophils'))]].mean(axis=1)
    direct,aliases = symbol_map()
    immune['gene_id'] = immune.index.to_series().map(direct).fillna(immune.index.to_series().map(aliases))
    immune = immune.dropna(subset='gene_id').groupby('gene_id').mean(numeric_only=True)
    write(immune.reset_index(),'method_a_leukocyte_reference.tsv')
    write(pd.DataFrame([{'lineage':k,'symbol':g,'method':'B_HELD_OUT_FROM_A'} for k,gs in PANELS.items() for g in gs]),'method_b_canonical_panels.tsv')
    allrows,coverage,concordance = [],[],[]
    for tag in ['gse58291','gse241715']:
        matrix = pd.read_csv(OUT/(tag+'_expression.tsv.gz'),sep='\t').set_index('gene_id')
        meta = pd.read_csv(OUT/(tag+'_samples.tsv'),sep='\t').set_index('sample')
        a,res,n = fit_reference(corneal,matrix)
        aimm,resimm,nimm = fit_reference(immune,matrix)
        scores = pd.DataFrame(index=matrix.columns)
        ranks = pd.DataFrame(rankdata(matrix.to_numpy(),axis=0)/len(matrix),index=matrix.index,columns=matrix.columns)
        for panel,genes in PANELS.items():
            ids = [direct.get(g,aliases.get(g,'')) for g in genes]
            avail = [g for g,i in zip(genes,ids) if i in matrix.index]
            ix = [i for i in ids if i in matrix.index]
            coverage.append({'cohort':tag,'panel':panel,'n_requested':len(genes),'n_available':len(ix),'available_symbols':';'.join(avail)})
            scores['B_'+panel] = ranks.loc[ix].mean(axis=0) if ix else np.nan
        scores['B_Neutrophil_Myeloid'] = scores[['B_Neutrophil','B_Myeloid']].mean(axis=1)
        for c in a:
            scores['A_'+c] = a[c]
        # Scale immune subtype fractions by the total corneal immune transcript contribution.
        for c in aimm:
            scores['A_within_immune_'+c] = aimm[c]
            scores['A_'+c] = aimm[c]*a['Leukocyte'] if 'Leukocyte' in a else np.nan
        scores['A_Neutrophil_Myeloid'] = scores.A_Neutrophil+scores.A_Myeloid
        scores['A_structural_residual'] = res
        scores['A_immune_residual'] = resimm
        scores['A_common_corneal_genes'] = n
        scores['A_common_LM22_genes'] = nimm
        scores['cohort'] = tag
        scores['group'] = meta.reindex(scores.index).group
        scores['excluded_from_primary_DE'] = meta.reindex(scores.index)['exclude'] if 'exclude' in meta else False
        scores['estimate_type'] = 'RELATIVE_TRANSCRIPT_SIGNATURE_WEIGHT_NOT_CALIBRATED_CELL_FRACTION'
        allrows.append(scores.reset_index(names='sample'))
        for analysis in (['full30','trimmed27'] if tag=='gse58291' else ['all21']):
            subset = scores if analysis!='trimmed27' else scores[~scores.excluded_from_primary_DE]
            for label in ['Epithelium','Stroma','Endothelium','Leukocyte','Neutrophil','Myeloid','Neutrophil_Myeloid','Tcell_Lymphoid','B_Plasma','Dendritic']:
                rho = spearmanr(subset['A_'+label],subset['B_'+label]).statistic
                concordance.append({'cohort':tag,'analysis_set':analysis,'lineage':label,'n_samples':len(subset),
                    'spearman_rho':rho if np.isfinite(rho) else np.nan,'rho_ge_0_70':bool(np.isfinite(rho) and rho>=.70),
                    'interpretation':'agreement of distinct signatures; no ground truth cell counts'})
    result = pd.concat(allrows,ignore_index=True)
    write(result,'human_bulk_deconvolution_scores.tsv')
    write(pd.DataFrame(coverage),'deconvolution_marker_coverage.tsv')
    write(pd.DataFrame(concordance),'deconvolution_cross_method_concordance.tsv')
    shifts = []
    for tag,cohort in result.groupby('cohort'):
        for analysis in (['full30','trimmed27'] if tag=='gse58291' else ['all21']):
            f = cohort if analysis!='trimmed27' else cohort[~cohort.excluded_from_primary_DE]
            for g,rows in f.groupby('group'):
                control = f[f.group=='Control']
                for col in [c for c in f if c.startswith(('A_','B_')) and 'residual' not in c and 'common_' not in c and 'within_immune_' not in c]:
                    mean,base = rows[col].mean(),control[col].mean()
                    shifts.append({'cohort':tag,'analysis_set':analysis,'group':g,'measure':col,'n_samples':len(rows),
                                   'mean':mean,'median':rows[col].median(),'control_mean':base,'difference_vs_control':mean-base})
    write(pd.DataFrame(shifts),'human_deconvolution_group_shifts.tsv')
    save_json('deconvolution_methods.json',{
        'A':'Two-stage weighted NNLS: healthy donor-balanced corneal four-compartment reference, then published LM22 six leukocyte superlineages; immune subtype weights multiplied by corneal leukocyte weight',
        'A_weights':'inverse sqrt mean column-normalized reference signature abundance; nonnegative coefficients normalized to sum one',
        'A_units':'relative transcript signature weights; cell fraction calibration unavailable; healthy resident immune mismatch and cross-platform scaling can bias weights',
        'B':'Mean within-sample percentile rank over predeclared canonical panels; rank_zscores.py also computes finite-population rank z-scores (no between-group fitting)',
        'independence':'All B marker symbols excluded from A corneal signature selection and A LM22 reference',
        'label_tuning':False,'rho_pass_threshold':.70,
        'not_run':['Phase3 wound-tier overlap','enrichment','injury residual regression','biomarker re-audit'],
        'sources':['https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186433','https://doi.org/10.1038/nmeth.3337']})


if __name__=='__main__':
    run()
