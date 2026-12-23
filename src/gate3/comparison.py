"""Comparative animal set membership and marker-level confounding evidence."""
import numpy as np
import pandas as pd

from common import G1, G2, ROOT, bh, core_sets, read, save, wound, write
from overlap import overlap_stats

SENTINELS = 'KRT12 KRT6A KRT16 KRT17 S100A8 S100A9 MMP9 CXCL8 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4 ISG15 IFIT1 IRF7 STAT1 FOS JUN KLF4'.split()
AXES = {
 'Epithelial_Barrier_Migration':'KRT12 KRT3 KRT14 KRT5 KRT16 KRT17 ITGB4 COL17A1 CLDN4 DSP CDH1 EPCAM LAMC2 TNC ITGA6',
 'Acute_Inflammation_Chemokines':'S100A8 S100A9 MMP9 CXCL8 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4 CXCL1 CXCL2 CXCL5 CXCL6 IL33',
 'Type_I_II_Interferon':'ISG15 IFIT1 IFIT2 IFIT3 IRF7 STAT1 MX1 OAS1 OAS2 OAS3 IFI6 IFI44L IRF1 CXCL9 CXCL10 CXCL11 GBP1 GBP2 GBP5 IDO1',
 'ECM_Remodeling':'LUM KERA DCN COL1A1 COL1A2 COL3A1 FN1 MMP2 MMP9 TIMP1 TIMP2 COL5A1 COL6A1 OGN PRELP',
 'Epithelial_Proliferation_Cell_Cycle':'MKI67 TOP2A UBE2C PCNA BIRC5 CDK1 CCNB1 CCNB2 MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 GINS2',
 'Adaptive_Myeloid_Immune_Infiltration':'PTPRC LST1 AIF1 TYROBP FCER1G CTSS CD68 CD14 CSF1R C1QA CD3D CD3E CD3G TRAC CD247 LCK CD2 CD7 IL7R CD8A MS4A1 CD79A CD79B JCHAIN',
}


def animal_inputs():
    outputs = []
    m = read('gse154507_mouse_pa_descriptive.tsv.gz',G2)
    for c,f in m.groupby('contrast'):
        x = f.set_index('gene_id')
        response = x.log2FC.abs().ge(1)&x.directional_consistency.isin(['UP_ALL_PAIRS','DOWN_ALL_PAIRS'])
        outputs.append(('gse154507',c,x,set(x.index[response]),'ABS_FC1_AND_9_PAIR_AGREEMENT;NO_INFERENTIAL_ANIMAL_PVALUES'))
    for tag,name in [('gse41147','gse41147_mouse_epi_pa_de.tsv.gz'),('gse109806','gse109806_cat_fhv1_comparator.tsv.gz')]:
        f = read(name,G2).set_index('gene_id')
        response = (f.FDR<.05)&f.log2FC.abs().ge(1)
        outputs.append((tag,f.contrast.iloc[0],f,set(f.index[response]),'POOL_LEVEL_LIMMA' if tag=='gse41147' else 'CULTURE_FPKM_SEPARATE_NORMALIZATION_EXPLORATORY'))
    return outputs


def animals():
    w = wound()
    core = core_sets()['Core_0.5']
    replicated = set(read('injury_adjusted_replicated_signature.tsv').gene_id)
    strictrobust = set(read('injury_robust_replicated_signature.tsv').gene_id)
    rsign = read('residual_replication_audit.tsv.gz').set_index('gene_id').replication_sign.to_dict()
    sources = animal_inputs()
    human = read('gse58291_de_results.tsv.gz',G2)
    human = human[(human.analysis_set=='trimmed27')&(human.contrast=='Combined_Infection_vs_Control')].set_index('gene_id')
    sources.append(('human_gse58291','Combined_Infection_vs_Control',human,set(human.index[(human.FDR<.05)&human.log2FC.abs().ge(1)]),'HUMAN_ULCERATIVE_BULK_LIMMA'))
    matched = set(w.index)
    for _,_,f,_,_ in sources:
        matched &= set(f.index)
    rows = []
    for tag,c,f,d,evidence in sources:
        for scope,u in [('COHORT_SHARED_STRICT9373',set(f.index)&set(w.index)),('MATCHED_ALL_ANIMAL_AND_HUMAN_STRICT',matched)]:
            for label,s,signs in [('Core613',core,np.sign(w.macaque_log2FC).to_dict()),
                                  ('Replicated_Model2_Residual',replicated,rsign),('Strict_Injury_Robust',strictrobust,rsign)]:
                z = overlap_stats(u,d,s,signs,f.log2FC.to_dict(),918273)
                # No animal inferential tests: these are descriptive gene-set summaries only.
                z = {k:v for k,v in z.items() if k not in ['fisher_p','permutation_two_sided_p','permutation_enrichment_p','permutations','seed']}
                rows.append(dict(cohort=tag,contrast=c,universe_scope=scope,target=label,evidence=evidence,
                     global_responsive_genes=len(d),gene_set_OR_descriptive=z.pop('fisher_OR'),**z))
    result = pd.DataFrame(rows)
    write(result,'animal_comparative_disentanglement.tsv')
    subset = result[(result.universe_scope=='MATCHED_ALL_ANIMAL_AND_HUMAN_STRICT')&(result.target=='Core613')]
    cat = subset[subset.cohort=='gse109806'].iloc[0]
    comparison = []
    for r in subset[subset.cohort!='gse109806'].itertuples(index=False):
        comparison.append({'comparison':r.cohort+'_'+r.contrast,'matched_universe':r.universe_n,
             'feline_overlap_pct':cat.overlap_pct,'comparator_overlap_pct':r.overlap_pct,
             'feline_minus_comparator_percentage_points':cat.overlap_pct-r.overlap_pct,
             'feline_OR_descriptive':cat.gene_set_OR_descriptive,'comparator_OR_descriptive':r.gene_set_OR_descriptive,
             'feline_lower_overlap_observed':bool(cat.overlap_pct<r.overlap_pct),
             'interpretation':'descriptive across species/pathogen/platform/time/normalization; no causal scratch effect estimable'})
    write(pd.DataFrame(comparison),'scratch_free_hypothesis_audit.tsv')


def annotations():
    ann = pd.read_csv(ROOT/'data/raw/gate1/ensembl116_hsapiens_annotation.tsv',sep='\t',header=None,
                      names=['id','symbol','alias','chr','type'],keep_default_na=False)
    direct = ann[ann.symbol.ne('')].groupby('symbol').id.unique()
    return {s:v[0] for s,v in direct.items() if len(v)==1},ann.drop_duplicates('id').set_index('id').symbol.to_dict()


def biomarker():
    w = wound()
    ids,symbols = annotations()
    rep = read('residual_replication_audit.tsv.gz').set_index('gene_id')
    core = core_sets()['Core_0.5']
    # Rank overlaps in the fixed primary pair; no gene selection on adjusted p-values.
    overlap = rep[rep.index.isin(core)&rep.discovery_M0_DEG&rep.validation_M0_DEG].copy()
    overlap['rank_effect'] = np.minimum(overlap.discovery_Model0_log2FC.abs(),overlap.validation_Model0_log2FC.abs())
    topover = overlap.sort_values(['rank_effect'],ascending=False).head(20)
    strict = rep[rep.INJURY_ROBUST_INFECTION_ENRICHED].head(20)
    exploratory = rep[rep.replicated_Model2_residual].head(20)
    selected = {}
    for s in SENTINELS:
        selected.setdefault(ids.get(s,'UNRESOLVED_'+s),[]).append('SENTINEL_'+s)
    for table,label in [(topover,'TOP20_WOUND_INFECTION_OVERLAP'),(strict,'TOP20_STRICT_INJURY_ROBUST'),(exploratory,'TOP20_REPLICATED_ADJUSTED_CANDIDATE')]:
        for g in table.index:
            selected.setdefault(g,[]).append(label)
    native = read('sentinel_23_native_wound_response.tsv',G1)
    native = native[native.state=='pan_epithelial'].copy()
    native_effect = read('native_wound_effects.tsv.gz',G1)
    native_effect = native_effect[native_effect.state=='pan_epithelial']
    native['log2FC'] = pd.to_numeric(native.log2FC,errors='coerce')
    wide = read('residual_gene_metrics.tsv.gz')
    primary = wide[(wide.cohort=='gse58291')&(wide.contrast=='Combined_Infection_vs_Control')&(wide.analysis_set=='trimmed27')].set_index('gene_id')
    validation = wide[(wide.cohort=='gse241715')&(wide.contrast=='BacterialFungal_vs_Control')].set_index('gene_id')
    animal = animal_inputs()
    rows = []
    labels = [('GSE146276','hsapiens','D1_vs_D0','human'),('GSE146276','mfascicularis','D1_vs_D0','macaque'),
              ('GSE146276','mmusculus','D1_vs_D0','mouse'),('GSE276184','mfascicularis','D1_vs_D0','mechanical_macaque_D1'),
              ('GSE276184','mfascicularis','D3_vs_D0','mechanical_macaque_D3'),('GSE247392','mmusculus','D1_vs_D0','mechanical_mouse')]
    for g,sources in selected.items():
        symbol = symbols.get(g,g.removeprefix('UNRESOLVED_'))
        row = {'gene_id':g,'human_symbol':symbol,'selection_sources':';'.join(sources),'primary_tier':w.loc[g,'primary_tier'] if g in w.index else 'OUTSIDE_EXPRESSED_STRICT9373',
               'in_core613':g in core}
        supported = g in core
        for dataset,sp,c,label in labels:
            if g in w.index:
                value,status = w.loc[g,label+'_log2FC'],w.loc[g,label+'_consistency']
            else:
                z = native[(native.gene==symbol)&(native.dataset==dataset)&(native.species==sp)&(native.contrast==c)]
                value = z.log2FC.iloc[0] if len(z) else np.nan
                status = z.measurement_status.iloc[0] if len(z) else 'NOT_IN_NATIVE_SENTINEL_BRANCH'
                if len(z) and np.isfinite(value):
                    check = native_effect[(native_effect.dataset==dataset)&(native_effect.species==sp)&(native_effect.contrast==c)&(native_effect.native_features==z.native_features.iloc[0])]
                    status = check.directional_consistency.iloc[0] if len(check)==1 else 'NATIVE_CONSISTENCY_UNRESOLVED'
            row[label+'_sterile_log2FC'],row[label+'_sterile_status'] = value,status
            if np.isfinite(value) and abs(value)>=.5 and (status in ['UP_ALL_PAIRS','DOWN_ALL_PAIRS','NOT_ESTIMABLE_N1']):
                supported = True
        row['sterile_wound_support'] = supported
        for label,f in [('discovery',primary),('validation',validation)]:
            for col in ['Model0_log2FC','Model1_log2FC','Model2_log2FC','Model2_FDR','Model0_to_Model2_attenuation_pct']:
                row[label+'_'+col] = f.loc[g,col] if g in f.index else np.nan
        for tag,c,f,_,evidence in animal:
            row[tag+'_'+c+'_log2FC'] = f.loc[g,'log2FC'] if g in f.index else np.nan
            row[tag+'_'+c+'_evidence'] = evidence
        r = rep.loc[g] if g in rep.index else None
        retained = bool(r is not None and r.replicated_Model2_residual)
        robust = bool(r is not None and r.INJURY_ROBUST_INFECTION_ENRICHED)
        heavy = all(np.isfinite(row[k+'_Model0_to_Model2_attenuation_pct']) and row[k+'_Model0_to_Model2_attenuation_pct']>=50 for k in ['discovery','validation'])
        classification = ('WOUND_AMPLIFIED_MIXED' if supported and retained else 'HIGH_WOUND_CONFOUNDING' if supported or heavy
                          else 'INJURY_ROBUST_INFECTION_ENRICHED' if robust else 'INSUFFICIENT_OR_CONTEXT_DEPENDENT')
        row.update(replicated_Model2_residual=retained,strict_injury_robust=robust,classification=classification,
                   interpretation='OPERATIONAL_ASSOCIATION_CLASSIFICATION_NOT_CAUSAL_SPECIFICITY')
        rows.append(row)
    result = pd.DataFrame(rows)
    write(result,'biomarker_confounding_audit.tsv')
    # All human contrasts for selected markers, including HSV/keratoconus and full30 sensitivity.
    allhuman = wide[wide.gene_id.isin(selected)].copy()
    allhuman['human_symbol'] = allhuman.gene_id.map(symbols)
    write(allhuman,'biomarker_human_context_effects.tsv.gz')
    save('biomarker_selection_summary.json',{'unique_audited_genes':len(result),'sentinels':len(SENTINELS),
          'top_overlap_available':len(topover),'top_strict_robust_available':len(strict),'additional_adjusted_candidates':len(exploratory),
          'classification_counts':result.classification.value_counts().to_dict()})


def axes():
    ids,_ = annotations()
    core = core_sets()['Core_0.5']
    w = wound()
    metrics = read('residual_gene_metrics.tsv.gz')
    write(pd.DataFrame([{'axis':a,'symbol':s,'gene_id':ids.get(s,'UNRESOLVED'),'annotation_type':'FIXED_CANONICAL_PANEL_NOT_EXHAUSTIVE_PATHWAY'} for a,ss in AXES.items() for s in ss.split()]),'six_axis_marker_definitions.tsv')
    rows = []
    for (tag,c,a),z in metrics.groupby(['cohort','contrast','analysis_set']):
        z = z.set_index('gene_id')
        u = set(z.index)&set(w.index)
        d = set(z.index[z.M0_DEG])&u
        residual = set(z.index[(z.Model2_FDR<.05)&z.Model2_log2FC.abs().ge(.5)&(np.sign(z.Model2_log2FC)==np.sign(z.Model0_log2FC))])&u
        for axis,genes in AXES.items():
            panel = {ids[s] for s in genes.split() if s in ids}&u
            data = overlap_stats(u,residual,panel,np.sign(w.macaque_log2FC).to_dict(),z.Model2_log2FC.to_dict(),123456)
            rows.append({'cohort':tag,'contrast':c,'analysis_set':a,'axis':axis,'universe_n':len(u),'available_axis_genes':len(panel),
               'axis_M0_DEG_n':len(panel&d),'axis_M0_DEG_core_overlap_n':len(panel&d&core),
               'axis_M0_DEG_wound_overlap_pct':100*len(panel&d&core)/len(panel&d) if panel&d else np.nan,
               'axis_Model2_retained_n':len(panel&residual),'axis_Model2_retained_pct':100*len(panel&residual)/len(panel) if panel else np.nan,
               'residual_axis_fisher_OR':data['fisher_OR'],'residual_axis_fisher_p':data['fisher_p'],
               'available_symbols':';'.join(sorted(s for s in genes.split() if ids.get(s) in panel)),
               'annotation_scope':'FIXED_CANONICAL_PANEL;NONEXHAUSTIVE;AXES_MAY_OVERLAP'})
    frame = pd.DataFrame(rows)
    bh(frame,'residual_axis_fisher_p','residual_axis_BH_FDR')
    write(frame,'six_axis_disentanglement.tsv')


if __name__=='__main__':
    animals()
    biomarker()
    axes()
