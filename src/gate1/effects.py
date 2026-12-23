"""Library-level effect sizes and conservation tiers; never calculate p-values."""
import gc
import json

import anndata as ad
import numpy as np
import pandas as pd

from common import GENES, LOG, OUT, ROOT, STATES


def summarize():
    composition,markers,pseudobulk = [],[],[]
    for path in sorted(OUT.glob('*_annotated.h5ad')):
        if path.name.startswith('._'):
            continue
        obj = ad.read_h5ad(path)
        x = obj.layers['counts']
        symbols = obj.var.symbol_upper.astype(str).to_numpy()
        for library in obj.obs.library.unique():
            lib = obj.obs.library==library
            for compartment in obj.obs.loc[lib,'compartment'].unique():
                compartment_mask = lib&(obj.obs.compartment==compartment)
                subgroups = ['pan_epithelial']+list(STATES)+['Unresolved_epithelial'] if compartment=='Epithelium' else [compartment]
                for state in subgroups:
                    mask = compartment_mask if state not in list(STATES)+['Unresolved_epithelial'] else compartment_mask&(obj.obs.state==state)
                    n = int(mask.sum())
                    if compartment=='Epithelium' and state!='pan_epithelial':
                        composition.append({'library':library,'dataset':obj.obs.dataset.iloc[0],'species':obj.obs.species.iloc[0],
                                            'condition':obj.obs.loc[lib,'condition'].iloc[0], 'state':state,'n_cells':n,
                                            'epithelial_cells':int(compartment_mask.sum()),'proportion':n/max(1,int(compartment_mask.sum())), 'sparse_lt30':n<30})
                    if n==0:
                        continue
                    mask = mask.to_numpy()
                    values = np.asarray(x[mask].sum(axis=0,dtype=np.float64)).ravel()
                    detected = np.asarray((x[mask]>0).sum(axis=0)).ravel()
                    total = float(values.sum())
                    base = {'library':library,'dataset':obj.obs.dataset.iloc[0],'species':obj.obs.species.iloc[0],
                            'condition':obj.obs.loc[lib,'condition'].iloc[0],'state':state,'n_cells':n,
                            'eligible':n>=30 if compartment=='Epithelium' else n>0,
                            'sparse_lt30':n<30,'analysis_scope':'epithelial_primary' if compartment=='Epithelium' else 'non_epithelial_descriptive','total_umi':total}
                    frame = pd.DataFrame({'feature_id':obj.var_names,'native_feature':obj.var.native_feature.astype(str).to_numpy(),
                                          'symbol_upper':symbols,'ensembl_id':obj.var.ensembl_id.fillna('').astype(str).to_numpy(),
                                          'counts':values,'detected_cells':detected,'cpm':values/max(1,total)*1e6,'pct':detected/n})
                    frame['native_symbol'] = obj.var.get('native_symbol',obj.var.native_feature).astype(str).to_numpy()
                    for k,v in base.items():
                        frame[k] = v
                    pseudobulk.append(frame)
                    if compartment=='Epithelium' and state in STATES:
                        for marker in sorted(set(sum(STATES.values(),[]))):
                            ids = np.flatnonzero(symbols==marker)
                            markers.append(dict(base,marker=marker,pct_expressed=float(np.asarray((x[mask][:,ids].sum(axis=1)>0)).mean()) if len(ids) else 0,
                                                mean_cp10k=float(frame.loc[ids,'counts'].sum()/max(total,1)*1e4),native_feature_present=bool(len(ids))))
        del obj,x
        gc.collect()
    pd.DataFrame(composition).to_csv(OUT/'epithelial_state_proportions.tsv',sep='\t',index=False)
    pd.DataFrame(markers).to_csv(OUT/'state_marker_validation.tsv',sep='\t',index=False)
    pb = pd.concat(pseudobulk,ignore_index=True)
    pb.to_csv(OUT/'library_pseudobulk.tsv.gz',sep='\t',index=False)
    return pb


def effect_table(pb,key):
    frames = []
    for (dataset,species,state),group in pb.groupby(['dataset','species','state'],observed=True):
        for wound in ['D1','D3'] if dataset=='GSE276184' else ['D1']:
            sub = group[group.condition.isin(['D0',wound]) & group.eligible & group[key].ne('') & group[key].ne('nan')]
            if not {'D0',wound}.issubset(set(sub.condition)):
                continue
            # Aggregate native duplicates inside libraries before any between-library statistic.
            perlib = sub.groupby([key,'condition','library'],observed=True).agg(
                cpm=('cpm','sum'),pct=('pct','max'),counts=('counts','sum'),n_cells=('n_cells','max')).reset_index()
            perlib['log_cpm'] = np.log2(perlib.cpm+1)
            aggregates = {}
            for condition in ['D0',wound]:
                aggregates[condition] = perlib[perlib.condition==condition].groupby(key,observed=True).agg(
                    libraries=('library','nunique'),mean_log=('log_cpm','mean'),min_log=('log_cpm','min'),
                    max_log=('log_cpm','max'),cpm=('cpm','mean'),pct=('pct','mean'),counts=('counts','sum'),min_cells=('n_cells','min'))
            merged = aggregates['D0'].join(aggregates[wound],how='inner',lsuffix='_control',rsuffix='_wound')
            result = pd.DataFrame(index=merged.index)
            for name,value in [('dataset',dataset),('species',species),('state',state),('contrast',wound+'_vs_D0')]:
                result[name] = value
            result['native_features'] = sub.groupby(key,observed=True).native_feature.agg(lambda x:'|'.join(sorted(set(x))))
            result['native_symbols'] = sub.groupby(key,observed=True)[('native_symbol' if 'native_symbol' in sub else 'native_feature')].agg(lambda x:'|'.join(sorted(set(x))))
            if key!='symbol_upper':
                result['symbol_upper'] = sub.groupby(key,observed=True).symbol_upper.agg(lambda x:'|'.join(sorted(set(x))))
            result['n_control_libraries'] = merged.libraries_control
            result['n_wound_libraries'] = merged.libraries_wound
            result['min_control_cells'] = merged.min_cells_control
            result['min_wound_cells'] = merged.min_cells_wound
            result['sparse_lt30'] = (merged.min_cells_control<30)|(merged.min_cells_wound<30)
            result['log2FC'] = merged.mean_log_wound-merged.mean_log_control
            result['delta_pct'] = (merged.pct_wound-merged.pct_control).astype(object)
            if key=='symbol_upper':
                duplicate = sub.groupby([key,'library'],observed=True).size().groupby(level=0).max().gt(1)
                result.loc[duplicate.reindex(result.index,fill_value=False),'delta_pct'] = 'NOT_ESTIMABLE_DUPLICATE_NATIVE_FEATURES'
            result['control_cpm'] = merged.cpm_control
            result['wound_cpm'] = merged.cpm_wound
            consistent = np.where(merged.min_log_wound>merged.max_log_control,'UP_ALL_PAIRS',
                                  np.where(merged.max_log_wound<merged.min_log_control,'DOWN_ALL_PAIRS','INCONSISTENT'))
            result['directional_consistency'] = np.where((merged.libraries_control>=2)&(merged.libraries_wound>=2),consistent,'NOT_ESTIMABLE_N1')
            result['detected'] = merged.counts_control+merged.counts_wound>0
            frames.append(result.reset_index())
    return pd.concat(frames,ignore_index=True)


def expression_denominators(pb):
    triples = pd.read_csv(ROOT/'results/gate0/ortholog_threeway.tsv',sep='\t')
    rows = []
    for state in ['pan_epithelial']+list(STATES):
        available,detected = [],[]
        row = {'state':state,'strict_threeway_universe':len(triples)}
        for species in ['hsapiens','mfascicularis','mmusculus']:
            sub = pb[(pb.dataset=='GSE146276')&(pb.species==species)&(pb.state==state)&pb.eligible&pb.ensembl_id.ne('')]
            valid = {'D0','D1'}.issubset(set(sub.condition))
            available.append(valid)
            ids = set(sub.loc[sub.counts>0,'ensembl_id']) if valid else set()
            measured = triples[species].isin(set(sub.ensembl_id)) if valid else pd.Series(False,index=triples.index)
            expressed = triples[species].isin(ids)
            detected.append(expressed)
            row[species+'_eligible_contrast'] = valid
            row[species+'_measured_strict_genes'] = int(measured.sum())
            row[species+'_detected_strict_genes'] = int(expressed.sum())
        row['N_expressed_denominator'] = int(np.logical_and.reduce(detected).sum()) if all(available) else 'NOT_ESTIMABLE_MISSING_SPECIES_STATE'
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT/'strict_ortholog_expression_denominators.tsv',sep='\t',index=False)


def classify(row,threshold):
    core = []
    for sp in ['hsapiens','mfascicularis','mmusculus']:
        value = row.get(sp+'_log2FC',np.nan)
        consistent = row.get(sp+'_consistency','MISSING')
        core.append(int(np.sign(value)) if pd.notna(value) and abs(value)>=threshold and consistent in ['UP_ALL_PAIRS','DOWN_ALL_PAIRS'] else 0)
    h,m,u = core
    if h and h==m==u:
        mechanical = any(pd.notna(row.get(k,np.nan)) and abs(row[k])>=threshold and np.sign(row[k])==h
                         and row.get(k+'_consistency','NOT_ESTIMABLE_N1') in ['UP_ALL_PAIRS','DOWN_ALL_PAIRS','NOT_ESTIMABLE_N1']
                         for k in ['mechanical_macaque_D1','mechanical_macaque_D3','mechanical_mouse_D1'])
        return 'Tier_1A' if mechanical else 'Tier_1B'
    if h and h==m and u!=h:
        return 'Tier_2A'
    if m and m==u and h!=m:
        return 'Tier_2B'
    if any(core):
        return 'Tier_3'
    return 'Tier_4'


def tiers(effects):
    triples = pd.read_csv(ROOT/'results/gate0/ortholog_threeway.tsv',sep='\t')
    frames = []
    for state in ['pan_epithelial']+list(STATES):
        table = triples.copy()
        for sp in ['hsapiens','mfascicularis','mmusculus']:
            sub = effects[(effects.dataset=='GSE146276')&(effects.species==sp)&(effects.state==state)]
            table = table.merge(sub[['ensembl_id','log2FC','delta_pct','directional_consistency','detected']].rename(columns={'ensembl_id':sp,'log2FC':sp+'_log2FC','delta_pct':sp+'_delta_pct','directional_consistency':sp+'_consistency','detected':sp+'_detected'}),on=sp,how='left')
        for gse,sp,contrast,label in [('GSE276184','mfascicularis','D1_vs_D0','mechanical_macaque_D1'),('GSE276184','mfascicularis','D3_vs_D0','mechanical_macaque_D3'),('GSE247392','mmusculus','D1_vs_D0','mechanical_mouse_D1')]:
            sub = effects[(effects.dataset==gse)&(effects.species==sp)&(effects.state==state)&(effects.contrast==contrast)]
            table = table.merge(sub[['ensembl_id','log2FC','directional_consistency']].rename(columns={'ensembl_id':sp,'log2FC':label,'directional_consistency':label+'_consistency'}),on=sp,how='left')
        table['state'] = state
        table['expressed_all_three'] = table[[sp+'_detected' for sp in ['hsapiens','mfascicularis','mmusculus']]].fillna(False).all(axis=1)
        table['N_expressed_denominator'] = int(table.expressed_all_three.sum())
        table['primary_tier'] = table.apply(lambda r:classify(r,0.5) if r.expressed_all_three else 'Tier_4',axis=1)
        for threshold in [0.25,0.5,1.0]:
            table[f'tier_at_{threshold}'] = table.apply(lambda r:classify(r,threshold) if r.expressed_all_three else 'Tier_4',axis=1)
        frames.append(table)
    master = pd.concat(frames,ignore_index=True)
    # Explicit strings distinguish absent/sparse contrast from a measured zero.
    master.fillna('NOT_ESTIMABLE').to_csv(OUT/'cross_species_wound_program_tiers.tsv',sep='\t',index=False)
    summaries = []
    for state,group in master.groupby('state'):
        for threshold in [0.25,0.5,1.0]:
            for tier in ['Tier_1A','Tier_1B','Tier_2A','Tier_2B','Tier_3','Tier_4']:
                indices = set(group.index[group[f'tier_at_{threshold}']==tier])
                reference = set(group.index[group.primary_tier==tier])
                summaries.append({'state':state,'threshold':threshold,'tier':tier,'genes':len(indices),
                                  'expressed_genes_in_tier':int(((group[f'tier_at_{threshold}']==tier)&group.expressed_all_three).sum()),
                                  'N_expressed_denominator':int(group.expressed_all_three.sum()),'total_strict_denominator':len(group),
                                  'jaccard_vs_0_5':len(indices&reference)/max(1,len(indices|reference))})
    pd.DataFrame(summaries).to_csv(OUT/'tier_threshold_sensitivity.tsv',sep='\t',index=False)
    human = pd.read_csv(ROOT/'data/raw/metadata/biomart_v2_hsapiens_genes.tsv',sep='\t',header=None,keep_default_na=False)
    symbol_by_id = dict(zip(human[0],human[1]))
    panels = {
        'Epithelial_barrier_migration':['KRT12','KRT3','KRT14','KRT5','KRT16','ITGB4','COL17A1','CLDN4','DSP','CDH1','EPCAM'],
        'AP1_stress':['FOS','JUN','FOSB','JUNB','JUND','ATF3','EGR1','DUSP1'],
        'Inflammation_chemokines':['S100A8','MMP9','CXCL9','CXCL10','CCL20','IL1B','IL6','OSM','PTPN6','NCF4'],
        'ECM_remodeling':['LUM','KERA','DCN','COL1A1','COL1A2','COL3A1','FN1','MMP2','MMP9','TIMP1','TIMP2'],
        'Interferon_response':['ISG15','IRF7','STAT1','IFIT2','IFIT3','MX1','OAS1'],
        'Cell_cycle':['MKI67','TOP2A','UBE2C','PCNA','BIRC5','CDK1','CCNB1','CCNB2'],
    }
    master['human_symbol'] = master.hsapiens.map(symbol_by_id).fillna('UNNAMED')
    profiles = []
    for (state,threshold,tier),summary in pd.DataFrame(summaries).groupby(['state','threshold','tier']):
        group = master[master.state==state]
        selected = group[group[f'tier_at_{threshold}']==tier]
        for panel,genes in panels.items():
            native_background = group[group.human_symbol.isin(genes)&group.expressed_all_three]
            hits = selected[selected.human_symbol.isin(genes)&selected.expressed_all_three]
            profiles.append({'state':state,'threshold':threshold,'tier':tier,'panel':panel,'panel_genes_in_expressed_background':len(native_background),
                             'tier_panel_genes':len(hits),'symbols':'|'.join(sorted(hits.human_symbol)),
                             'profile_definition':'Prespecified illustrative canonical panel; descriptive overlap, not statistical pathway enrichment'})
    pd.DataFrame(profiles).to_csv(OUT/'program_pathway_profiles.tsv',sep='\t',index=False)
    return master


def sentinels(native):
    retention = pd.read_csv(ROOT/'results/gate0/ortholog_sentinel_audit.tsv',sep='\t').set_index('gene')
    # Human source uses the historical IL8 symbol. Validate this exact alias;
    # do not apply suffix stripping or any paralog substitution.
    human_ann = pd.read_csv(ROOT/'data/raw/gate1/ensembl116_hsapiens_annotation.tsv',sep='\t',header=None,keep_default_na=False)
    alias_ids = set(human_ann.loc[human_ann[2].eq('IL8'),0])
    assert len(alias_ids)==1 and alias_ids==set(human_ann.loc[human_ann[1].eq('CXCL8'),0])
    rows,alias_audit = [],[]
    contrasts = native[['dataset','species','state','contrast']].drop_duplicates()
    required = [('GSE146276',sp,'pan_epithelial','D1_vs_D0') for sp in ['hsapiens','mfascicularis','mmusculus']]
    required += [('GSE276184','mfascicularis','pan_epithelial',contrast) for contrast in ['D1_vs_D0','D3_vs_D0']]
    required += [('GSE247392','mmusculus',state,'D1_vs_D0') for state in ['pan_epithelial','Stroma','Immune','Endothelium']]
    contrasts = pd.concat([contrasts,pd.DataFrame(required,columns=contrasts.columns)],ignore_index=True).drop_duplicates()
    for contrast in contrasts.itertuples(index=False):
        if contrast.state not in ['pan_epithelial','Stroma','Immune','Endothelium']:
            continue
        sub = native[(native.dataset==contrast.dataset)&(native.species==contrast.species)&(native.state==contrast.state)&(native.contrast==contrast.contrast)]
        for gene in GENES+['CXCL1','CXCL2']:
            found = sub[sub.symbol_upper==gene]
            alias_used = False
            if found.empty and contrast.species=='hsapiens' and gene=='CXCL8':
                found = sub[sub.symbol_upper=='IL8']
                alias_used = not found.empty
            base = dict(zip(['dataset','species','state','contrast'],contrast))
            base['measurement_status'] = 'NO_ELIGIBLE_COMPARTMENT_CONTRAST' if sub.empty else 'EXACT_NATIVE_FEATURE_UNAVAILABLE' if found.empty else 'MEASURED'
            if alias_used:
                base['measurement_status'] = 'MEASURED_VALIDATED_NATIVE_ALIAS'
                alias_audit.append(dict(base,gene='CXCL8',native_alias='IL8',validated_ensembl_id='|'.join(sorted(alias_ids)),
                                        validation='Unique exact Ensembl116 external_synonym IL8 for canonical CXCL8; native track only; primary feature mapping unchanged'))
            status = 'STRICT_RETAINED' if gene in retention.index and bool(retention.loc[gene,'strict_threeway_retained']) else 'OUTSIDE_STRICT_NATIVE_SENSITIVITY'
            if gene=='CXCL8' and contrast.species=='mmusculus':
                status = 'NO_MOUSE_1TO1_ORTHOLOG'
            if found.empty:
                rows.append(dict(base,gene=gene,native_features='NO_ELIGIBLE_COMPARTMENT' if sub.empty else 'NATIVE_FEATURE_UNAVAILABLE',native_symbols='NOT_AVAILABLE',log2FC='NOT_ESTIMABLE',delta_pct='NOT_ESTIMABLE',ortholog_retention_status=status))
            else:
                r = found.iloc[0]
                if r.sparse_lt30:
                    base['measurement_status'] = 'MEASURED_SPARSE_NON_EPITHELIAL_DESCRIPTIVE_ONLY'+('_VALIDATED_ALIAS' if alias_used else '')
                rows.append(dict(base,gene=gene,native_features=r.native_features,native_symbols=r.native_symbols,log2FC=r.log2FC,delta_pct=r.delta_pct,ortholog_retention_status=status))
    result = pd.DataFrame(rows)
    result.to_csv(OUT/'sentinel_23_native_wound_response.tsv',sep='\t',index=False)
    pd.DataFrame(alias_audit).to_csv(OUT/'sentinel_native_alias_audit.tsv',sep='\t',index=False)
    return result


def main():
    pb = summarize()
    expression_denominators(pb)
    native = effect_table(pb,'symbol_upper')
    native.to_csv(OUT/'native_wound_effects.tsv.gz',sep='\t',index=False)
    native[(native.dataset=='GSE247392')&(native.state.isin(['Stroma','Immune','Endothelium']))].to_csv(OUT/'gse247392_non_epithelial_wound_effects.tsv',sep='\t',index=False)
    sentinel = sentinels(native)
    positive = sentinel[(sentinel.dataset=='GSE146276')&(sentinel.state=='pan_epithelial')&sentinel.gene.isin(['KRT12','KRT16','KRT6A','KRT17'])].copy()
    positive['expected_direction'] = np.where(positive.gene=='KRT12','DOWN','UP')
    positive['direction_pass'] = positive.apply(lambda r:False if r.log2FC=='NOT_ESTIMABLE' else (float(r.log2FC)<0 if r.gene=='KRT12' else float(r.log2FC)>0),axis=1)
    positive.to_csv(OUT/'positive_control_check.tsv',sep='\t',index=False)
    # KRT6A/KRT17 native symbols may truly be unavailable; do not rewrite labels to force success.
    if not positive.direction_pass.all():
        (OUT/'BIOLOGICAL_HARD_STOP.json').write_text(json.dumps({'reason':'One or more required canonical controls absent/inverted; do not construct conservation programs until label/orientation diagnosis','failed':positive[~positive.direction_pass].to_dict('records')},indent=2))
        LOG.error('Biological positive-control hard stop; effect tables saved, conservation tiers withheld')
        return
    stable = effect_table(pb,'ensembl_id')
    stable.to_csv(OUT/'stable_id_wound_effects.tsv.gz',sep='\t',index=False)
    tiers(stable)


if __name__=='__main__':
    main()
