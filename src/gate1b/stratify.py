"""Amended tiers from sealed library pseudobulk; no raw/QC/clustering operations."""
import json

import numpy as np
import pandas as pd

from common import COHORTS, LABELS, MECHANICAL, OUT, ROOT, SPECIES, STATES, TIERS


def derive_stable_effects():
    triples = pd.read_csv(ROOT/'results/gate0/ortholog_threeway.tsv',sep='\t')
    strict_ids = set(triples[['hsapiens','mfascicularis','mmusculus']].to_numpy().ravel())
    cols = ['dataset','species','library','condition','state','eligible','ensembl_id','cpm','pct','counts','n_cells']
    parts = []
    for chunk in pd.read_csv(OUT/'library_pseudobulk.tsv.gz',sep='\t',usecols=cols,keep_default_na=False,chunksize=250000):
        sub = chunk[chunk.state.isin(STATES)&chunk.eligible&chunk.ensembl_id.isin(strict_ids)].copy()
        if not sub.empty:
            parts.append(sub)
    pb = pd.concat(parts,ignore_index=True)
    assert not pb.duplicated(['dataset','species','state','library','ensembl_id']).any()
    assert (pb.n_cells>=30).all()
    pb['log_cpm'] = np.log2(pb.cpm+1)
    frames = []
    for (dataset,species,state),group in pb.groupby(['dataset','species','state'],observed=True):
        for wound in ['D1','D3'] if dataset=='GSE276184' else ['D1']:
            stats = {}
            for condition in ['D0',wound]:
                stats[condition] = group[group.condition==condition].groupby('ensembl_id',observed=True).agg(
                    libraries=('library','nunique'),mean_log=('log_cpm','mean'),min_log=('log_cpm','min'),max_log=('log_cpm','max'),
                    cpm=('cpm','mean'),pct=('pct','mean'),counts=('counts','sum'),min_cells=('n_cells','min'))
            f = stats['D0'].merge(stats[wound],left_index=True,right_index=True,suffixes=('_control','_wound'))
            if f.empty:
                continue
            frame = pd.DataFrame(index=f.index)
            for key,value in [('dataset',dataset),('species',species),('state',state),('contrast',wound+'_vs_D0')]:
                frame[key] = value
            frame['log2FC'] = f.mean_log_wound-f.mean_log_control
            frame['delta_pct'] = f.pct_wound-f.pct_control
            frame['control_cpm'],frame['wound_cpm'] = f.cpm_control,f.cpm_wound
            frame['n_control_libraries'],frame['n_wound_libraries'] = f.libraries_control,f.libraries_wound
            frame['min_control_cells'],frame['min_wound_cells'] = f.min_cells_control,f.min_cells_wound
            complete = (f.libraries_control>=2)&(f.libraries_wound>=2)
            consistency = np.where(f.min_log_wound>f.max_log_control,'UP_ALL_PAIRS',
                                   np.where(f.max_log_wound<f.min_log_control,'DOWN_ALL_PAIRS','INCONSISTENT'))
            frame['directional_consistency'] = np.where(complete,consistency,'NOT_ESTIMABLE_N1')
            frame['detected'] = f.counts_control+f.counts_wound>0
            frames.append(frame.reset_index())
    effects = pd.concat(frames,ignore_index=True)
    effects.to_csv(OUT/'gate1b_stable_id_wound_effects.tsv.gz',sep='\t',index=False)
    return effects


def qualifying_sign(row,label,threshold):
    value = row.get(label+'_log2FC',np.nan)
    if not np.isfinite(value) or abs(value)<threshold:
        return 0
    status = row.get(label+'_consistency','MISSING')
    expected = 'UP_ALL_PAIRS' if value>0 else 'DOWN_ALL_PAIRS'
    replicated = status==expected and row.get(label+'_n_control',0)>=2 and row.get(label+'_n_wound',0)>=2
    pooled = label=='mechanical_mouse' and status=='NOT_ESTIMABLE_N1' and row.get(label+'_n_control',0)==1 and row.get(label+'_n_wound',0)==1
    return int(np.sign(value)) if replicated or pooled else 0


def classify(row,threshold):
    q = {label:qualifying_sign(row,label,threshold) for label in COHORTS}
    h,m,u = (q[label] for label in ['human','macaque','mouse'])
    mechanical = [label for label in MECHANICAL if m and q[label]==m]
    if h and h==m==u and mechanical:
        tier,reason,direction = 'Tier_1B','ALL_THREE_CORE_AND_MECHANICAL_SUPPORT',m
    elif m and m==u and mechanical:
        tier,reason,direction = 'Tier_1A','ANIMAL_CORE_AND_MECHANICAL_SUPPORT_EXCLUDING_1B',m
    elif m and m==u and h in [0,m]:
        tier,reason,direction = 'Tier_4',('MULTICOHORT_CONCORDANT_BUT_MECHANICAL_DISCORDANT' if any(q[label]==-m for label in MECHANICAL) else 'MULTICOHORT_CONCORDANT_BUT_MECHANICAL_UNCONFIRMED'),m
    elif h and any(q[label]==h for label in ['macaque','mechanical_macaque_D1','mechanical_macaque_D3']) and not any(q[label]==h for label in ['mouse','mechanical_mouse']):
        tier,reason,direction = 'Tier_2B','HUMAN_MACAQUE_SUPPORT_NO_SAME_SIGN_QUALIFYING_MOUSE_COHORT',h
    elif h:
        tier,reason,direction = 'Tier_2A','HUMAN_ACTIVE_OUTSIDE_VALIDATED_INVIVO_CORE',h
    else:
        species_active = [bool(h),any(q[label] for label in ['macaque','mechanical_macaque_D1','mechanical_macaque_D3']),any(q[label] for label in ['mouse','mechanical_mouse'])]
        if sum(species_active)==1:
            tier,reason = 'Tier_3','SINGLE_SPECIES_RESTRICTED_SUPPORT'
            signs = {x for x in q.values() if x}
            direction = signs.pop() if len(signs)==1 else 0
        elif not any(q.values()):
            raw_threshold = any(np.isfinite(row.get(label+'_log2FC',np.nan)) and abs(row[label+'_log2FC'])>=threshold for label in COHORTS)
            tier,reason,direction = 'Tier_4','THRESHOLD_MET_BUT_LIBRARY_INCONSISTENT' if raw_threshold else 'NO_QUALIFYING_EFFECT',0
        else:
            tier,reason,direction = 'Tier_4','MULTICOHORT_HETEROGENEITY_OR_REQUIRED_CORE_PAIR_MISSING',0
    return tier,reason,direction


def make_state_table(effects,state):
    table = pd.read_csv(ROOT/'results/gate0/ortholog_threeway.tsv',sep='\t')
    assert len(table)==14281
    for label,(dataset,species,contrast) in COHORTS.items():
        sub = effects[(effects.dataset==dataset)&(effects.species==species)&(effects.state==state)&(effects.contrast==contrast)]
        columns = {'ensembl_id':species,'log2FC':label+'_log2FC','delta_pct':label+'_delta_pct','directional_consistency':label+'_consistency',
                   'detected':label+'_detected','n_control_libraries':label+'_n_control','n_wound_libraries':label+'_n_wound',
                   'min_control_cells':label+'_min_control_cells','min_wound_cells':label+'_min_wound_cells'}
        table = table.merge(sub[list(columns)].rename(columns=columns),on=species,how='left',validate='one_to_one')
    detected = table[[label+'_detected' for label in SPECIES]].eq(True).all(axis=1)
    table = table[detected].copy()
    assert len(table)==STATES[state], (state,len(table))
    human = pd.read_csv(ROOT/'data/raw/metadata/biomart_v2_hsapiens_genes.tsv',sep='\t',header=None,keep_default_na=False)
    names = dict(zip(human[0],human[1]))
    table['human_symbol'] = table.hsapiens.map(names).replace('','UNNAMED').fillna('UNNAMED')
    table['state'],table['N_expressed_denominator'] = state,len(table)
    for threshold in [0.25,0.5,1.0]:
        classified = [classify(row,threshold) for row in table.to_dict('records')]
        table[f'tier_at_{threshold}'] = [value[0] for value in classified]
        table[f'reason_at_{threshold}'] = [value[1] for value in classified]
        if threshold==0.5:
            table['primary_tier'] = table[f'tier_at_{threshold}']
            table['tier_reason'] = table[f'reason_at_{threshold}']
            table['program_direction'] = [value[2] for value in classified]
    table['tier_label'] = table.primary_tier.map(LABELS)
    records = table.to_dict('records')
    for label in COHORTS:
        table[label+'_qualifying_sign'] = [qualifying_sign(row,label,0.5) for row in records]
    confirmations,scores,pool_only,animal_support,species_counts,cohort_counts = [],[],[],[],[],[]
    for row in records:
        d = row['program_direction']
        confirming = [label for label in MECHANICAL if d and qualifying_sign(row,label,0.5)==d]
        q = {label:qualifying_sign(row,label,0.5) for label in COHORTS}
        animal_support.append('|'.join(label for label in COHORTS if label!='human' and q['human'] and q[label]==q['human']) or 'NONE')
        species_counts.append(sum([bool(q['human']),any(q[label] for label in ['macaque','mechanical_macaque_D1','mechanical_macaque_D3']),any(q[label] for label in ['mouse','mechanical_mouse'])]))
        cohort_counts.append(sum([bool(q['human']),bool(q['macaque']),bool(q['mouse']),bool(q['mechanical_macaque_D1'] or q['mechanical_macaque_D3']),bool(q['mechanical_mouse'])]))
        confirmations.append('|'.join(confirming) or 'NONE')
        pool_only.append(confirming==['mechanical_mouse'])
        if row['primary_tier'] in ['Tier_1A','Tier_1B']:
            shared = ['macaque','mouse']+(['human'] if row['primary_tier']=='Tier_1B' else [])
            score = min(min(abs(row[label+'_log2FC']) for label in shared),max(abs(row[label+'_log2FC']) for label in confirming))
        elif row['primary_tier']=='Tier_2A':
            score = abs(row['human_log2FC'])
        else:
            score = np.nan
        scores.append(score)
    table['mechanical_confirmation_cohorts'] = confirmations
    table['mechanical_support_pool_only'] = pool_only
    table['human_same_sign_animal_cohorts'] = animal_support
    table['qualifying_species_count'] = species_counts
    table['qualifying_cohort_unit_count'] = cohort_counts
    table['ranking_score'] = scores
    return table.sort_values('hsapiens').reset_index(drop=True)


def jaccard(a,b):
    return len(a&b)/len(a|b) if a|b else 1.0


def summarize_tables(tables):
    rows = []
    for state,table in tables.items():
        reference_core = set(table.loc[table.primary_tier.isin(['Tier_1A','Tier_1B']),'hsapiens'])
        for threshold in [0.25,0.5,1.0]:
            core = set(table.loc[table[f'tier_at_{threshold}'].isin(['Tier_1A','Tier_1B']),'hsapiens'])
            for tier in TIERS:
                genes = set(table.loc[table[f'tier_at_{threshold}']==tier,'hsapiens'])
                reference = set(table.loc[table.primary_tier==tier,'hsapiens'])
                rows.append({'state':state,'threshold':threshold,'tier':tier,'tier_label':LABELS[tier],'genes':len(genes),
                             'N_expressed_denominator':len(table),'jaccard_vs_0_5':jaccard(genes,reference),
                             'reference_retained_fraction':len(genes&reference)/len(reference) if reference else 'NOT_ESTIMABLE_EMPTY_REFERENCE',
                             'relative_count_change_vs_0_5':(len(genes)-len(reference))/len(reference) if reference else 'NOT_ESTIMABLE_EMPTY_REFERENCE',
                             'combined_invivo_core_genes':len(core),'combined_invivo_jaccard_vs_0_5':jaccard(core,reference_core)})
    pd.DataFrame(rows).to_csv(OUT/'tier_threshold_sensitivity.tsv',sep='\t',index=False)


PANELS = {
    'Epithelial_barrier_migration':'KRT12 KRT3 KRT14 KRT5 KRT16 ITGB4 COL17A1 CLDN4 DSP CDH1 EPCAM',
    'AP1_stress':'FOS JUN FOSB JUNB JUND ATF3 EGR1 DUSP1',
    'Inflammation_chemokines':'S100A8 MMP9 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4',
    'ECM_remodeling':'LUM KERA DCN COL1A1 COL1A2 COL3A1 FN1 MMP2 MMP9 TIMP1 TIMP2',
    'Interferon_response':'ISG15 IRF7 STAT1 IFIT2 IFIT3 MX1 OAS1',
    'Cell_cycle':'MKI67 TOP2A UBE2C PCNA BIRC5 CDK1 CCNB1 CCNB2',
}


def highlights(pan):
    parts = []
    for tier in ['Tier_1B','Tier_1A','Tier_2A']:
        for direction,limit in [(1,15),(-1,10)]:
            part = pan[(pan.primary_tier==tier)&(pan.program_direction==direction)].sort_values(['ranking_score','hsapiens'],ascending=[False,True]).head(limit).copy()
            part['rank'] = range(1,len(part)+1)
            part['requested_top_n'] = limit
            part['local_functional_annotation'] = part.human_symbol.map(lambda gene:'|'.join(panel for panel,genes in PANELS.items() if gene in genes.split()) or 'NO_LOCAL_PANEL_ANNOTATION')
            part['annotation_source'] = 'Existing project canonical marker panels; descriptive membership, no pathway inference p-values'
            parts.append(part)
    pd.concat(parts,ignore_index=True).to_csv(OUT/'tier_pathway_highlights.tsv',sep='\t',index=False,na_rep='NOT_ESTIMABLE')


def controls():
    native = pd.read_csv(OUT/'native_wound_effects.tsv.gz',sep='\t',low_memory=False)
    sentinel = pd.read_csv(OUT/'sentinel_23_native_wound_response.tsv',sep='\t',keep_default_na=False)
    selected = []
    genes = ['KRT16','KRT17','S100A8','S100A9','MMP9','IL1B','KRT6A']
    for label,(dataset,species,contrast) in COHORTS.items():
        if label=='human':
            continue
        for gene in genes:
            found = native[(native.dataset==dataset)&(native.species==species)&(native.contrast==contrast)&(native.state=='pan_epithelial')&native.symbol_upper.eq(gene)]
            if found.empty:
                assert label=='macaque' and gene=='KRT6A'
                continue
            row = found.iloc[0].to_dict()
            row.update(cohort=label,gene=gene,mean_direction_pass=bool(row['log2FC']>0),effect_ge_0_5=bool(row['log2FC']>=0.5))
            selected.append(row)
    frame = pd.DataFrame(selected)
    assert len(frame)==34 and frame.mean_direction_pass.all()
    frame.to_csv(OUT/'gate1b_amended_positive_controls.tsv',sep='\t',index=False)
    divergent = ['KRT12','KRT16','KRT6A','KRT17','S100A8','S100A9','MMP9','IL1B','IL6','CXCL8','CCL20']
    divergence = sentinel[sentinel.state.eq('pan_epithelial')&sentinel.gene.isin(divergent)].copy()
    divergence['context'] = np.where(divergence.species.eq('hsapiens'),'human_ex_vivo','in_vivo')
    consistency = native[['dataset','species','state','contrast','symbol_upper','directional_consistency']].rename(columns={'symbol_upper':'gene'})
    divergence = divergence.merge(consistency,on=['dataset','species','state','contrast','gene'],how='left')
    divergence.loc[divergence.native_symbols.eq('IL8'),'directional_consistency'] = native.loc[(native.dataset=='GSE146276')&(native.species=='hsapiens')&(native.state=='pan_epithelial')&native.symbol_upper.eq('IL8'),'directional_consistency'].iloc[0]
    divergence.fillna('NOT_ESTIMABLE').to_csv(OUT/'exvivo_vs_invivo_divergence_summary.tsv',sep='\t',index=False)


def write_outputs(effects):
    tables = {state:make_state_table(effects,state) for state in STATES}
    pan = tables['pan_epithelial'].copy()
    for state in ['Basal_Limbal','Superficial']:
        sub = tables[state].set_index('hsapiens')
        pan[state+'_tier'] = pan.hsapiens.map(sub.primary_tier).fillna('NOT_IN_STATE_EXPRESSED_DENOMINATOR')
        pan[state+'_same_tier'] = pan[state+'_tier']==pan.primary_tier
        pan[state+'_same_direction'] = pan.hsapiens.map(sub.program_direction).eq(pan.program_direction)&pan.program_direction.ne(0)
        pan[state+'_both_invivo_core'] = pan.primary_tier.isin(['Tier_1A','Tier_1B'])&pan[state+'_tier'].isin(['Tier_1A','Tier_1B'])
    pan.to_csv(OUT/'cross_species_wound_program_tiers.tsv',sep='\t',index=False,na_rep='NOT_ESTIMABLE')
    pd.concat([tables[state] for state in ['Basal_Limbal','Superficial']],ignore_index=True).to_csv(OUT/'gate1b_state_wound_program_tiers.tsv',sep='\t',index=False,na_rep='NOT_ESTIMABLE')
    summarize_tables(tables)
    highlights(pan)
    for state,table in tables.items():
        print(state,len(table),table.primary_tier.value_counts().to_dict(),flush=True)


def main():
    assert json.loads((OUT/'gate1b_input_seal_verification.json').read_text())['verified']
    controls()
    write_outputs(derive_stable_effects())


if __name__=='__main__':
    main()
