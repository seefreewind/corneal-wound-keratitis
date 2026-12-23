"""Exact expressed-universe overlaps, gene-label nulls and non-epithelial bounds."""
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, hypergeom, pearsonr, spearmanr

from common import G1, ROOT, SEED, bh, contexts, core_sets, read, save, wound, write


def overlap_stats(universe,responders,target,directions,effects,seed):
    u,d,s = set(universe),set(responders)&set(universe),set(target)&set(universe)
    k = len(d&s)
    n,m,N = len(d),len(s),len(u)
    cells = [[k,n-k],[m-k,N-m-n+k]]
    odds,p = fisher_exact(cells,alternative='two-sided')
    rng = np.random.default_rng(seed)
    draws = rng.hypergeometric(m,N-m,n,size=10000) if N and n else np.zeros(10000,dtype=int)
    observed_mass = hypergeom.pmf(k,N,m,n) if N and n else 1.
    mass = hypergeom.pmf(draws,N,m,n) if N and n else np.ones(10000)
    both = [g for g in d&s if directions.get(g,0)!=0 and np.isfinite(effects.get(g,np.nan))]
    same = sum(np.sign(effects[g])==directions[g] for g in both)
    return {'universe_n':N,'responsive_n':n,'target_in_universe_n':m,'overlap_n':k,
            'overlap_pct':100*k/n if n else np.nan,'sign_evaluable_n':len(both),'same_direction_n':same,
            'sign_concordance_pct':100*same/len(both) if both else np.nan,
            'fisher_OR':odds,'fisher_p':p,'permutation_two_sided_p':(1+np.sum(mass<=observed_mass*(1+1e-10)))/10001,
            'permutation_enrichment_p':(1+np.sum(draws>=k))/10001,'permutations':10000,'seed':seed,
            'null_expected_overlap':n*m/N if N else np.nan}


def non_epi():
    source = read('gse247392_non_epithelial_wound_effects.tsv',G1)
    source = source[source.state.isin(['Stroma','Immune'])].copy()
    ann = pd.read_csv(ROOT/'data/raw/gate1/ensembl116_mmusculus_annotation.tsv',sep='\t',header=None,
                      names=['mouse','symbol','synonym','chromosome','biotype'],keep_default_na=False)
    direct = ann.groupby('symbol').mouse.unique()
    aliases = ann[ann.synonym.ne('')].groupby('synonym').mouse.unique()
    lookup = {s:v[0] for s,v in direct.items() if len(v)==1}
    lookup.update({s:v[0] for s,v in aliases.items() if len(v)==1 and s not in direct})
    mouse_to_h = wound().reset_index().set_index('mmusculus').hsapiens.to_dict()
    mapped = []
    for r in source.itertuples(index=False):
        candidates = {lookup.get(s,'') for s in str(r.native_features).split('|')}
        candidates.discard('')
        native = next(iter(candidates)) if len(candidates)==1 else ''
        mapped.append(mouse_to_h.get(native,''))
    source['human_id'] = mapped
    source['in_strict_9373'] = source.human_id.ne('')
    source['effect_qualifies'] = source.in_strict_9373 & source.detected & source.log2FC.abs().ge(.5)
    source['evidence_type'] = 'MOUSE_N1_POOL_DESCRIPTIVE_ONLY;IMMUNE_CONTROL_13_CELLS'
    write(source,'non_epithelial_sterile_mapping_audit.tsv.gz')
    f = source[source.effect_qualifies].copy()
    sets,signs = {},{}
    for state in ['Stroma','Immune']:
        z = f[f.state==state]
        name = 'NonEpi_'+state
        sets[name] = set(z.human_id)
        signs[name] = {g:int(np.sign(v.log2FC.iloc[0])) if np.sign(v.log2FC).nunique()==1 else 0 for g,v in z.groupby('human_id')}
    sets['NonEpi_Union'] = sets['NonEpi_Stroma']|sets['NonEpi_Immune']
    signs['NonEpi_Union'] = {}
    for g,z in f.groupby('human_id'):
        signs['NonEpi_Union'][g] = int(np.sign(z.log2FC.iloc[0])) if np.sign(z.log2FC).nunique()==1 else 0
    return sets,signs


def run():
    f = wound()
    targets = core_sets()
    ne,nesigns = non_epi()
    targets.update(ne)
    targets['NonEpi_AdditionalBeyond613'] = ne['NonEpi_Union']-targets['Core_0.5']
    targets['Core613_plus_NonEpi'] = ne['NonEpi_Union']|targets['Core_0.5']
    directions = np.sign(f.macaque_log2FC).to_dict()
    rows,correlations = [],[]
    seed = SEED
    for cohort,contrast,analysis,z in contexts():
        u = set(z.index)&set(f.index)
        valid = z.loc[sorted(u)]
        sig = (valid.FDR<.05)&valid.log2FC.abs().ge(1)
        all_n = int(((z.FDR<.05)&z.log2FC.abs().ge(1)).sum())
        for direction in ['Up','Down','Total']:
            d = set(valid.index[sig & (valid.log2FC.gt(0) if direction=='Up' else valid.log2FC.lt(0) if direction=='Down' else True)])
            for name,target in targets.items():
                if name.startswith('NonEpi'):
                    dr = nesigns.get(name,nesigns['NonEpi_Union'])
                elif name=='Core613_plus_NonEpi':
                    dr = {g:directions[g] if g in targets['Core_0.5'] else nesigns['NonEpi_Union'].get(g,0) for g in target}
                else:
                    dr = directions
                stats = overlap_stats(u,d,target,dr,valid.log2FC.to_dict(),seed)
                rows.append(dict(cohort=cohort,contrast=contrast,analysis_set=analysis,direction=direction,target=name,
                    global_target_n=len(target),all_cohort_DEG_n=all_n,
                    evidence_type='N1_POOL_DESCRIPTIVE_SET_MEMBERSHIP' if 'NonEpi' in name else 'STERILE_EFFECTS_DESCRIPTIVE;BULK_GENE_SET_TEST',**stats))
                seed += 1
        for effect in ['human_log2FC','macaque_log2FC','mouse_log2FC','mechanical_macaque_D1_log2FC','mechanical_macaque_D3_log2FC']:
            joined = pd.concat([z.log2FC.rename('infection'),f[effect]],axis=1,join='inner').dropna()
            correlations.append({'cohort':cohort,'contrast':contrast,'analysis_set':analysis,'sterile_context':effect,
                 'shared_expressed_genes':len(joined),'pearson_r':pearsonr(joined.infection,joined[effect]).statistic,
                 'spearman_rho':spearmanr(joined.infection,joined[effect]).statistic})
    rows = pd.DataFrame(rows)
    primary = rows[rows.target.isin(['Tier_1B','Tier_1A','Core_0.5'])].copy()
    sensitivity = rows[~rows.target.isin(['Tier_1B','Tier_1A'])].copy()
    bh(primary,'fisher_p','fisher_BH_FDR')
    bh(primary,'permutation_two_sided_p','permutation_BH_FDR')
    bh(sensitivity,'fisher_p','fisher_BH_FDR')
    bh(sensitivity,'permutation_two_sided_p','permutation_BH_FDR')
    write(primary,'infection_wound_overlap_summary.tsv')
    write(sensitivity,'overlap_sensitivity_bounds.tsv')
    write(pd.DataFrame(correlations),'infection_wound_continuous_correlations.tsv')
    save('overlap_target_inventory.json',{k:sorted(v) for k,v in targets.items()})


if __name__=='__main__':
    run()
