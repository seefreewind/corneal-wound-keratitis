"""Verify historical files and freeze the prospective analysis contract."""
import json

from common import MODELS, OUT, ROOT, SEED, save, sha


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    observations = {}
    for name in ['gate0_sha256.json','gate0_5_sha256.json','gate1_sha256.json','gate1_raw_data_sha256.json',
                 'gate1b_sha256.json','gate2_sha256.json','gate2_raw_data_sha256.json']:
        path = ROOT/'manifests'/name
        entries = json.loads(path.read_text())
        bad = [r for r,h in entries.items() if sha(ROOT/r)!=h]
        assert not bad,(name,bad)
        observations[name] = {'manifest_sha256':sha(path),'entries':len(entries),'mismatches':bad}
    save('prior_manifest_verification.json',observations)
    save('analysis_contract.json',{
      'authorization':'Study analysis contract',
      'phase3_authorized':True,'phase4_started':False,'models':MODELS,'seed':SEED,'permutations':10000,
      'overlap_universe':'intersection of each sealed Gate2 tested gene universe with the 9373 expressed strict-threeway Gate1B genes',
      'DEG_threshold':{'FDR_lt':.05,'absolute_log2FC_ge':1.},
      'permutation':'fixed DEG size within shared universe; 10000 hypergeometric draws equivalent to random gene-label permutations; Fisher-pmf-ordered two-sided empirical p plus right-tail p; plus-one correction',
      'multiple_testing':'BH over all main overlap rows; separate BH family for all sensitivity rows; correlations descriptive',
      'wound_score':'signed mean within-sample percentile rank (Up minus Down) / finite-population null SD; available mapped core genes; no group fitting',
      'replication_primary_pair':['gse58291 Combined_Infection_vs_Control trimmed27','gse241715 BacterialFungal_vs_Control all'],
      'replicated_residual':'Model2 FDR<.05 and absFC>=.5 in both cohorts, same direction and no reversal versus each Model0',
      'strict_injury_robust':'replicated residual, cumulative attenuation <=50% in both cohorts, measured in all 6 sterile pan-epithelial contexts in strict9373, abs sterile FC<.5 in all6, no pan_core_613 membership',
      'biomarker_classification':'wound-supported + replicated residual => WOUND_AMPLIFIED_MIXED; else wound-supported or >=50% M0-to-M2 attenuation in both cohorts => HIGH_WOUND_CONFOUNDING; else strict injury robust => INJURY_ROBUST_INFECTION_ENRICHED; otherwise INSUFFICIENT_OR_CONTEXT_DEPENDENT',
      'wound_supported':'strict core membership or absFC>=.5 with all-pair directional consistency in a measured sterile epithelial context; n1 pool effects are descriptive support only',
      'rank_top_overlap':'largest min(abs unadjusted infection FC) in the primary replication pair, among shared significant DEG/core overlaps',
      'rank_residual':'largest min(abs Model2 FC) across the primary replication pair, stable ID breaks ties',
      'limitations':['observational adjustment is not causal decomposition','score derived from the same assay creates part-whole/endogeneity risk',
                     'collinearity VIF>5 or abs correlation>.85 flagged without suppressing results','no calibrated structural covariates in primary models',
                     'animal independence and feline normalization caveats remain locked','insufficient evidence is retained explicitly rather than forcing one of three biological labels']})
    print('Prior files verified; prospective Gate3 contract recorded',flush=True)


if __name__=='__main__':
    main()
