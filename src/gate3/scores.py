"""Signed held-fixed wound signatures and within-contrast collinearity audits."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from common import G2, MODELS, core_sets, read, save, wound, write


def run():
    f = wound()
    sets = core_sets()
    data,coverage = [],[]
    for tag in ['gse58291','gse241715']:
        matrix = read(tag+'_expression.tsv.gz',G2).set_index('gene_id')
        ranks = pd.DataFrame(rankdata(matrix.to_numpy(),axis=0)/len(matrix),index=matrix.index,columns=matrix.columns)
        meta = read(tag+'_samples.tsv',G2).set_index('sample')
        g2 = read('human_bulk_deconvolution_scores.tsv',G2)
        result = g2[g2.cohort==tag].set_index('sample')[['B_Neutrophil_Myeloid','B_Tcell_Lymphoid','B_Epithelium','B_Stroma']].reindex(matrix.columns)
        for label,s in [('Core613',sets['Core_0.5']),('Tier1B',sets['Tier_1B']),('Tier1A',sets['Tier_1A'])]:
            present = sorted(s&set(matrix.index))
            up = [g for g in present if f.loc[g,'program_direction']==1]
            down = [g for g in present if f.loc[g,'program_direction']==-1]
            assert up and down
            raw = ranks.loc[up].mean(axis=0)-ranks.loc[down].mean(axis=0)
            # Finite-population variance for signed zero-sum rank weights.
            sd = np.sqrt((len(matrix)+1)/(12*len(matrix))*(1/len(up)+1/len(down)))
            result['WoundScore_'+label] = raw/sd
            result['WoundRankDifference_'+label] = raw
            coverage.append({'cohort':tag,'signature':label,'global_signature_n':len(s),'available_n':len(present),
                             'up_n':len(up),'down_n':len(down),'rank_universe_n':len(matrix),'null_SD':sd})
        result['group'] = meta.reindex(result.index).group
        result['excluded_from_primary'] = meta.reindex(result.index)['exclude'] if 'exclude' in meta else False
        result['cohort'] = tag
        data.append(result.reset_index(names='sample'))
    scores = pd.concat(data,ignore_index=True)
    write(scores,'sample_wound_scores.tsv')
    write(pd.DataFrame(coverage),'wound_score_gene_coverage.tsv')
    audits,designs = [],[]
    for tag in ['gse58291','gse241715']:
        specs = read(tag+'_contrasts.tsv',G2)
        specs = specs[specs.contrast!='Bacterial_vs_Fungal']
        for c in specs.itertuples(index=False):
            meta = scores[scores.cohort==tag].copy()
            pos,neg = c.positive.split(';'),c.negative.split(';')
            meta = meta[meta.group.isin(pos+neg)]
            if c.analysis_set=='trimmed27':
                meta = meta[~meta.excluded_from_primary]
            meta['Infection_Group'] = meta.group.isin(pos).astype(float)
            for model,covs in MODELS.items():
                labels = ['Infection_Group']+covs
                x = meta[labels].astype(float)
                x = (x-x.mean())/x.std(ddof=0)
                assert np.isfinite(x).all().all()
                rank = np.linalg.matrix_rank(np.column_stack([np.ones(len(x)),x]))
                condition = np.linalg.cond(np.column_stack([np.ones(len(x)),x]))
                for label in labels:
                    other = x.drop(columns=label)
                    if len(other.columns):
                        design = np.column_stack([np.ones(len(x)),other])
                        residual = x[label]-design@np.linalg.lstsq(design,x[label],rcond=None)[0]
                        r2 = 1-np.sum(residual**2)/np.sum(x[label]**2)
                        vif = 1/(1-r2) if r2<1-1e-12 else np.inf
                    else:
                        vif = 1.
                    audits.append({'cohort':tag,'contrast':c.contrast,'analysis_set':c.analysis_set,'model':model,
                       'audit_type':'VIF','variable_1':label,'variable_2':'ALL_OTHER_PREDICTORS','value':vif,
                       'flag':vif>5,'n_samples':len(x),'design_rank':rank,'design_columns':len(labels)+1,'condition_number':condition})
                for i,a in enumerate(labels):
                    for b in labels[i+1:]:
                        r = x[a].corr(x[b])
                        audits.append({'cohort':tag,'contrast':c.contrast,'analysis_set':c.analysis_set,'model':model,
                           'audit_type':'CORRELATION','variable_1':a,'variable_2':b,'value':r,'flag':abs(r)>.85,
                           'n_samples':len(x),'design_rank':rank,'design_columns':len(labels)+1,'condition_number':condition})
                for sample,row in meta.iterrows():
                    d = {'cohort':tag,'contrast':c.contrast,'analysis_set':c.analysis_set,'model':model,'sample':row['sample'],
                         'Intercept':1.,'Infection_Group':row.Infection_Group}
                    d.update({k:float(x.loc[sample,k]) for k in covs})
                    designs.append(d)
    write(pd.DataFrame(audits),'model_collinearity_audit.tsv')
    write(pd.DataFrame(designs),'model_design_matrices.tsv.gz')
    save('model_covariate_contract.json',{'models':MODELS,'primary_covariates_are_uncalibrated_rank_proxies':True,
          'structural_covariates_only_in':'Model2_sens','group_effect':'binary requested contrast, separate two-group fits matching Gate2',
          'covariate_scaling':'centered and population-SD-scaled within each contrast; Group stays 0/1 for limma',
          'interpretation':'conditional expression association; no causal decomposition; WoundScore includes tested core genes'})


if __name__=='__main__':
    run()
