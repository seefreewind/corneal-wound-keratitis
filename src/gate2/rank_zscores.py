"""Add panel rank z-scores against the finite-population random-rank null."""
import numpy as np
import pandas as pd

from common import OUT, write


def main():
    scores = pd.read_csv(OUT/'human_bulk_deconvolution_scores.tsv',sep='\t')
    coverage = pd.read_csv(OUT/'deconvolution_marker_coverage.tsv',sep='\t')
    for tag,rows in scores.groupby('cohort'):
        n = len(pd.read_csv(OUT/(tag+'_expression.tsv.gz'),sep='\t',usecols=['gene_id']))
        for r in coverage[coverage.cohort==tag].itertuples(index=False):
            m = int(r.n_available)
            sd = np.sqrt((n-m)*(n+1)/(12*m*n*n)) if m>0 else np.nan
            expected = (n+1)/(2*n)
            scores.loc[rows.index,'B_rank_z_'+r.panel] = (rows['B_'+r.panel]-expected)/sd
    write(scores,'human_bulk_deconvolution_scores.tsv')


if __name__=='__main__':
    main()
