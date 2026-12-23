"""Reconcile final mapping annotations before processing scientific contrasts."""
import json

import anndata as ad
import numpy as np
import pandas as pd

from common import COMPARTMENTS, OUT, ROOT
from ingest import symbol_map


def main():
    triples = pd.read_csv(ROOT/'results/gate0/ortholog_threeway.tsv',sep='\t')
    inventory = json.loads((OUT/'download_inventory.json').read_text())
    groups = {}
    for row in inventory:
        if row['accession'].startswith('GSM'):
            groups[row['accession']] = row['GSE']
    groups.update({'GSM7888506':'GSE247392','GSM7888507':'GSE247392'})
    cached = {}
    refreshed = set()
    orientation = []
    compartment_markers,compartment_composition = [],[]
    official_core = pd.read_csv(ROOT/'results/gate0/gsm_audit_GSE146276.tsv',sep='\t').set_index('GSM')
    for library,gse in sorted(groups.items()):
        source = OUT/f'{library}_counts.h5ad'
        obj = ad.read_h5ad(source,backed='r')
        species = str(obj.obs.species.iloc[0])
        condition = str(obj.obs.condition.iloc[0])
        if gse=='GSE146276':
            expected_condition = 'D1' if '24 hours' in str(official_core.loc[library,'characteristics_ch1']) else 'D0'
        elif gse=='GSE276184':
            filename = next(r['filename'] for r in inventory if r['accession']==library and r['filename'].endswith('matrix.mtx.gz'))
            expected_condition = 'D'+filename.split('_')[1][0]
        else:
            expected_condition = 'D0' if library=='GSM7888506' else 'D1'
        sample = obj.X[:min(100,obj.n_obs)]
        values = sample.data if hasattr(sample,'data') else np.asarray(sample).ravel()
        integer_counts = bool(np.isfinite(values).all() and (values>=0).all() and (values==np.floor(values)).all())
        assert condition==expected_condition and integer_counts and obj.obs_names.is_unique
        assert len(obj.var.native_feature)==obj.n_vars and 'barcode' in obj.obs
        orientation.append({'library':library,'dataset':gse,'species':species,'condition':condition,
                            'official_expected_condition':expected_condition,'obs_cells':obj.n_obs,'var_native_features':obj.n_vars,
                            'unique_cell_ids':obj.obs_names.is_unique,'sampled_nonnegative_integer_counts':integer_counts,
                            'orientation':'obs=cells;var=native_features','label_check':'PASS'})
        key = (gse,species)
        if key not in cached:
            frame = symbol_map(obj.var.native_feature.astype(str).tolist(),species,gse,gse=='GSE247392')
            ids = dict(zip(triples[species],triples.hsapiens))
            frame['strict_threeway_human_id'] = frame.ensembl_id.map(ids).fillna('')
            frame['strict_threeway_retained'] = frame.strict_threeway_human_id.ne('')
            frame.to_csv(OUT/f'{gse}_{species}_feature_audit.tsv',sep='\t',index=False)
            if key==('GSE146276','mfascicularis'):
                frame.to_csv(OUT/'macaque_symbol_mapping_audit.tsv',sep='\t',index=False)
            if gse=='GSE247392':
                frame.to_csv(OUT/'gse247392_symbol_audit.tsv',sep='\t',index=False)
            cached[key] = frame
        frame = cached[key]
        original_id = dict(zip(obj.var_names,obj.var.ensembl_id.astype(str)))
        final_id = dict(zip(['f'+str(i) for i in frame.feature_index],frame.ensembl_id))
        obj.file.close()
        # Update QC/annotated var mappings without changing native counts or cell assignments.
        paths = [OUT/f'{library}_qc.h5ad',OUT/f'{gse}_{species}_annotated.h5ad',OUT/f'{gse}_{species}_epithelium.h5ad']
        for path in paths:
            if not path.exists() or path in refreshed:
                continue
            data = ad.read_h5ad(path)
            identifiers = [final_id.get(i,'') for i in data.var_names]
            mapping_changed = data.var.ensembl_id.astype(str).tolist()!=identifiers
            data.var['ensembl_id'] = identifiers
            if path.name.endswith('_annotated.h5ad'):
                for lib in data.obs.library.unique():
                    mask = data.obs.library==lib
                    for compartment in list(COMPARTMENTS)+['Unresolved']:
                        n = int((mask & data.obs.compartment.eq(compartment)).sum())
                        compartment_composition.append({'dataset':gse,'species':species,'library':lib,'compartment':compartment,
                                                        'cells':n,'post_qc_cells':int(mask.sum()),'proportion':n/int(mask.sum())})
                for cluster in data.obs.leiden.unique():
                    mask = (data.obs.leiden==cluster).to_numpy()
                    for panel,genes in COMPARTMENTS.items():
                        for gene in genes:
                            ids = np.flatnonzero(data.var.symbol_upper.to_numpy()==gene)
                            values = np.asarray(data.X[mask][:,ids].sum(axis=1)).ravel() if len(ids) else np.zeros(int(mask.sum()))
                            compartment_markers.append({'dataset':gse,'species':species,'cluster':cluster,'panel':panel,'gene':gene,
                                                        'native_feature_present':bool(len(ids)),'mean_log1p_cp10k':float(values.mean()),
                                                        'pct_expressed':float((values>0).mean()),'cells':int(mask.sum())})
            if mapping_changed:
                data.write_h5ad(path,compression='gzip')
            refreshed.add(path)
        assert all(v==final_id.get(k,'') or v=='' or final_id.get(k,'')=='' for k,v in original_id.items())
    pd.DataFrame(orientation).to_csv(OUT/'label_orientation_audit.tsv',sep='\t',index=False)
    pd.DataFrame(compartment_markers).to_csv(OUT/'compartment_marker_validation.tsv',sep='\t',index=False)
    pd.DataFrame(compartment_composition).to_csv(OUT/'cell_compartment_proportions.tsv',sep='\t',index=False)


if __name__=='__main__':
    main()
