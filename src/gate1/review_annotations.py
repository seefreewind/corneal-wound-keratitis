"""Apply marker-review lineage guards to existing clusters without changing counts."""
import gc
import json

import anndata as ad
import numpy as np

from common import LOG, OUT
from process import label_clusters
from run_remaining import finish_after_annotation


def main():
    audit = []
    for path in sorted(OUT.glob('*_annotated.h5ad')):
        if path.name.startswith('._'):
            continue
        obj = ad.read_h5ad(path)
        gse,species = str(obj.obs.dataset.iloc[0]),str(obj.obs.species.iloc[0])
        before_comp,before_state = obj.obs.compartment.astype(str).to_numpy(),obj.obs.state.astype(str).to_numpy()
        epi_mask,n_epi = label_clusters(obj,gse,species)
        changed_comp = int((before_comp!=obj.obs.compartment.astype(str).to_numpy()).sum())
        changed_state = int((before_state!=obj.obs.state.astype(str).to_numpy()).sum())
        audit.append({'dataset':gse,'species':species,'changed_compartment_cells':changed_comp,'changed_state_cells':changed_state,
                      'final_epithelial_cells':n_epi,'final_compartments':obj.obs.compartment.value_counts().to_dict()})
        assert np.equal(obj.layers['counts'].data,np.floor(obj.layers['counts'].data)).all()
        obj.obs.to_csv(OUT/f'{gse}_{species}_cell_annotations.tsv.gz',sep='\t')
        if changed_comp or changed_state:
            obj.write_h5ad(path,compression='gzip')
            obj[epi_mask].write_h5ad(OUT/f'{gse}_{species}_epithelium.h5ad',compression='gzip')
        LOG.info('Marker-reviewed %s %s: %d compartment changes; %d epithelial cells',gse,species,changed_comp,n_epi)
        del obj
        gc.collect()
    (OUT/'annotation_rule_revision.json').write_text(json.dumps({
        'basis':'Compartment-marker audit found keratin-rich mixed/ambient signals in coherent leukocyte clusters; reviewed before wound effect directions were examined',
        'immune_guard':'PTPRC detection>=0.25 and (CD3E>=0.10 or CD68>=0.25 or ADGRE1>=0.15 or LY6G>=0.10)',
        'endothelial_guard':'SLC4A11 and COL8A2 detection each>=0.25',
        'limits':'Operational marker-based mixed-lineage assignments; no ambient-RNA correction or claim of pure immune populations',
        'groups':audit},indent=2))
    finish_after_annotation()


if __name__=='__main__':
    main()
