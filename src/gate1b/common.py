"""Gate 1B paths and the explicit amended classification contract."""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results/gate1'
AUDIT = ROOT/'data/raw/gate1b'
STATES = {'pan_epithelial':9373,'Basal_Limbal':8671,'Superficial':8521}
TIERS = ['Tier_1B','Tier_1A','Tier_2A','Tier_2B','Tier_3','Tier_4']
LABELS = dict(zip(TIERS,['PAN_SPECIES_ALL_CONTEXT_CORE','INVIVO_MECHANICAL_CONSERVED_CORE',
                       'EXVIVO_HUMAN_DISCORDANT_OR_UNIQUE','PRIMATE_SHARED_NON_MOUSE',
                       'SINGLE_DATASET_RESTRICTED','UNCHANGED_OR_INSUFFICIENT']))
COHORTS = {
    'human':('GSE146276','hsapiens','D1_vs_D0'),
    'macaque':('GSE146276','mfascicularis','D1_vs_D0'),
    'mouse':('GSE146276','mmusculus','D1_vs_D0'),
    'mechanical_macaque_D1':('GSE276184','mfascicularis','D1_vs_D0'),
    'mechanical_macaque_D3':('GSE276184','mfascicularis','D3_vs_D0'),
    'mechanical_mouse':('GSE247392','mmusculus','D1_vs_D0'),
}
SPECIES = {'human':'hsapiens','macaque':'mfascicularis','mouse':'mmusculus'}
MECHANICAL = ['mechanical_macaque_D1','mechanical_macaque_D3','mechanical_mouse']


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()
