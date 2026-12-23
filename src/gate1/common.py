"""Gate 1 isolated configuration and logging."""
import logging
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT/'data/raw/gate1'
OUT = ROOT/'results/gate1'
for path in [RAW,OUT]:
    path.mkdir(parents=True,exist_ok=True)
logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.FileHandler(OUT/'pipeline.log'),logging.StreamHandler()])
LOG = logging.getLogger('gate1')
SEED = 146276
GENES = 'KRT12 KRT6A KRT16 KRT17 S100A8 S100A9 MMP9 CXCL8 CXCL9 CXCL10 CCL20 IL1B IL6 OSM PTPN6 NCF4 ISG15 IFIT1 IRF7 STAT1 FOS JUN KLF4'.split()
STATES = {
    'Basal_Limbal':['KRT14','KRT5','TP63','ITGB4','COL17A1','GPHA2'],
    'Proliferating_TAC':['MKI67','TOP2A','UBE2C','PCNA','BIRC5'],
    'Differentiating_Wing':['KRT12','KRT3','CLDN4','DSP'],
    'Superficial':['MUC16','MUC4','MAL2','IVL','SPRR1A','TJP3'],
}
COMPARTMENTS = {
    'Epithelium':['KRT12','KRT14','KRT5','EPCAM','CDH1'],
    'Stroma':['LUM','KERA','DCN','COL1A1'],
    'Endothelium':['COL8A2','SLC4A11'],
    'Immune':['PTPRC','CD68','ADGRE1','LY6G','S100A8','CD3E'],
}
