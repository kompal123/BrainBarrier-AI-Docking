from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
RESULTS_DIR = PROJECT_ROOT / "results"
FIGURE_DIR = RESULTS_DIR / "figures"
TABLE_DIR = RESULTS_DIR / "tables"
MODEL_DIR = PROJECT_ROOT / "models"
RANDOM_STATE = 42

ADMET_DATASETS = {
    "BBB": {"folder": "BBB", "tdc_module": "ADME", "name": "BBB_Martins", "task": "classification"},
    "CYP2D6": {"folder": "CYP", "tdc_module": "ADME", "name": "CYP2D6_Veith", "task": "classification"},
    "CYP3A4": {"folder": "CYP", "tdc_module": "ADME", "name": "CYP3A4_Veith", "task": "classification"},
    "DILI": {"folder": "DILI", "tdc_module": "Tox", "name": "DILI", "task": "classification"},
    "hERG": {"folder": "hERG", "tdc_module": "Tox", "name": "hERG", "task": "classification"},
    "solubility": {"folder": "solubility", "tdc_module": "ADME", "name": "Solubility_AqSolDB", "task": "regression"},
}
