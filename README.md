# CNS Drug Discovery: BBB Permeability And ADMET Ranking

Machine learning pipeline for predicting whether small molecules can cross the blood-brain barrier, then prioritizing CNS-like candidates using ADMET endpoints and medicinal chemistry filters.

## Objective

Develop a classification model that predicts BBB permeability from molecular structure:

```text
SMILES
-> RDKit descriptors + Morgan fingerprints
-> BBB permeability classifier
-> SHAP/feature interpretation
-> CNS drug-likeness filter
-> ADMET endpoint models
-> ranked CNS candidate list
-> optional docking stage
```

## Datasets

The intended full-data workflow uses public datasets from Therapeutics Data Commons:

| Endpoint | TDC dataset | Task | Purpose |
|---|---|---|---|
| BBB | `BBB_Martins` | classification | blood-brain barrier permeability |
| CYP2D6 | `CYP2D6_Veith` | classification | metabolism liability |
| CYP3A4 | `CYP3A4_Veith` | classification | metabolism liability |
| DILI | `DILI` | classification | liver toxicity |
| hERG | `hERG` | classification | cardiotoxicity liability |
| Solubility | `Solubility_AqSolDB` | regression | aqueous solubility |

The repository also includes a tiny bundled BBB smoke-test mode so the code can be verified without downloading datasets.

## Project Structure

```text
CNS_Drug_Discovery/
├── data/
│   ├── BBB/
│   ├── CYP/
│   ├── DILI/
│   ├── hERG/
│   └── solubility/
├── src/
│   ├── preprocess.py
│   ├── descriptors.py
│   ├── build_descriptors.py
│   ├── train_models.py
│   ├── multitask_model.py
│   ├── cns_filter.py
│   ├── docking.py
│   └── ranking.py
├── docking/
│   ├── proteins/
│   ├── ligands/
│   └── results/
├── notebooks/
├── results/
├── requirements.txt
└── README.md
```

## Features

The descriptor stage calculates:

- molecular weight
- logP
- TPSA
- hydrogen bond donors/acceptors
- rotatable bonds
- aromatic rings
- heavy atoms
- fraction Csp3
- ring count
- Morgan fingerprints

## Models

The BBB classifier benchmarks:

- logistic regression
- random forest
- extra trees

Main metrics:

- ROC-AUC
- PR-AUC
- balanced accuracy
- F1 score

## CNS Filter

The CNS filter combines ML-predicted BBB probability with medicinal chemistry rules:

```text
150 <= molecular weight <= 450
1 <= logP <= 5
TPSA <= 90
HBD <= 3
HBA <= 7
rotatable bonds <= 8
```

The ranking stage produces:

[docs/tables/ranked_cns_candidates.csv](docs/tables/ranked_cns_candidates.csv)

## Run Full TDC Pipeline

Create the environment:

```bash
conda env create -f environment.yml
conda activate cns-drug-discovery
```

Run:

```bash
bash workflows/run_pipeline.sh
```

## Run Smoke Test

If you only want to verify that the code works:

```bash
conda activate cns-drug-discovery
bash workflows/run_demo_smoke_test.sh
```

The smoke test runs on a tiny bundled BBB example set and is not intended as the scientific benchmark.

## Current Validation

The local smoke test successfully ran:

```text
preprocess.py --demo
build_descriptors.py
train_models.py
multitask_model.py
cns_filter.py
ranking.py
docking.py
```

Smoke-test BBB benchmark:

| Model | ROC-AUC | Balanced Accuracy | F1 |
|---|---:|---:|---:|
| Random forest | 0.889 | 0.681 | 0.778 |
| Extra trees | 0.750 | 0.847 | 0.849 |
| Logistic regression | 0.731 | 0.597 | 0.586 |

![BBB model benchmark](docs/figures/bbb_model_benchmark.png)

![BBB confusion matrix](docs/figures/bbb_confusion_matrix.png)

![BBB feature importance](docs/figures/bbb_feature_importance.png)

These numbers are only a code validation check. The full project result should be reported after running `BBB_Martins`.

## Optional Docking

`src/docking.py` writes:

[docking/DOCKING_RUNBOOK.md](docking/DOCKING_RUNBOOK.md)

Docking is optional because BBB permeability and ADMET ranking are ligand-property tasks. A future extension can dock top-ranked CNS candidates against a CNS target protein using AutoDock Vina.

## Portfolio Story

This project shows:

- public ADMET dataset ingestion
- cheminformatics descriptor engineering
- BBB permeability prediction
- model interpretation
- CNS medicinal chemistry filtering
- multitask ADMET endpoint screening
- ranked candidate prioritization
- optional structure-based docking extension

## References

- Therapeutics Data Commons: https://tdcommons.ai/
- TDC BBB_Martins dataset: https://tdcommons.ai/single_pred_tasks/adme/#bbb-martins
- RDKit: https://www.rdkit.org/
- scikit-learn: https://scikit-learn.org/
- SHAP: https://shap.readthedocs.io/
- AutoDock Vina: https://vina.scripps.edu/

This project is for research and education only. It is not intended to recommend compounds for clinical use.
