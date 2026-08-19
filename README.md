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

The intended full-data workflow uses public ADMET datasets from Therapeutics Data Commons. For the main BBB endpoint, the loader also includes a robust fallback to the canonical MoleculeNet/DeepChem BBBP CSV if the TDC Dataverse mirror is unavailable.

| Endpoint | TDC dataset | Task | Purpose |
|---|---|---|---|
| BBB | `BBB_Martins` / MoleculeNet `BBBP` fallback | classification | blood-brain barrier permeability |
| CYP2D6 | `CYP2D6_Veith` | classification | metabolism liability |
| CYP3A4 | `CYP3A4_Veith` | classification | metabolism liability |
| DILI | `DILI` | classification | liver toxicity |
| hERG | `hERG` | classification | cardiotoxicity liability |
| Solubility | `Solubility_AqSolDB` | regression | aqueous solubility |

`BBB_Martins` and MoleculeNet `BBBP` describe the same Martins et al. BBB penetration task: binary labels from SMILES for penetration/non-penetration. The repository also includes a tiny bundled BBB smoke-test mode so the code can be verified without downloading datasets.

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

## Current BBBP Results

The real-data run used MoleculeNet/DeepChem `BBBP.csv` after the TDC Dataverse mirror returned an HTML/error response for `BBB_Martins`.

Dataset:

| Endpoint | Dataset | Compounds |
|---|---|---:|
| BBB permeability | MoleculeNet/DeepChem `BBBP` | 1,975 |

Cross-validation benchmark:

| Model | ROC-AUC | PR-AUC | Balanced Accuracy | F1 |
|---|---:|---:|---:|---:|
| Extra trees | 0.931 | 0.974 | 0.835 | 0.936 |
| Random forest | 0.925 | 0.972 | 0.840 | 0.924 |
| Logistic regression | 0.861 | 0.935 | 0.787 | 0.897 |

Held-out test performance for the selected model:

| Model | Accuracy | Balanced Accuracy | F1 | ROC-AUC | PR-AUC | Test Compounds |
|---|---:|---:|---:|---:|---:|---:|
| Extra trees | 0.896 | 0.820 | 0.934 | 0.924 | 0.971 | 395 |

![BBB model benchmark](docs/figures/bbb_model_benchmark.png)

![BBB confusion matrix](docs/figures/bbb_confusion_matrix.png)

![BBB feature importance](docs/figures/bbb_feature_importance.png)

The SHAP/feature-importance output highlights structural fingerprints together with interpretable physicochemical properties such as hydrogen bond donors and acceptors, which are biologically relevant for passive BBB penetration.

The CNS filter identified 1,238 candidate-like molecules from the BBBP compound set using BBB probability plus CNS medicinal chemistry rules. Ranked candidates are available here:

[docs/tables/ranked_cns_candidates.csv](docs/tables/ranked_cns_candidates.csv)

## Smoke Test

The smoke test successfully runs:

```text
preprocess.py --demo
build_descriptors.py
train_models.py
multitask_model.py
cns_filter.py
ranking.py
docking.py
```

Example smoke-test BBB benchmark:

| Model | ROC-AUC | Balanced Accuracy | F1 |
|---|---:|---:|---:|
| Random forest | 0.889 | 0.681 | 0.778 |
| Extra trees | 0.750 | 0.847 | 0.849 |
| Logistic regression | 0.731 | 0.597 | 0.586 |

These numbers are only a code validation check. Use the BBBP results above as the current project benchmark.

## Optional Docking

Docking is included as a target-specific extension after BBB prediction and CNS ranking. It does not prove BBB permeability; it asks whether the top BBB-permeable/CNS-like candidates may fit a selected CNS protein pocket.

Recommended CNS targets:

| Target | Gene | PDB | Co-crystal ligand | Context |
|---|---|---|---|---|
| Acetylcholinesterase | `ACHE` | `4EY7` | donepezil | Alzheimer/cholinergic signaling |
| Monoamine oxidase B | `MAOB` | `2V5Z` | safinamide | Parkinson/neurodegeneration |

Generate docking inputs:

```bash
bash workflows/prepare_docking_inputs.sh
```

This exports 3D SDF ligands for the top-ranked compounds:

[docs/tables/docking_ligand_manifest.csv](docs/tables/docking_ligand_manifest.csv)

It also creates target and AutoDock Vina command templates:

[docs/tables/recommended_cns_docking_targets.csv](docs/tables/recommended_cns_docking_targets.csv)

[docs/tables/docking_vina_command_templates.csv](docs/tables/docking_vina_command_templates.csv)

Run AChE docking:

```bash
bash workflows/run_ache_docking.sh
```

Current AChE docking results against `4EY7` used a grid centered on the donepezil co-crystal ligand (`E20`, chain A):

```text
center_x = -14.108
center_y = -43.833
center_z =  27.670
box size = 24 x 24 x 24 Angstrom
```

Top docking scores:

| Ligand | Best Vina affinity |
|---|---:|
| `candidate_020` | -11.100 kcal/mol |
| `candidate_018` | -10.660 kcal/mol |
| `candidate_011` | -10.610 kcal/mol |
| `candidate_009` | -10.520 kcal/mol |
| `candidate_006` | -10.470 kcal/mol |

Full docking score table:

[docs/tables/vina_docking_scores.csv](docs/tables/vina_docking_scores.csv)

Detailed docking instructions are written here:

[docking/DOCKING_RUNBOOK.md](docking/DOCKING_RUNBOOK.md)

The generated `docking/results/` pose and log files are treated as local analysis outputs. The GitHub-facing score table is saved under `docs/tables/`.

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
- MoleculeNet/DeepChem BBBP CSV: https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv
- RDKit: https://www.rdkit.org/
- scikit-learn: https://scikit-learn.org/
- SHAP: https://shap.readthedocs.io/
- AutoDock Vina: https://vina.scripps.edu/

This project is for research and education only. It is not intended to recommend compounds for clinical use.
