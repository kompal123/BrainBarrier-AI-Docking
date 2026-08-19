# Docking Extension

This project predicts BBB permeability and ranks CNS-like compounds from molecular structure. Docking is the optional structure-based stage after ranking.

## What Docking Adds

Docking does **not** prove BBB permeability. The ML model handles BBB prediction. Docking asks a different question:

```text
Among compounds predicted to be BBB-permeable and CNS-like,
which ones may bind a selected CNS target pocket?
```

## Recommended CNS Targets

| Target | Gene | PDB | Co-crystal ligand | Use case |
|---|---|---|---|---|
| Acetylcholinesterase | ACHE | 4EY7 | donepezil | Alzheimer/cholinergic target example |
| Monoamine oxidase B | MAOB | 2V5Z | safinamide | Parkinson/neurodegeneration target example |

Current command templates use `4EY7`. You can switch targets with:

```bash
python src/docking.py --target-pdb-id 4EY7
python src/docking.py --target-pdb-id 2V5Z
```

## Generated Files

The script exports the top 20 ranked CNS candidates as 3D SDF files:

```text
docking/ligands/candidate_001.sdf
docking/ligands/candidate_002.sdf
...
```

It also writes:

```text
results/tables/docking_ligand_manifest.csv
results/tables/recommended_cns_docking_targets.csv
results/tables/docking_vina_command_templates.csv
```

## Manual Protein Preparation

The reproducible setup script prepares a first-pass `4EY7` receptor and converts ligands:

```bash
bash workflows/prepare_docking_inputs.sh
```

Under the hood, it downloads `4EY7` from RCSB PDB, keeps chain A protein atoms, uses donepezil (`E20`) to define the grid center, and converts the receptor/ligands to PDBQT with Open Babel.

For a publication-grade docking protocol, inspect and refine receptor preparation manually:

1. Download the target structure from RCSB PDB.
2. Remove crystallographic waters unless biologically required.
3. Keep important cofactors if needed, for example FAD for MAO-B.
4. Remove the co-crystal ligand after using it to define the binding pocket.
5. Add hydrogens and charges.
6. Save the receptor as:

```text
docking/proteins/4EY7.pdbqt
```

## Ligand Preparation

Convert each generated SDF ligand into PDBQT. Example with Open Babel:

```bash
obabel docking/ligands/candidate_001.sdf \
  -O docking/ligands/candidate_001.pdbqt \
  --partialcharge gasteiger
```

## AutoDock Vina

For `4EY7`, the default grid is centered on the donepezil co-crystal ligand (`E20`, chain A):

```bash
vina --receptor docking/proteins/4EY7.pdbqt \
     --ligand docking/ligands/candidate_001.pdbqt \
     --center_x -14.108 --center_y -43.833 --center_z 27.670 \
     --size_x 24 --size_y 24 --size_z 24 \
     --exhaustiveness 8 --num_modes 5 \
     --out docking/results/candidate_001_4EY7_out.pdbqt
```

Run all prepared ligand PDBQT files with:

```bash
bash workflows/run_ache_docking.sh
```

After docking, merge Vina scores with:

```text
results/tables/ranked_cns_candidates.csv
results/tables/vina_docking_scores.csv
```

Final portfolio story:

```text
BBB ML prediction -> CNS filter -> top candidate ranking -> target-specific docking
```
