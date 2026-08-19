from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from config import PROJECT_ROOT, TABLE_DIR
from descriptors import _rdkit
from utils import ensure_dirs


LIGAND_DIR = PROJECT_ROOT / "docking" / "ligands"
PROTEIN_DIR = PROJECT_ROOT / "docking" / "proteins"
DOCKING_RESULT_DIR = PROJECT_ROOT / "docking" / "results"
RANKED_CANDIDATES = TABLE_DIR / "ranked_cns_candidates.csv"

TARGETS = [
    {
        "target": "acetylcholinesterase",
        "gene": "ACHE",
        "disease_context": "Alzheimer disease / cholinergic neurotransmission",
        "pdb_id": "4EY7",
        "co_crystal_ligand": "donepezil",
        "why": "Human AChE structure with donepezil; useful for CNS cognition-oriented examples.",
    },
    {
        "target": "monoamine oxidase B",
        "gene": "MAOB",
        "disease_context": "Parkinson disease / neurodegeneration",
        "pdb_id": "2V5Z",
        "co_crystal_ligand": "safinamide",
        "why": "Human MAO-B structure with safinamide; common CNS docking benchmark.",
    },
]


def mol_from_smiles(smiles: str, seed: int):
    Chem, *_ = _rdkit()
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        status = AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
    if status != 0:
        return None
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    return mol


def export_top_ligands(n_ligands: int) -> pd.DataFrame:
    ensure_dirs(LIGAND_DIR, DOCKING_RESULT_DIR, TABLE_DIR)
    ranked = pd.read_csv(RANKED_CANDIDATES).head(n_ligands).copy()
    rows = []
    Chem, *_ = _rdkit()
    for idx, row in ranked.iterrows():
        ligand_id = f"candidate_{idx + 1:03d}"
        sdf_path = LIGAND_DIR / f"{ligand_id}.sdf"
        pdbqt_path = LIGAND_DIR / f"{ligand_id}.pdbqt"
        mol = mol_from_smiles(row["Drug"], seed=idx + 100)
        if mol is None:
            continue
        mol.SetProp("_Name", ligand_id)
        mol.SetProp("SMILES", row["Drug"])
        mol.SetProp("BBB_probability", str(row["bbb_probability"]))
        mol.SetProp("rank_score", str(row["rank_score"]))
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(mol)
        writer.close()
        rows.append(
            {
                "ligand_id": ligand_id,
                "smiles": row["Drug"],
                "bbb_probability": row["bbb_probability"],
                "rank_score": row["rank_score"],
                "sdf_path": str(sdf_path.relative_to(PROJECT_ROOT)),
                "pdbqt_path_after_prepare": str(pdbqt_path.relative_to(PROJECT_ROOT)),
            }
        )
    out = pd.DataFrame(rows)
    out.to_csv(TABLE_DIR / "docking_ligand_manifest.csv", index=False)
    return out


def write_target_table() -> pd.DataFrame:
    ensure_dirs(TABLE_DIR)
    targets = pd.DataFrame(TARGETS)
    targets.to_csv(TABLE_DIR / "recommended_cns_docking_targets.csv", index=False)
    return targets


def write_vina_commands(ligands: pd.DataFrame, target_pdb_id: str) -> pd.DataFrame:
    rows = []
    receptor = PROTEIN_DIR / f"{target_pdb_id}.pdbqt"
    for _, row in ligands.iterrows():
        ligand_id = row["ligand_id"]
        ligand_pdbqt = Path(row["pdbqt_path_after_prepare"])
        out_pdbqt = DOCKING_RESULT_DIR / f"{ligand_id}_{target_pdb_id}_out.pdbqt"
        log_path = DOCKING_RESULT_DIR / f"{ligand_id}_{target_pdb_id}_vina.log"
        command = (
            f"vina --receptor {receptor.relative_to(PROJECT_ROOT)} "
            f"--ligand {ligand_pdbqt} "
            "--center_x 0 --center_y 0 --center_z 0 "
            "--size_x 20 --size_y 20 --size_z 20 "
            f"--out {out_pdbqt.relative_to(PROJECT_ROOT)} "
            f"--log {log_path.relative_to(PROJECT_ROOT)}"
        )
        rows.append(
            {
                "target_pdb_id": target_pdb_id,
                "ligand_id": ligand_id,
                "vina_command_template": command,
                "note": "Replace center/size values after defining the binding pocket from the co-crystal ligand.",
            }
        )
    commands = pd.DataFrame(rows)
    commands.to_csv(TABLE_DIR / "docking_vina_command_templates.csv", index=False)
    return commands


def write_runbook(n_ligands: int, target_pdb_id: str) -> None:
    runbook = PROJECT_ROOT / "docking" / "DOCKING_RUNBOOK.md"
    runbook.write_text(
        f"""# Docking Extension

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

Current command templates use `{target_pdb_id}`. You can switch targets with:

```bash
python src/docking.py --target-pdb-id 4EY7
python src/docking.py --target-pdb-id 2V5Z
```

## Generated Files

The script exports the top {n_ligands} ranked CNS candidates as 3D SDF files:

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

1. Download the target structure from RCSB PDB.
2. Remove crystallographic waters unless biologically required.
3. Keep important cofactors if needed, for example FAD for MAO-B.
4. Remove the co-crystal ligand after using it to define the binding pocket.
5. Add hydrogens and charges.
6. Save the receptor as:

```text
docking/proteins/{target_pdb_id}.pdbqt
```

## Ligand Preparation

Convert each generated SDF ligand into PDBQT. Example with Open Babel:

```bash
obabel docking/ligands/candidate_001.sdf \\
  -O docking/ligands/candidate_001.pdbqt \\
  --partialcharge gasteiger
```

## AutoDock Vina

Use the co-crystal ligand coordinates to set the box center. The generated command table uses placeholder coordinates:

```bash
vina --receptor docking/proteins/{target_pdb_id}.pdbqt \\
     --ligand docking/ligands/candidate_001.pdbqt \\
     --center_x 0 --center_y 0 --center_z 0 \\
     --size_x 20 --size_y 20 --size_z 20 \\
     --out docking/results/candidate_001_{target_pdb_id}_out.pdbqt \\
     --log docking/results/candidate_001_{target_pdb_id}_vina.log
```

After docking, merge Vina scores with:

```text
results/tables/ranked_cns_candidates.csv
```

Final portfolio story:

```text
BBB ML prediction -> CNS filter -> top candidate ranking -> target-specific docking
```
""",
        encoding="utf-8",
    )
    print(f"Wrote {runbook}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--top-n", type=int, default=20, help="Number of ranked CNS candidates to export as SDF ligands.")
    parser.add_argument("--target-pdb-id", default="4EY7", help="Target PDB ID used in Vina command templates.")
    args = parser.parse_args()

    ligands = export_top_ligands(args.top_n)
    write_target_table()
    write_vina_commands(ligands, args.target_pdb_id)
    write_runbook(len(ligands), args.target_pdb_id)
    print(f"Exported {len(ligands)} docking-ready SDF ligands")


if __name__ == "__main__":
    main()
