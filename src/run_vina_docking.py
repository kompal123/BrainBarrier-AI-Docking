from __future__ import annotations

import argparse
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd

from config import PROJECT_ROOT, TABLE_DIR
from utils import ensure_dirs


LIGAND_DIR = PROJECT_ROOT / "docking" / "ligands"
PROTEIN_DIR = PROJECT_ROOT / "docking" / "proteins"
DOCKING_RESULT_DIR = PROJECT_ROOT / "docking" / "results"


def parse_best_affinity(stdout: str) -> float | None:
    for line in stdout.splitlines():
        match = re.match(r"\s*1\s+(-?\d+(?:\.\d+)?)\s+", line)
        if match:
            return float(match.group(1))
    return None


def run_vina(
    ligand_path: Path,
    receptor_path: Path,
    center: tuple[float, float, float],
    size: tuple[float, float, float],
    exhaustiveness: int,
    num_modes: int,
    vina_bin: str,
) -> dict[str, object]:
    ligand_id = ligand_path.stem
    out_path = DOCKING_RESULT_DIR / f"{ligand_id}_{receptor_path.stem}_out.pdbqt"
    log_path = DOCKING_RESULT_DIR / f"{ligand_id}_{receptor_path.stem}_vina.log"
    command = [
        vina_bin,
        "--receptor",
        str(receptor_path),
        "--ligand",
        str(ligand_path),
        "--center_x",
        str(center[0]),
        "--center_y",
        str(center[1]),
        "--center_z",
        str(center[2]),
        "--size_x",
        str(size[0]),
        "--size_y",
        str(size[1]),
        "--size_z",
        str(size[2]),
        "--exhaustiveness",
        str(exhaustiveness),
        "--num_modes",
        str(num_modes),
        "--out",
        str(out_path),
    ]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    log_path.write_text(result.stdout + "\n" + result.stderr, encoding="utf-8")
    return {
        "ligand_id": ligand_id,
        "receptor": str(receptor_path.relative_to(PROJECT_ROOT)),
        "ligand": str(ligand_path.relative_to(PROJECT_ROOT)),
        "best_affinity_kcal_mol": parse_best_affinity(result.stdout),
        "returncode": result.returncode,
        "out_pdbqt": str(out_path.relative_to(PROJECT_ROOT)),
        "log_path": str(log_path.relative_to(PROJECT_ROOT)),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", default=str(PROTEIN_DIR / "4EY7.pdbqt"))
    parser.add_argument("--center-x", type=float, default=-14.108)
    parser.add_argument("--center-y", type=float, default=-43.833)
    parser.add_argument("--center-z", type=float, default=27.670)
    parser.add_argument("--size-x", type=float, default=24)
    parser.add_argument("--size-y", type=float, default=24)
    parser.add_argument("--size-z", type=float, default=24)
    parser.add_argument("--top-n", type=int, default=20)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--num-modes", type=int, default=5)
    parser.add_argument("--vina-bin", default=shutil.which("vina") or "vina")
    args = parser.parse_args()

    ensure_dirs(DOCKING_RESULT_DIR, TABLE_DIR)
    receptor = Path(args.receptor)
    ligands = sorted(LIGAND_DIR.glob("candidate_*.pdbqt"))[: args.top_n]
    if not receptor.exists():
        raise FileNotFoundError(f"Missing receptor PDBQT: {receptor}")
    if not ligands:
        raise FileNotFoundError(f"No ligand PDBQT files found in {LIGAND_DIR}")

    rows = [
        run_vina(
            ligand_path=ligand,
            receptor_path=receptor,
            center=(args.center_x, args.center_y, args.center_z),
            size=(args.size_x, args.size_y, args.size_z),
            exhaustiveness=args.exhaustiveness,
            num_modes=args.num_modes,
            vina_bin=args.vina_bin,
        )
        for ligand in ligands
    ]
    results = pd.DataFrame(rows).sort_values("best_affinity_kcal_mol")
    results.to_csv(TABLE_DIR / "vina_docking_scores.csv", index=False)
    print(results[["ligand_id", "best_affinity_kcal_mol", "returncode"]])


if __name__ == "__main__":
    main()
