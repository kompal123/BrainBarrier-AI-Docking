from __future__ import annotations

from pathlib import Path

from config import PROJECT_ROOT


def main() -> None:
    runbook = PROJECT_ROOT / "docking" / "DOCKING_RUNBOOK.md"
    runbook.write_text(
        """# Optional Docking Stage

This project focuses on BBB permeability and ADMET ranking. Docking is included as an optional extension.

Recommended workflow:

1. Put a prepared CNS target protein `.pdbqt` file in `docking/proteins/`.
2. Put candidate ligand `.pdbqt` files in `docking/ligands/`.
3. Run AutoDock Vina:

```bash
vina --receptor docking/proteins/target.pdbqt \\
     --ligand docking/ligands/candidate.pdbqt \\
     --center_x 0 --center_y 0 --center_z 0 \\
     --size_x 20 --size_y 20 --size_z 20 \\
     --out docking/results/candidate_out.pdbqt \\
     --log docking/results/candidate_vina.log
```

Docking scores can be merged with `results/tables/ranked_cns_candidates.csv` in a later stage.
""",
        encoding="utf-8",
    )
    print(f"Wrote {runbook}")


if __name__ == "__main__":
    main()
