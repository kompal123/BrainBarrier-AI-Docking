from __future__ import annotations

import pandas as pd

from config import ADMET_DATASETS, DATA_DIR, TABLE_DIR
from descriptors import build_descriptor_table, cns_rule_flags
from utils import ensure_dirs


def main() -> None:
    ensure_dirs(TABLE_DIR)
    summary = []
    for endpoint, spec in ADMET_DATASETS.items():
        path = DATA_DIR / spec["folder"] / f"{endpoint}_clean.csv"
        if not path.exists():
            print(f"Skipping {endpoint}; missing {path}")
            continue
        df = pd.read_csv(path)
        X = build_descriptor_table(df, smiles_col="Drug", n_bits=1024)
        y = df.loc[X.index, ["Y", "Drug"]]
        out = pd.concat([y.reset_index(drop=True), X.reset_index(drop=True)], axis=1)
        out_path = DATA_DIR / spec["folder"] / f"{endpoint}_descriptors.csv"
        out.to_csv(out_path, index=False)
        if endpoint == "BBB":
            cns = cns_rule_flags(X[[c for c in X.columns if not c.startswith("morgan_")]])
            pd.concat([df.loc[X.index, ["Drug", "Y"]].reset_index(drop=True), cns.reset_index(drop=True)], axis=1).to_csv(
                TABLE_DIR / "bbb_cns_rule_flags.csv",
                index=False,
            )
        summary.append({"endpoint": endpoint, "n_rows": out.shape[0], "n_features": X.shape[1], "descriptor_path": str(out_path)})
    pd.DataFrame(summary).to_csv(TABLE_DIR / "descriptor_summary.csv", index=False)


if __name__ == "__main__":
    main()
