from __future__ import annotations

import joblib
import pandas as pd

from config import DATA_DIR, MODEL_DIR, TABLE_DIR
from descriptors import cns_rule_flags
from utils import ensure_dirs


def main() -> None:
    ensure_dirs(TABLE_DIR)
    df = pd.read_csv(DATA_DIR / "BBB" / "BBB_descriptors.csv")
    desc_cols = ["mol_wt", "logp", "tpsa", "hbd", "hba", "rotatable_bonds", "aromatic_rings", "heavy_atoms", "fraction_csp3", "ring_count"]
    X = df.drop(columns=["Drug", "Y"])
    rules = cns_rule_flags(df[desc_cols])
    model = joblib.load(MODEL_DIR / "bbb_best_model.joblib")
    bbb_prob = model.predict_proba(X)[:, 1]
    out = pd.concat([df[["Drug", "Y"]], rules], axis=1)
    out["bbb_probability"] = bbb_prob
    out["cns_candidate"] = (out["bbb_probability"] >= 0.65) & (out["cns_rule_score"] >= 5)
    out.sort_values(["cns_candidate", "bbb_probability", "cns_rule_score"], ascending=[False, False, False]).to_csv(
        TABLE_DIR / "cns_filter_candidates.csv",
        index=False,
    )
    print(out["cns_candidate"].value_counts())


if __name__ == "__main__":
    main()
