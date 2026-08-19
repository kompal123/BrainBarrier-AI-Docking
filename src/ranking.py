from __future__ import annotations

import pandas as pd

from config import TABLE_DIR
from utils import ensure_dirs


def minmax(series: pd.Series, invert: bool = False) -> pd.Series:
    values = series.astype(float)
    if values.max() == values.min():
        scaled = pd.Series(0.5, index=series.index)
    else:
        scaled = (values - values.min()) / (values.max() - values.min())
    return 1 - scaled if invert else scaled


def main() -> None:
    ensure_dirs(TABLE_DIR)
    candidates = pd.read_csv(TABLE_DIR / "cns_filter_candidates.csv")
    candidates["rank_score"] = (
        0.55 * minmax(candidates["bbb_probability"])
        + 0.30 * (candidates["cns_rule_score"] / 6)
        + 0.15 * candidates["cns_rule_pass"].astype(float)
    )
    cols = ["Drug", "Y", "bbb_probability", "cns_rule_score", "cns_rule_pass", "cns_candidate", "rank_score"]
    ranked = candidates[cols].sort_values("rank_score", ascending=False)
    ranked.to_csv(TABLE_DIR / "ranked_cns_candidates.csv", index=False)
    print(ranked.head(20))


if __name__ == "__main__":
    main()
