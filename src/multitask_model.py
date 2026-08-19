from __future__ import annotations

import joblib
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import average_precision_score, mean_absolute_error, roc_auc_score
from sklearn.model_selection import train_test_split

from config import ADMET_DATASETS, DATA_DIR, MODEL_DIR, RANDOM_STATE, TABLE_DIR
from utils import ensure_dirs


def load_endpoint(endpoint: str, spec: dict) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    df = pd.read_csv(DATA_DIR / spec["folder"] / f"{endpoint}_descriptors.csv")
    return df.drop(columns=["Drug", "Y"]), df["Y"], df["Drug"]


def main() -> None:
    ensure_dirs(TABLE_DIR, MODEL_DIR)
    rows = []
    for endpoint, spec in ADMET_DATASETS.items():
        path = DATA_DIR / spec["folder"] / f"{endpoint}_descriptors.csv"
        if not path.exists():
            continue
        X, y, _drugs = load_endpoint(endpoint, spec)
        train_idx, test_idx = train_test_split(X.index, test_size=0.2, random_state=RANDOM_STATE, stratify=y if spec["task"] == "classification" else None)
        if spec["task"] == "classification":
            model = RandomForestClassifier(n_estimators=100, min_samples_leaf=3, class_weight="balanced", random_state=RANDOM_STATE, n_jobs=1)
            model.fit(X.loc[train_idx], y.loc[train_idx].astype(int))
            prob = model.predict_proba(X.loc[test_idx])[:, 1]
            metric = roc_auc_score(y.loc[test_idx].astype(int), prob)
            pr_auc = average_precision_score(y.loc[test_idx].astype(int), prob)
            rows.append({"endpoint": endpoint, "task": spec["task"], "primary_metric": "roc_auc", "score": metric, "pr_auc": pr_auc})
        else:
            model = RandomForestRegressor(n_estimators=100, min_samples_leaf=3, random_state=RANDOM_STATE, n_jobs=1)
            model.fit(X.loc[train_idx], y.loc[train_idx])
            pred = model.predict(X.loc[test_idx])
            rows.append({"endpoint": endpoint, "task": spec["task"], "primary_metric": "mae", "score": mean_absolute_error(y.loc[test_idx], pred), "pr_auc": np.nan})
        joblib.dump(model, MODEL_DIR / f"{endpoint}_admet_model.joblib")
    pd.DataFrame(rows).to_csv(TABLE_DIR / "admet_multitask_endpoint_metrics.csv", index=False)
    print(pd.DataFrame(rows))


if __name__ == "__main__":
    main()
