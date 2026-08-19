from __future__ import annotations

import os
import warnings
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
MPL_CACHE_DIR = PROJECT_ROOT / ".cache" / "matplotlib"
MPL_CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(MPL_CACHE_DIR))

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import ConfusionMatrixDisplay, accuracy_score, average_precision_score, balanced_accuracy_score, classification_report, f1_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_validate, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from config import DATA_DIR, FIGURE_DIR, MODEL_DIR, RANDOM_STATE, TABLE_DIR
from utils import ensure_dirs, save_fig


BBB_DESC = DATA_DIR / "BBB" / "BBB_descriptors.csv"


def load_bbb():
    df = pd.read_csv(BBB_DESC)
    y = df["Y"].astype(int)
    X = df.drop(columns=["Y", "Drug"])
    return X, y, df["Drug"]


def models():
    return {
        "logistic_regression": Pipeline(
            [("scaler", StandardScaler()), ("model", LogisticRegression(max_iter=3000, class_weight="balanced"))]
        ),
        "random_forest": RandomForestClassifier(n_estimators=100, min_samples_leaf=3, class_weight="balanced", random_state=RANDOM_STATE, n_jobs=1),
        "extra_trees": ExtraTreesClassifier(n_estimators=100, min_samples_leaf=2, class_weight="balanced", random_state=RANDOM_STATE, n_jobs=1),
    }


def benchmark(X, y) -> pd.DataFrame:
    cv = StratifiedKFold(n_splits=3, shuffle=True, random_state=RANDOM_STATE)
    rows = []
    for name, model in models().items():
        scores = cross_validate(
            model,
            X,
            y,
            cv=cv,
            scoring={"roc_auc": "roc_auc", "average_precision": "average_precision", "balanced_accuracy": "balanced_accuracy", "f1": "f1"},
            n_jobs=1,
        )
        rows.append(
            {
                "model": name,
                "roc_auc_mean": scores["test_roc_auc"].mean(),
                "roc_auc_sd": scores["test_roc_auc"].std(),
                "pr_auc_mean": scores["test_average_precision"].mean(),
                "balanced_accuracy_mean": scores["test_balanced_accuracy"].mean(),
                "f1_mean": scores["test_f1"].mean(),
            }
        )
    return pd.DataFrame(rows).sort_values("roc_auc_mean", ascending=False)


def plot_benchmark(summary: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7, 4.2))
    sns.barplot(data=summary, x="roc_auc_mean", y="model", ax=ax, color="#457b9d")
    ax.set_xlim(0, 1)
    ax.set_xlabel("3-fold ROC-AUC")
    ax.set_ylabel("Model")
    ax.set_title("BBB permeability model benchmark")
    save_fig(FIGURE_DIR / "bbb_model_benchmark.png")


def heldout_fit(X, y, drugs, model_name: str):
    train_idx, test_idx = train_test_split(X.index, test_size=0.2, stratify=y, random_state=RANDOM_STATE)
    model = models()[model_name]
    model.fit(X.loc[train_idx], y.loc[train_idx])
    pred = model.predict(X.loc[test_idx])
    prob = model.predict_proba(X.loc[test_idx])[:, 1]
    report = pd.DataFrame(classification_report(y.loc[test_idx], pred, output_dict=True, zero_division=0)).transpose()
    report.to_csv(TABLE_DIR / "bbb_heldout_classification_report.csv")
    metrics = pd.DataFrame(
        [
            {
                "best_model": model_name,
                "accuracy": accuracy_score(y.loc[test_idx], pred),
                "balanced_accuracy": balanced_accuracy_score(y.loc[test_idx], pred),
                "f1": f1_score(y.loc[test_idx], pred),
                "roc_auc": roc_auc_score(y.loc[test_idx], prob),
                "pr_auc": average_precision_score(y.loc[test_idx], prob),
                "n_train": len(train_idx),
                "n_test": len(test_idx),
            }
        ]
    )
    metrics.to_csv(TABLE_DIR / "bbb_heldout_metrics.csv", index=False)
    predictions = pd.DataFrame({"Drug": drugs.loc[test_idx], "true_BBB": y.loc[test_idx], "pred_BBB": pred, "BBB_probability": prob})
    predictions.to_csv(TABLE_DIR / "bbb_heldout_predictions.csv", index=False)

    fig, ax = plt.subplots(figsize=(5.5, 4.8))
    ConfusionMatrixDisplay.from_predictions(y.loc[test_idx], pred, cmap="Blues", colorbar=False, ax=ax)
    ax.set_title("Held-out BBB permeability")
    save_fig(FIGURE_DIR / "bbb_confusion_matrix.png")
    return model


def explain_model(model, X, y) -> pd.DataFrame:
    model.fit(X, y)
    try:
        import shap

        sample = X.sample(min(500, len(X)), random_state=RANDOM_STATE)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            explainer = shap.TreeExplainer(model)
            values = explainer.shap_values(sample)
        if isinstance(values, list):
            importance = abs(values[1]).mean(axis=0)
        else:
            values = np.asarray(values)
            if values.ndim == 3:
                values = values[:, :, 1]
            importance = abs(values).mean(axis=0)
        method = "shap_tree_explainer"
    except Exception as exc:
        if hasattr(model, "feature_importances_"):
            importance = model.feature_importances_
            method = f"tree_feature_importance_fallback:{exc.__class__.__name__}"
        else:
            result = permutation_importance(model, X, y, n_repeats=2, random_state=RANDOM_STATE, n_jobs=1)
            importance = result.importances_mean
            method = f"permutation_importance_fallback:{exc.__class__.__name__}"
    importance = np.asarray(importance).reshape(-1)
    out = pd.DataFrame({"feature": X.columns, "importance": importance, "method": method}).sort_values("importance", ascending=False)
    out.to_csv(TABLE_DIR / "bbb_feature_importance.csv", index=False)
    top = out.head(20).sort_values("importance")
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    ax.barh(top["feature"], top["importance"], color="#6a994e")
    ax.set_xlabel("Importance")
    ax.set_ylabel("Descriptor")
    ax.set_title("Features driving BBB prediction")
    save_fig(FIGURE_DIR / "bbb_feature_importance.png")
    return out


def main() -> None:
    ensure_dirs(TABLE_DIR, FIGURE_DIR, MODEL_DIR)
    X, y, drugs = load_bbb()
    summary = benchmark(X, y)
    summary.to_csv(TABLE_DIR / "bbb_model_benchmark.csv", index=False)
    plot_benchmark(summary)
    best_model = summary.iloc[0]["model"]
    model = heldout_fit(X, y, drugs, best_model)
    explain_model(model, X, y)
    joblib.dump(model, MODEL_DIR / "bbb_best_model.joblib")
    print(summary)


if __name__ == "__main__":
    main()
