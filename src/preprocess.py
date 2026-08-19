from __future__ import annotations

import argparse

import pandas as pd

from config import ADMET_DATASETS, DATA_DIR, TABLE_DIR
from descriptors import canonical_smiles
from utils import ensure_dirs, require_package


DEMO_BBB = [
    ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 1),  # caffeine
    ("CC(=O)OC1=CC=CC=C1C(=O)O", 0),  # aspirin
    ("CN1CCC23C4C1CC5=C2C(=C(C=C5)O)OC3C(O)C=C4", 1),  # morphine
    ("CC(C)NCC(O)COC1=CC=CC=C1", 0),  # propranolol-like
    ("CCN(CC)CCOC(=O)C1=CC=CC=C1", 1),  # lidocaine-like
    ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", 0),  # ibuprofen
    ("CCOC(=O)N1CCC(CC1)N2C3=CC=CC=C3NC4=C2C=C(C=C4)Cl", 1),  # loperamide-like
    ("C1=CC=C(C=C1)C2=CC=NC=C2", 1),
    ("C(C(=O)O)N", 0),  # glycine
    ("C1=CC=C(C=C1)O", 1),  # phenol
    ("CC(C)(C)NCC(O)COC1=CC=CC2=C1C=CN=C2", 1),
    ("C1=CC=C2C(=C1)C=CC=C2O", 1),
    ("CC(=O)NC1=CC=C(C=C1)O", 0),  # acetaminophen-like
    ("C[N+](C)(C)CCO", 0),
    ("CCOC(=O)C1=CC=CC=C1N", 1),
    ("C1=CC=C(C=C1)C(=O)O", 0),  # benzoic acid
    ("CCN(CC)CCCC(C)NC1=C2C=CC=CC2=NC=C1", 1),
    ("C1CC(N(C1)C(=O)C2=CC=CC=C2)C(=O)O", 0),
    ("CC(C)NCC(O)COC1=CC=C(C=C1)O", 0),
    ("CN(C)CCC=C1C2=CC=CC=C2CCC3=CC=CC=C31", 1),
]

MOLECULENET_BBBP_URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv"


def demo_dataset() -> pd.DataFrame:
    return pd.DataFrame(DEMO_BBB, columns=["Drug", "Y"])


def load_tdc_dataset(module_name: str, dataset_name: str) -> pd.DataFrame:
    require_package("tdc", "pip install PyTDC")
    if module_name == "ADME":
        from tdc.single_pred import ADME

        data = ADME(name=dataset_name)
    elif module_name == "Tox":
        from tdc.single_pred import Tox

        data = Tox(name=dataset_name)
    else:
        raise ValueError(f"Unsupported TDC module: {module_name}")
    return data.get_data()


def load_moleculenet_bbbp() -> pd.DataFrame:
    print("Falling back to MoleculeNet/DeepChem BBBP CSV")
    return pd.read_csv(MOLECULENET_BBBP_URL)


def standardize_columns(df: pd.DataFrame) -> pd.DataFrame:
    rename = {}
    for col in df.columns:
        low = col.lower()
        if low in {"drug", "smiles", "canonical_smiles", "x"}:
            rename[col] = "Drug"
        elif low in {"y", "label", "target", "p_np"}:
            rename[col] = "Y"
    df = df.rename(columns=rename)
    if "Drug" not in df or "Y" not in df:
        raise ValueError(f"Could not identify Drug/Y columns in: {df.columns.tolist()}")
    out = df[["Drug", "Y"]].copy()
    out["canonical_smiles"] = out["Drug"].map(canonical_smiles)
    out = out.dropna(subset=["canonical_smiles", "Y"]).drop_duplicates("canonical_smiles")
    out["Drug"] = out["canonical_smiles"]
    return out.drop(columns=["canonical_smiles"]).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--demo", action="store_true", help="Create a small bundled BBB smoke-test dataset instead of downloading TDC.")
    args = parser.parse_args()
    ensure_dirs(DATA_DIR, TABLE_DIR)
    manifest_rows = []
    for endpoint, spec in ADMET_DATASETS.items():
        if args.demo and endpoint != "BBB":
            continue
        out_dir = DATA_DIR / spec["folder"]
        ensure_dirs(out_dir)
        raw_path = out_dir / f"{endpoint}_tdc_raw.csv"
        clean_path = out_dir / f"{endpoint}_clean.csv"
        source = spec["name"]
        if args.demo:
            print("Creating bundled BBB smoke-test dataset")
            raw = demo_dataset()
            source = "bundled_demo"
        else:
            print(f"Loading {endpoint}: {spec['name']}")
            try:
                raw = load_tdc_dataset(spec["tdc_module"], spec["name"])
            except BaseException as exc:
                if isinstance(exc, KeyboardInterrupt):
                    raise
                if endpoint != "BBB":
                    print(f"Skipping optional endpoint {endpoint}; TDC download failed: {exc}")
                    continue
                print(f"TDC BBB_Martins download failed: {exc}")
                raw = load_moleculenet_bbbp()
                source = "MoleculeNet_BBBP_DeepChem"
        raw.to_csv(raw_path, index=False)
        clean = standardize_columns(raw)
        clean.to_csv(clean_path, index=False)
        manifest_rows.append(
            {
                "endpoint": endpoint,
                "dataset": source,
                "task": spec["task"],
                "n_compounds": clean.shape[0],
                "path": str(clean_path.relative_to(DATA_DIR.parent)),
            }
        )
    pd.DataFrame(manifest_rows).to_csv(TABLE_DIR / "dataset_manifest.csv", index=False)


if __name__ == "__main__":
    main()
