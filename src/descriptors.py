from __future__ import annotations

import numpy as np
import pandas as pd

from utils import require_package


def _rdkit():
    require_package("rdkit", "conda install -c conda-forge rdkit")
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

    RDLogger.DisableLog("rdApp.warning")
    return Chem, Crippen, Descriptors, Lipinski, rdMolDescriptors


def canonical_smiles(smiles: str) -> str | None:
    Chem, *_ = _rdkit()
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True)


def physicochemical_descriptors(smiles: str) -> dict[str, float] | None:
    Chem, Crippen, Descriptors, Lipinski, rdMolDescriptors = _rdkit()
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return None
    return {
        "mol_wt": Descriptors.MolWt(mol),
        "logp": Crippen.MolLogP(mol),
        "tpsa": rdMolDescriptors.CalcTPSA(mol),
        "hbd": Lipinski.NumHDonors(mol),
        "hba": Lipinski.NumHAcceptors(mol),
        "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        "aromatic_rings": Lipinski.NumAromaticRings(mol),
        "heavy_atoms": Lipinski.HeavyAtomCount(mol),
        "fraction_csp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "ring_count": rdMolDescriptors.CalcNumRings(mol),
    }


def morgan_fingerprint(smiles: str, n_bits: int = 1024, radius: int = 2) -> np.ndarray | None:
    Chem, *_rest = _rdkit()
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    arr = np.zeros((n_bits,), dtype=np.int8)
    from rdkit import DataStructs

    DataStructs.ConvertToNumpyArray(fp, arr)
    return arr


def build_descriptor_table(df: pd.DataFrame, smiles_col: str = "Drug", n_bits: int = 1024) -> pd.DataFrame:
    rows = []
    fps = []
    index = []
    for row_id, smiles in df[smiles_col].items():
        desc = physicochemical_descriptors(smiles)
        fp = morgan_fingerprint(smiles, n_bits=n_bits)
        if desc is None or fp is None:
            continue
        rows.append(desc)
        fps.append(fp)
        index.append(row_id)
    desc_df = pd.DataFrame(rows, index=index)
    fp_df = pd.DataFrame(np.vstack(fps), index=index, columns=[f"morgan_{i}" for i in range(n_bits)])
    return pd.concat([desc_df, fp_df], axis=1)


def cns_rule_flags(desc: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame(index=desc.index)
    out["mw_150_450"] = desc["mol_wt"].between(150, 450)
    out["logp_1_5"] = desc["logp"].between(1, 5)
    out["tpsa_le_90"] = desc["tpsa"] <= 90
    out["hbd_le_3"] = desc["hbd"] <= 3
    out["hba_le_7"] = desc["hba"] <= 7
    out["rotatable_le_8"] = desc["rotatable_bonds"] <= 8
    out["cns_rule_pass"] = out.all(axis=1)
    out["cns_rule_score"] = out.drop(columns=["cns_rule_pass"]).sum(axis=1)
    return out
