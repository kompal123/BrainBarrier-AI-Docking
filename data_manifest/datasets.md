# Dataset Manifest

Recommended public datasets:

| Endpoint | Source | Dataset |
|---|---|---|
| BBB permeability | Therapeutics Data Commons | `BBB_Martins` |
| BBB permeability fallback | MoleculeNet/DeepChem | `BBBP.csv` |
| CYP2D6 inhibition | Therapeutics Data Commons | `CYP2D6_Veith` |
| CYP3A4 inhibition | Therapeutics Data Commons | `CYP3A4_Veith` |
| Drug-induced liver injury | Therapeutics Data Commons | `DILI` |
| hERG blockade | Therapeutics Data Commons | `hERG` |
| Solubility | Therapeutics Data Commons | `Solubility_AqSolDB` |

The full workflow first tries PyTDC. If `BBB_Martins` cannot be retrieved because the Dataverse mirror returns an HTML/error response, the project falls back to MoleculeNet/DeepChem `BBBP.csv`, which contains the same BBB penetration task columns (`smiles`, `p_np`) used widely for BBB permeability benchmarking.
