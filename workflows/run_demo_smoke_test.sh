#!/usr/bin/env bash
set -euo pipefail

export PYTHONPATH=src
export MPLCONFIGDIR="${MPLCONFIGDIR:-/private/tmp/cns_drug_discovery_mpl_cache}"

python src/preprocess.py --demo
python src/build_descriptors.py
python src/train_models.py
python src/multitask_model.py
python src/cns_filter.py
python src/ranking.py
python src/docking.py
