#!/usr/bin/env bash
set -euo pipefail

export PYTHONPATH=src

python src/run_vina_docking.py \
  --receptor docking/proteins/4EY7.pdbqt \
  --center-x -14.108 \
  --center-y -43.833 \
  --center-z 27.670 \
  --size-x 24 \
  --size-y 24 \
  --size-z 24 \
  --top-n 20 \
  --exhaustiveness 8 \
  --num-modes 5
