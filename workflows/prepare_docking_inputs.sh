#!/usr/bin/env bash
set -euo pipefail

export PYTHONPATH=src

mkdir -p docking/proteins docking/ligands docking/results

python src/docking.py --top-n 20 --target-pdb-id 4EY7

curl -L https://files.rcsb.org/download/4EY7.pdb -o docking/proteins/4EY7.pdb
awk '$1=="ATOM" && substr($0,22,1)=="A" {print}' docking/proteins/4EY7.pdb > docking/proteins/4EY7_chainA_receptor.pdb
awk '$1=="HETATM" && substr($0,18,3)=="E20" && substr($0,22,1)=="A" {x+=substr($0,31,8); y+=substr($0,39,8); z+=substr($0,47,8); n++} END {printf "%.3f,%.3f,%.3f\n", x/n, y/n, z/n}' docking/proteins/4EY7.pdb > docking/proteins/4EY7_E20_grid_center.txt

obabel docking/proteins/4EY7_chainA_receptor.pdb -O docking/proteins/4EY7.pdbqt -xr -xh

for ligand in docking/ligands/*.sdf; do
  base="${ligand%.sdf}"
  obabel "$ligand" -O "${base}.pdbqt" --partialcharge gasteiger
done

echo "Prepared 4EY7 receptor and ligand PDBQT files."
