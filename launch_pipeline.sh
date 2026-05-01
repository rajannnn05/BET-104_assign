#!/bin/bash
set -e
THREADS=8
export PDB_INPUTS="${1:-pdb_inputs}"
export STRIDE_EXEC="${2:-/usr/local/bin/stride}"

echo "[1/4] Running STRIDE secondary structure annotation"
snakemake -s stride_stage.smk --cores $THREADS --keep-going

echo "[2/4] Extracting tripeptide windows"
snakemake -s window_stage.smk --cores $THREADS --keep-going

echo "[3/4] Scoring sidechain orientation angles"
snakemake -s angle_stage.smk --cores $THREADS --keep-going

echo "[4/4] Drawing density curves"
Rscript scripts/draw_curves.R

echo "Done. Results in analysis/"
