#!/usr/bin/env bash
# Run all metagenomic analyses (Figures 6, S5, S6; Tables S7–S11).
# Usage: bash run_all.sh [data_dir] [results_dir]
set -euo pipefail
cd "$(dirname "$0")"
DATA="${1:-data}"
OUT="${2:-results}"

for s in scripts/01_*.R scripts/02_*.R scripts/03_*.R scripts/04_*.R scripts/05_*.R; do
  echo ">> ${s}"
  Rscript "${s}" "${DATA}" "${OUT}"
done
echo "All outputs written to ${OUT}/"
