#!/usr/bin/env bash
# ----------------------------------------------------------------------
# run_amplicon_pipeline.sh
# Documents the order in which the amplicon scripts were run for each marker.
# Edit the paths below, then run: bash run_amplicon_pipeline.sh 16S
# (QIIME2 2022.2 must be activated first: conda activate qiime2-2022.2)
# ----------------------------------------------------------------------
set -euo pipefail
MARKER="${1:?Usage: bash run_amplicon_pipeline.sh <16S|18S>}"

THREADS=10
METADATA="../data/sample_metadata.tsv"     # columns: sample, site
BLAST_REFINED=""                            # optional: blast_refined_taxonomy_<marker>.tsv

case "${MARKER}" in
  16S) READS="ParadaV6V8";  DB_DIR="databases-16S"; OUT="out_16S" ;;
  18S) READS="Parada18SV4"; DB_DIR="databases_PR2"; OUT="out_18S" ;;
  *) echo "Marker must be 16S or 18S" >&2; exit 1 ;;
esac

bash 01_qiime2_quality.sh "${READS}" "${MARKER}_raw"
bash 02_cutadapt.sh "${MARKER}" "${READS}" "${THREADS}"
bash 01_qiime2_quality.sh "${READS}/cutadapt" "${MARKER}_cutadapt"   # inspect to confirm truncLen
Rscript 03_dada2.R "${MARKER}" "${READS}/cutadapt" "${OUT}" 6
Rscript 04_taxonomy.R "${MARKER}" "${OUT}" "${DB_DIR}" 6
Rscript 05_filter_asv_tables.R "${MARKER}" "${OUT}" ${BLAST_REFINED}
Rscript 06_sample_summary.R "${MARKER}" "${OUT}" "${METADATA}"
