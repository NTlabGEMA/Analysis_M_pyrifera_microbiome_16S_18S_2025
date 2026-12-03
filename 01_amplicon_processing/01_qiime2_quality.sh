#!/usr/bin/env bash
# ----------------------------------------------------------------------
# 01_qiime2_quality.sh
# Read-quality visualisation of paired-end amplicon reads with QIIME2
# (v2022.2). Run it twice per marker: on the raw reads (to inspect quality
# before primer removal) and on the cutadapt output (to choose truncLen).
#
# Usage:
#   bash 01_qiime2_quality.sh <reads_dir> <label>
# Examples:
#   bash 01_qiime2_quality.sh 18SV4            18SV4_raw
#   bash 01_qiime2_quality.sh 18SV4/cutadapt   18SV4_cutadapt
#
# <reads_dir> must hold per-sample Casava 1.8 fastq.gz files, e.g.
#   SAMPLE_S1_L001_R1_001.fastq.gz / SAMPLE_S1_L001_R2_001.fastq.gz
# Outputs: demux_<label>.qza and demux_<label>.qzv (open at view.qiime2.org)
# ----------------------------------------------------------------------
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "Usage: bash $0 <reads_dir> <label>" >&2
  exit 1
fi
READS_DIR="$1"
LABEL="$2"

# One-time installation of the environment (QIIME2 2022.2):
#   wget https://data.qiime2.org/distro/core/qiime2-2022.2-py38-linux-conda.yml
#   conda env create -n qiime2-2022.2 --file qiime2-2022.2-py38-linux-conda.yml
#   rm qiime2-2022.2-py38-linux-conda.yml
# Activate it before running this script:
#   conda activate qiime2-2022.2

qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path "${READS_DIR}" \
  --input-format CasavaOneEightSingleLanePerSampleDirFmt \
  --output-path "demux_${LABEL}.qza"

qiime demux summarize \
  --i-data "demux_${LABEL}.qza" \
  --o-visualization "demux_${LABEL}.qzv"
