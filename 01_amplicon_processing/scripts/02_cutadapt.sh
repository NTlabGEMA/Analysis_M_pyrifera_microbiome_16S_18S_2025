#!/usr/bin/env bash
# ----------------------------------------------------------------------
# 02_cutadapt.sh
# Primer removal from paired-end reads with cutadapt.
#
# Usage:
#   bash 02_cutadapt.sh <16S|18S> <reads_dir> [threads]
# Examples:
#   bash 02_cutadapt.sh 16S ParadaV6V8 10
#   bash 02_cutadapt.sh 18S Parada18SV4 10
#
# Input : <reads_dir>/*_R1_001.fastq.gz and *_R2_001.fastq.gz
# Output: <reads_dir>/cutadapt/ (trimmed reads) and cutadapt_report_<marker>.txt
#
# Primers (Comeau et al., 2011), 5'->3':
#   16S V6-V8: B969F  ACGCGHNRAACCTTACC   / BA1406R ACGGGCRGTGWGTRCAA
#   18S V4   : E572F  CYGCGGTAATTCCAGCTC  / E1009R  AYGGTATCTRATCRTCTTYG
#
# R1_5PRIME says which primer the 5' end of read 1 starts with:
#   FWD -> R1: -g FWD -a rc(REV) | R2: -G REV -A rc(FWD)   (standard layout)
#   REV -> R1: -g REV -a rc(REV) | R2: -G FWD -A rc(FWD)   (the layout used
#          for both the 16S and the 18S datasets of this project)
# To verify which layout matches your reads, check whether the final ASV
# sequences (ASV_no_taxo.fasta) still start with the forward primer.
# ----------------------------------------------------------------------
set -euo pipefail

if [ "$#" -lt 2 ]; then
  echo "Usage: bash $0 <16S|18S> <reads_dir> [threads]" >&2
  exit 1
fi
MARKER="$1"
READS_DIR="$2"
THREADS="${3:-10}"

case "${MARKER}" in
  16S) FWD="ACGCGHNRAACCTTACC";  REV="ACGGGCRGTGWGTRCAA";       R1_5PRIME="REV" ;;
  18S) FWD="CYGCGGTAATTCCAGCTC"; REV="AYGGTATCTRATCRTCTTYG";    R1_5PRIME="REV" ;;
  *) echo "Marker must be 16S or 18S" >&2; exit 1 ;;
esac

# Reverse complement that understands IUPAC codes
revcomp() { echo "$1" | rev | tr 'ACGTRYKMBDHVNWS' 'TGCAYRMKVHDBNWS'; }
FWD_RC="$(revcomp "${FWD}")"
REV_RC="$(revcomp "${REV}")"

if [ "${R1_5PRIME}" = "FWD" ]; then
  P5_R1="${FWD}"; P3_R1="${REV_RC}"; P5_R2="${REV}"; P3_R2="${FWD_RC}"
else
  P5_R1="${REV}"; P3_R1="${REV_RC}"; P5_R2="${FWD}"; P3_R2="${FWD_RC}"
fi

OUT_DIR="${READS_DIR}/cutadapt"
REPORT="cutadapt_report_${MARKER}.txt"
mkdir -p "${OUT_DIR}"
: > "${REPORT}"
cutadapt --version | sed "s/^/cutadapt version: /" >> "${REPORT}"

for R1 in "${READS_DIR}"/*_R1_001.fastq.gz; do
  SAMPLE="$(basename "${R1}" _R1_001.fastq.gz)"
  R2="${READS_DIR}/${SAMPLE}_R2_001.fastq.gz"
  echo "${SAMPLE}"
  cutadapt \
    -g "${P5_R1}" -a "${P3_R1}" \
    -G "${P5_R2}" -A "${P3_R2}" \
    -o "${OUT_DIR}/${SAMPLE}_R1_001.fastq.gz" \
    -p "${OUT_DIR}/${SAMPLE}_R2_001.fastq.gz" \
    "${R1}" "${R2}" \
    -j "${THREADS}" -m 1 >> "${REPORT}"
done
