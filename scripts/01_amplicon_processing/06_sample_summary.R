#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 06_sample_summary.R
# Number of samples per site that were sequenced, retained and excluded in the
# 16S or 18S dataset, with the reason for exclusion (base R only).
#
# Usage:
#   Rscript 06_sample_summary.R <16S|18S> <out_dir> <sample_metadata.tsv>
#
# <sample_metadata.tsv>: tab-separated, columns "sample" and "site"
# (sample names must match those in the ASV table).
# Output (in <out_dir>/results): sample_summary_<marker>.tsv (one row per
# sample) and sample_counts_by_site_<marker>.tsv.
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 06_sample_summary.R <16S|18S> <out_dir> <sample_metadata.tsv>")
marker  <- args[1]
res_dir <- file.path(args[2], "results")
meta <- read.delim(args[3], stringsAsFactors = FALSE)
stopifnot(all(c("sample", "site") %in% colnames(meta)))

track  <- read.delim(file.path(res_dir, "track.tsv"), row.names = 1, check.names = FALSE)
nochim <- read.delim(file.path(res_dir, "ASV_table_nochim.tsv"), check.names = FALSE)
filt   <- read.delim(file.path(res_dir, paste0("ASV_table_filtered_", marker, ".tsv")),
                     check.names = FALSE)
nochim <- as.matrix(nochim[, setdiff(colnames(nochim), "ASV"), drop = FALSE])
filt   <- as.matrix(filt[,   setdiff(colnames(filt),   "ASV"), drop = FALSE])

samples <- rownames(track)
status <- ifelse(samples %in% colnames(filt), "retained",
          ifelse(samples %in% colnames(nochim), "excluded by sample filter",
                 "lost during DADA2 (no reads)"))
get <- function(m, f) ifelse(samples %in% colnames(m), f(m)[match(samples, colnames(m))], 0)

summ <- data.frame(
  sample            = samples,
  site              = meta$site[match(samples, meta$sample)],
  input_reads       = track$input,
  nonchimeric_reads = get(nochim, colSums),
  filtered_reads    = get(filt, colSums),
  filtered_ASVs     = get(filt, function(m) colSums(m > 0)),
  status            = status,
  stringsAsFactors  = FALSE
)
if (anyNA(summ$site)) {
  warning("Samples without site in the metadata: ", paste(summ$sample[is.na(summ$site)], collapse = ", "))
}
write.table(summ, file.path(res_dir, paste0("sample_summary_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

by_site <- as.data.frame.matrix(table(summ$site, summ$status))
by_site <- cbind(site = rownames(by_site), sequenced = rowSums(by_site), by_site)
write.table(by_site, file.path(res_dir, paste0("sample_counts_by_site_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(by_site, row.names = FALSE)
