#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 01_make_site_tables.R
# Builds the input tables of the taxonomy bar plots from the filtered ASV
# tables: ASV counts of all samples of a site are summed (one column per site).
# For 16S it also writes the tables restricted to Proteobacteria (Phylum) and
# Bacteroidia (Class).
#
# Usage:
#   Rscript 01_make_site_tables.R <16S|18S> <out_dir> <sample_metadata.tsv> [fig_input_dir]
# Default fig_input_dir: data/figure_inputs
# Output: asv_count_site_<marker>[_<group>].tsv, asv_taxonomy_<marker>[_<group>].tsv
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 01_make_site_tables.R <16S|18S> <out_dir> <sample_metadata.tsv> [fig_input_dir]")
marker  <- args[1]
res_dir <- file.path(args[2], "results")
meta    <- read.delim(args[3], stringsAsFactors = FALSE)
fig_dir <- if (length(args) >= 4) args[4] else "data/figure_inputs"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Groups plotted at family level (16S only): name = c(rank, taxon)
groups <- if (marker == "16S") {
  list(Proteobacteria = c("Phylum", "Proteobacteria"),
       Bacteroidia    = c("Class",  "Bacteroidia"))
} else list()

counts <- read.delim(file.path(res_dir, paste0("ASV_table_filtered_", marker, ".tsv")),
                     check.names = FALSE, stringsAsFactors = FALSE)
tax <- read.delim(file.path(res_dir, paste0("taxonomy_filtered_", marker, ".tsv")),
                  check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(counts$ASV, tax$ASV))
ranks <- setdiff(colnames(tax), c("ASV", "sequence"))
ranks <- ranks[!grepl("_boot$", ranks)]

m <- as.matrix(counts[, setdiff(colnames(counts), "ASV"), drop = FALSE])
rownames(m) <- counts$ASV
site <- meta$site[match(colnames(m), meta$sample)]
if (anyNA(site)) stop("Samples without site in the metadata: ",
                      paste(colnames(m)[is.na(site)], collapse = ", "))
pooled <- t(rowsum(t(m), group = site, reorder = FALSE))   # ASV x site, summed counts

write_set <- function(keep, suffix) {
  write.table(data.frame(ASV = rownames(pooled)[keep], pooled[keep, , drop = FALSE],
                         check.names = FALSE),
              file.path(fig_dir, paste0("asv_count_site_", marker, suffix, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(tax[keep, c("ASV", ranks), drop = FALSE],
              file.path(fig_dir, paste0("asv_taxonomy_", marker, suffix, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_set(rep(TRUE, nrow(pooled)), "")
for (g in names(groups)) {
  keep <- tax[[groups[[g]][1]]] %in% groups[[g]][2]
  message(g, ": ", sum(keep), " ASVs")
  write_set(keep, paste0("_", g))
}
