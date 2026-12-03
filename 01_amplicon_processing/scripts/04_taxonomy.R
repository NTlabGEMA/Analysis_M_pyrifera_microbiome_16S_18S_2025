#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 04_taxonomy.R
# Taxonomic assignment of the ASVs produced by 03_dada2.R.
#   16S: SILVA NR99 v138.1 (assignTaxonomy, minBoot = 80) + exact-match
#        species assignment (addSpecies, SILVA species set v138.1)
#   18S: PR2 (assignTaxonomy, minBoot = 80)
#
# Usage:
#   Rscript 04_taxonomy.R <16S|18S> <out_dir> <db_dir> [threads]
# Example:
#   Rscript 04_taxonomy.R 16S out_16S databases-16S 6
#   Rscript 04_taxonomy.R 18S out_18S databases_PR2 20
#
# <db_dir> must contain:
#   16S: silva_nr99_v138.1_train_set.fa.gz, silva_species_assignment_v138.1.fa.gz
#   18S: pr2_version_5.0.1_SSU_dada2.fasta.gz (change with env var PR2_FILE)
#
# Output (in <out_dir>/results): taxonomy_silva138.1.tsv or taxonomy_pr2.tsv
# (ASV id, ranks, bootstrap value per rank, sequence)
# ----------------------------------------------------------------------
suppressPackageStartupMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 04_taxonomy.R <16S|18S> <out_dir> <db_dir> [threads]")
}
marker  <- args[1]
out_dir <- args[2]
db_dir  <- args[3]
threads <- if (length(args) >= 4) as.integer(args[4]) else 6L
res_dir <- file.path(out_dir, "results")

asv_map <- read.delim(file.path(res_dir, "asv_map.tsv"), stringsAsFactors = FALSE)
seqs <- asv_map$sequence

set.seed(100)  # reproducible bootstraps

if (marker == "16S") {
  silva_train   <- file.path(db_dir, "silva_nr99_v138.1_train_set.fa.gz")
  silva_species <- file.path(db_dir, "silva_species_assignment_v138.1.fa.gz")
  tx   <- assignTaxonomy(seqs, refFasta = silva_train, minBoot = 80,
                         outputBootstraps = TRUE, multithread = threads,
                         verbose = TRUE)
  tax  <- addSpecies(tx$tax, silva_species, allowMultiple = TRUE, n = 100)
  out_file <- "taxonomy_silva138.1.tsv"
} else if (marker == "18S") {
  pr2_file <- Sys.getenv("PR2_FILE",
                         file.path(db_dir, "pr2_version_5.0.1_SSU_dada2.fasta.gz"))
  pr2_levels <- c("Domain", "Supergroup", "Division", "Subdivision", "Class",
                  "Order", "Family", "Genus", "Species")
  tx   <- assignTaxonomy(seqs, refFasta = pr2_file, taxLevels = pr2_levels,
                         minBoot = 80, outputBootstraps = TRUE,
                         multithread = threads, verbose = TRUE)
  tax  <- tx$tax
  out_file <- "taxonomy_pr2.tsv"
} else {
  stop("Marker must be 16S or 18S")
}

tax_df  <- as.data.frame(tax, stringsAsFactors = FALSE)
boot_df <- as.data.frame(tx$boot)
colnames(boot_df) <- paste0(colnames(boot_df), "_boot")
rownames(tax_df) <- rownames(boot_df) <- NULL

result <- cbind(ASV = asv_map$ASV, tax_df, boot_df, sequence = asv_map$sequence)
write.table(result, file.path(res_dir, out_file), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "NA")
writeLines(capture.output(sessionInfo()),
           file.path(res_dir, paste0("sessionInfo_taxonomy_", marker, ".txt")))
