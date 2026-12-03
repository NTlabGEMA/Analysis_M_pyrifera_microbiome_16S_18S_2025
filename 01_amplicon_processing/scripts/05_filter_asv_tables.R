#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 05_filter_asv_tables.R
# NOTE ON PROVENANCE: these filters were originally applied manually in Excel
# to the ASV and taxonomy tables produced by 03_dada2.R and 04_taxonomy.R. This
# script implements the same criteria described in the Methods so that the step
# can be reproduced and audited; the tables used in the manuscript are those
# obtained in Excel.
#
# Post-DADA2 filtering described in the Methods (base R only):
#   16S: remove ASVs assigned to chloroplast / mitochondria;
#        remove ASVs with < 10 sequences in total.
#   18S: remove ASVs assigned to the taxa listed in REMOVE_18S (metazoans,
#        plants, seaweeds);
#        remove ASVs with < 5 sequences in total;
#        remove samples with < 5 ASVs after the previous steps.
# It also writes a taxonomy table where unassigned ranks are labelled
# "<lowest assigned rank>-NA" (e.g. "Gammaproteobacteria-NA").
#
# Usage:
#   Rscript 05_filter_asv_tables.R <16S|18S> <out_dir> [blast_refined_taxonomy.tsv]
# Input  (in <out_dir>/results): ASV_table_nochim.tsv and taxonomy_*.tsv
# Output (in <out_dir>/results): ASV_table_filtered_<marker>.tsv,
#   taxonomy_filtered_<marker>.tsv, taxonomy_filtered_labeled_<marker>.tsv,
#   filter_summary_<marker>.tsv, removed_taxonomic_<marker>.tsv,
#   samples_removed_<marker>.tsv
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 05_filter_asv_tables.R <16S|18S> <out_dir> [blast_refined_taxonomy.tsv]")
marker  <- args[1]
res_dir <- file.path(args[2], "results")
blast_file <- if (length(args) >= 3) args[3] else NULL
if (!marker %in% c("16S", "18S")) stop("Marker must be 16S or 18S")

# ---- Parameters (edit to match the criteria used in the manuscript) -----
MIN_ASV_TOTAL       <- c("16S" = 10, "18S" = 5)   # ASVs with fewer total sequences are removed
MIN_ASVS_PER_SAMPLE <- c("16S" = NA, "18S" = 5)   # samples with fewer ASVs are removed (NA = not applied)
MIN_SEQS_PER_SAMPLE <- c("16S" = NA, "18S" = NA)  # samples with fewer sequences are removed (NA = not applied)
DROP_EMPTY_ASVS     <- FALSE                      # drop ASVs with 0 reads after sample removal

# 18S groups to discard (metazoans, plants, seaweeds). A name matches if it
# appears in ANY taxonomic rank of the PR2 assignment. Fill in the exact taxa
# used in the analysis (and state them in the Methods). While all three are
# empty the script writes taxa_overview_18S.tsv (reads per Division/Class) and stops.
REMOVE_18S <- list(
  metazoa = character(0),   # e.g. c("Metazoa")
  plants  = character(0),
  seaweed = character(0)
)

# Optional: text file (one ASV id per line) with the ASVs kept in the Excel
# analysis, to compare against this script's result. NULL = skip.
EXCEL_ASV_LIST <- NULL

# ---- Helpers ---------------------------------------------------------
in_any_rank <- function(tax, ranks, taxa) {
  Reduce(`|`, lapply(ranks, function(r) tax[[r]] %in% taxa))
}
step_log <- function(step, counts) {
  data.frame(step = step, ASVs = nrow(counts), reads = sum(counts),
             samples = ncol(counts), stringsAsFactors = FALSE)
}
label_na <- function(tax, ranks) {
  last <- ifelse(is.na(tax[[ranks[1]]]), "Unassigned", tax[[ranks[1]]])
  tax[[ranks[1]]] <- last
  for (r in ranks[-1]) {
    fill <- ifelse(grepl("-NA$", last), last, paste0(last, "-NA"))
    cur  <- ifelse(is.na(tax[[r]]), fill, tax[[r]])
    tax[[r]] <- cur
    last <- cur
  }
  tax
}

# ---- Read inputs -----------------------------------------------------
tax_file <- if (marker == "16S") "taxonomy_silva138.1.tsv" else "taxonomy_pr2.tsv"
counts <- read.delim(file.path(res_dir, "ASV_table_nochim.tsv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
tax    <- read.delim(file.path(res_dir, tax_file), check.names = FALSE,
                     stringsAsFactors = FALSE, na.strings = c("NA", ""))
stopifnot(identical(counts$ASV, tax$ASV))
rownames(counts) <- counts$ASV
counts <- as.matrix(counts[, setdiff(colnames(counts), "ASV"), drop = FALSE])
ranks <- setdiff(colnames(tax), c("ASV", "sequence"))
ranks <- ranks[!grepl("_boot$", ranks)]

summ <- list(step_log("start (after chimera removal)", counts))

# ---- 1. Taxonomic filter ------------------------------------------------
if (marker == "16S") {
  drop_tax <- (tax$Order %in% "Chloroplast") | (tax$Family %in% "Mitochondria")
} else {
  if (all(lengths(REMOVE_18S) == 0)) {
    cols <- intersect(c("Division", "Class"), ranks)
    ov <- aggregate(list(reads = rowSums(counts)), by = tax[cols], FUN = sum)
    ov$ASVs <- as.vector(table(do.call(paste, c(tax[cols], sep = "|")))[
      do.call(paste, c(ov[cols], sep = "|"))])
    ov <- ov[order(-ov$reads), ]
    write.table(ov, file.path(res_dir, "taxa_overview_18S.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE, na = "NA")
    stop("REMOVE_18S is empty. See taxa_overview_18S.tsv and define the taxa to remove.")
  }
  drop_tax <- Reduce(`|`, lapply(REMOVE_18S, function(x) in_any_rank(tax, ranks, x)))
}
removed <- cbind(tax[drop_tax, c("ASV", ranks), drop = FALSE],
                 reads = rowSums(counts[drop_tax, , drop = FALSE]))
write.table(removed, file.path(res_dir, paste0("removed_taxonomic_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
keep <- !drop_tax
counts <- counts[keep, , drop = FALSE]; tax <- tax[keep, , drop = FALSE]
summ[[length(summ) + 1]] <- step_log(
  if (marker == "16S") "remove chloroplast and mitochondria"
  else "remove metazoa, plants and seaweed", counts)

# ---- 2. Minimum total abundance per ASV ---------------------------------
keep <- rowSums(counts) >= MIN_ASV_TOTAL[[marker]]
counts <- counts[keep, , drop = FALSE]; tax <- tax[keep, , drop = FALSE]
summ[[length(summ) + 1]] <- step_log(
  paste0("remove ASVs with < ", MIN_ASV_TOTAL[[marker]], " sequences in total"), counts)

# ---- 3. Sample filters ----------------------------------------------------
sample_stats <- data.frame(sample = colnames(counts),
                           n_ASVs = colSums(counts > 0),
                           n_seqs = colSums(counts), stringsAsFactors = FALSE)
drop_s <- rep(FALSE, ncol(counts))
if (!is.na(MIN_ASVS_PER_SAMPLE[[marker]])) {
  drop_s <- drop_s | sample_stats$n_ASVs < MIN_ASVS_PER_SAMPLE[[marker]]
}
if (!is.na(MIN_SEQS_PER_SAMPLE[[marker]])) {
  drop_s <- drop_s | sample_stats$n_seqs < MIN_SEQS_PER_SAMPLE[[marker]]
}
write.table(sample_stats[drop_s, , drop = FALSE],
            file.path(res_dir, paste0("samples_removed_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
counts <- counts[, !drop_s, drop = FALSE]
summ[[length(summ) + 1]] <- step_log("remove samples below the sample thresholds", counts)

if (DROP_EMPTY_ASVS) {
  keep <- rowSums(counts) > 0
  counts <- counts[keep, , drop = FALSE]; tax <- tax[keep, , drop = FALSE]
  summ[[length(summ) + 1]] <- step_log("drop ASVs with no reads left", counts)
} else {
  message("ASVs with 0 reads after sample removal (kept): ", sum(rowSums(counts) == 0))
}

# ---- 3b. Manual BLAST refinement (optional) -------------------------------
# Methods: ASVs unassigned at species level were aligned with blastn against nr
# (release 256; uncultured/environmental hits excluded; top 5 hits with >= 80%
# identity; lowest rank shared by all hits). Supply the result as a TSV with an
# "ASV" column plus the rank columns to update (empty = leave unchanged).
if (!is.null(blast_file)) {
  ref <- read.delim(blast_file, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  ref <- ref[ref$ASV %in% tax$ASV, , drop = FALSE]
  idx <- match(ref$ASV, tax$ASV)
  for (r in intersect(ranks, colnames(ref))) {
    ok <- !is.na(ref[[r]])
    tax[[r]][idx[ok]] <- ref[[r]][ok]
  }
  message("ASVs updated from the BLAST refinement table: ", nrow(ref))
}

# ---- 4. Write results -----------------------------------------------------
summary_tab <- do.call(rbind, summ)
print(summary_tab, row.names = FALSE)
write.table(summary_tab, file.path(res_dir, paste0("filter_summary_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(ASV = rownames(counts), counts, check.names = FALSE),
            file.path(res_dir, paste0("ASV_table_filtered_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tax, file.path(res_dir, paste0("taxonomy_filtered_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(label_na(tax, ranks),
            file.path(res_dir, paste0("taxonomy_filtered_labeled_", marker, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- 5. Optional comparison with the Excel result -------------------------
if (!is.null(EXCEL_ASV_LIST)) {
  excel_ids  <- toupper(trimws(readLines(EXCEL_ASV_LIST)))
  script_ids <- toupper(rownames(counts))
  message("ASVs kept in Excel: ", length(excel_ids), " | in script: ", length(script_ids))
  message("Only in Excel: ", length(setdiff(excel_ids, script_ids)),
          " | only in script: ", length(setdiff(script_ids, excel_ids)))
}
writeLines(capture.output(sessionInfo()),
           file.path(res_dir, paste0("sessionInfo_filter_", marker, ".txt")))
