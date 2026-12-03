# =============================================================================
# 05_gene_encoding_taxa.R
# Table S10 — taxonomic contributors to each functional gene.
#
# Inputs: data/master_functional_data.tsv, data/taxon_table.tsv
# Output: results/TableS10_gene_encoding_genera.tsv
#         results/TableS10_gene_encoding_genera_by_site.tsv
#
# For every gene, the RPKG of each genus is summed across sites and expressed
# as the percentage of that gene's total RPKG. The five main genera per gene
# are reported together with the number of sites (of 8) where each was
# detected. The same calculation is also reported per functional group
# (e.g. Vit_B12) and per site.
#
# Usage: Rscript scripts/05_gene_encoding_taxa.R data results
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else "scripts"
})
source(file.path(script_dir, "utils.R"))
dirs <- get_dirs()
TOP_N <- 5

master <- read_tsv(file.path(dirs$data, "master_functional_data.tsv"),
                   col_types = cols(taxid = col_integer(), rpkg_mean = col_double(),
                                    .default = col_character()))
taxa   <- read_tsv(file.path(dirs$data, "taxon_table.tsv"),
                   col_types = cols(taxid = col_integer(), .default = col_character()))
d <- master |>
  left_join(taxa, by = "taxid") |>
  mutate(genus = if_else(is.na(genus) | genus == "", "Unknown", genus))

contrib <- function(df, level_col, level_type) {
  df |>
    mutate(level = .data[[level_col]]) |>
    group_by(level, genus) |>
    summarise(phylum  = first(na.omit(phylum)),
              rpkg    = sum(rpkg_mean),
              n_sites = n_distinct(site), .groups = "drop_last") |>   # grouped by level
    mutate(pct_of_level = 100 * rpkg / sum(rpkg)) |>
    slice_max(pct_of_level, n = TOP_N, with_ties = FALSE) |>
    ungroup() |>
    mutate(level_type = level_type, rpkg = round(rpkg, 4),
           pct_of_level = round(pct_of_level, 1)) |>
    relocate(level_type, level)
}
by_group <- contrib(d, "functional_group", "functional_group")
by_gene  <- contrib(d, "gene", "gene")
write_tsv(bind_rows(by_group, by_gene), file.path(dirs$out, "TableS10_gene_encoding_genera.tsv"))

by_site <- d |>
  group_by(site, gene, genus) |>
  summarise(rpkg = sum(rpkg_mean), .groups = "drop_last") |>
  mutate(pct_of_gene_in_site = round(100 * rpkg / sum(rpkg), 1)) |>
  slice_max(pct_of_gene_in_site, n = TOP_N, with_ties = FALSE) |>
  ungroup() |>
  mutate(site_name = SITE_NAME[site], rpkg = round(rpkg, 4)) |>
  arrange(match(site, SITE_ORDER), gene, desc(pct_of_gene_in_site))
write_tsv(by_site, file.path(dirs$out, "TableS10_gene_encoding_genera_by_site.tsv"))

write_session_info(dirs$out, "05_taxa")
top1 <- function(x) { r <- x[which.max(x$pct_of_level), ]; sprintf("%s (%.1f %%, %d sites)", r$genus, r$pct_of_level, r$n_sites) }
message("Main genus for GH29: ", top1(filter(by_gene, level == "GH29")))
message("Main genus for vitamin B12 genes: ", top1(filter(by_group, level == "Vit_B12")))
