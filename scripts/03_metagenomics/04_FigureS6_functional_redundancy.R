# =============================================================================
# 04_FigureS6_functional_redundancy.R
# Figure S6, Table S9 and Table S11 — functional redundancy: Bray–Curtis
# dissimilarity among sites of (A) the gene-encoding genera and (B) the
# functional profiles.
#
# Inputs: data/Metagenoma_funciones_RPKG.txt   (functional profile)
#         data/master_functional_data.tsv      (taxon-resolved RPKG)
#         data/taxon_table.tsv                 (NCBI taxid -> genus ... phylum)
# Output: results/FigureS6.pdf, results/FigureS6.png
#         results/TableS9_pairwise_BC.tsv      (28 site pairs, ΔBC)
#         results/TableS11_jackknife_deltaBC.tsv
#
# Processing (Methods, functional redundancy):
#   Functional BC : site × gene matrix of mean RPKG (mean of the three
#                   metagenomes per site) over all annotated functional genes
#                   EXCEPT the symbiotic-lifestyle genes (transposases,
#                   tetratricopeptide-repeat eukaryotic-like proteins [TTP] and
#                   toxin–antitoxin systems), i.e. 61 genes.
#   Taxonomic BC  : site × genus matrix of RPKG summed over all functional
#                   genes in master_functional_data.tsv (49 genes). Genes whose
#                   seed ortholog has no genus assignment are kept as a single
#                   'Unknown' genus. No transformation.
#   ΔBC           : BC_taxonomic − BC_functional for each of the 28 site pairs.
#   Uncertainty   : leave-one-site-out jackknife of the mean ΔBC.
#
# Usage: Rscript scripts/04_FigureS6_functional_redundancy.R data results
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(readr)
  library(ggplot2); library(patchwork); library(vegan)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else "scripts"
})
source(file.path(script_dir, "utils.R"))
dirs <- get_dirs()

SITE_LABEL <- setNames(sprintf("%s (%s)", SITE_NAME, CLUSTER_ABBREV[SITE_CLUSTER]),
                       SITE_ORDER)

# ── 1. Functional profile: site × gene mean RPKG ─────────────────────────────
func <- read_rpkg(file.path(dirs$data, "Metagenoma_funciones_RPKG.txt"))
meta <- sample_metadata(func)
func_genes <- setdiff(colnames(func), c(META_COLS, SYMBIOTIC_GENES))
func_site <- func[, func_genes] |>
  mutate(site = meta$site) |>
  group_by(site) |>
  summarise(across(everything(), mean), .groups = "drop") |>
  arrange(match(site, SITE_ORDER)) |>
  column_to_rownames("site") |>
  as.matrix()

# ── 2. Taxonomic profile of gene-encoding genera: site × genus RPKG ─────────
master <- read_tsv(file.path(dirs$data, "master_functional_data.tsv"),
                   col_types = cols(taxid = col_integer(), rpkg_mean = col_double(),
                                    .default = col_character()))
taxa   <- read_tsv(file.path(dirs$data, "taxon_table.tsv"),
                   col_types = cols(taxid = col_integer(), .default = col_character()))
tax_site <- master |>
  left_join(taxa, by = "taxid") |>
  mutate(genus = if_else(is.na(genus) | genus == "", "Unknown", genus)) |>
  group_by(site, genus) |>
  summarise(rpkg = sum(rpkg_mean), .groups = "drop") |>
  pivot_wider(names_from = genus, values_from = rpkg, values_fill = 0) |>
  arrange(match(site, SITE_ORDER)) |>
  column_to_rownames("site") |>
  as.matrix()
stopifnot(identical(rownames(tax_site), SITE_ORDER),
          identical(rownames(func_site), SITE_ORDER))

# ── 3. Bray–Curtis, ΔBC and jackknife ────────────────────────────────────────
bc_func <- as.matrix(vegdist(func_site, "bray"))
bc_tax  <- as.matrix(vegdist(tax_site,  "bray"))

idx <- which(lower.tri(bc_tax), arr.ind = TRUE)
pairs <- tibble(site_1 = SITE_ORDER[idx[, "col"]], site_2 = SITE_ORDER[idx[, "row"]],
                BC_taxonomic = bc_tax[idx], BC_functional = bc_func[idx]) |>
  mutate(delta_BC = BC_taxonomic - BC_functional,
         same_cluster = SITE_CLUSTER[site_1] == SITE_CLUSTER[site_2],
         site_1 = SITE_NAME[site_1], site_2 = SITE_NAME[site_2])
write_tsv(mutate(pairs, across(where(is.numeric), \(x) round(x, 4))),
          file.path(dirs$out, "TableS9_pairwise_BC.tsv"))

jk <- bind_rows(lapply(SITE_ORDER, function(s) {
  keep <- setdiff(SITE_ORDER, s)
  bt <- vegdist(tax_site[keep, ], "bray"); bf <- vegdist(func_site[keep, ], "bray")
  tibble(site_removed = SITE_NAME[s], n_pairs = length(bt),
         mean_BC_taxonomic = mean(bt), mean_BC_functional = mean(bf),
         mean_delta_BC = mean(bt - bf), pairs_delta_positive = sum(bt - bf > 0))
}))
n  <- length(SITE_ORDER)
jk_se <- sqrt((n - 1) / n * sum((jk$mean_delta_BC - mean(jk$mean_delta_BC))^2))
jk_out <- bind_rows(
  jk,
  tibble(site_removed = "None (all sites)", n_pairs = nrow(pairs),
         mean_BC_taxonomic = mean(pairs$BC_taxonomic),
         mean_BC_functional = mean(pairs$BC_functional),
         mean_delta_BC = mean(pairs$delta_BC),
         pairs_delta_positive = sum(pairs$delta_BC > 0)))
jk_out$jackknife_SE_mean_delta_BC <- c(rep(NA, n), jk_se)
write_tsv(mutate(jk_out, across(where(is.double), \(x) round(x, 4))),
          file.path(dirs$out, "TableS11_jackknife_deltaBC.tsv"))

# ── 4. Figure S6 ─────────────────────────────────────────────────────────────
bc_panel <- function(bc, tag, title, limits, legend = TRUE) {
  ord <- SITE_ORDER
  df <- as.data.frame(bc) |>
    rownames_to_column("s1") |>
    pivot_longer(-s1, names_to = "s2", values_to = "bc") |>
    filter(match(s2, ord) < match(s1, ord)) |>          # lower triangle
    mutate(s1 = factor(s1, levels = rev(ord)), s2 = factor(s2, levels = ord))
  bx <- tibble(site = ord, pos = seq_along(ord), cl = SITE_CLUSTER[ord]) |>
    group_by(cl) |> summarise(lo = min(pos) - 0.5, hi = max(pos) + 0.5, .groups = "drop")
  by <- tibble(site = rev(ord), pos = seq_along(ord), cl = SITE_CLUSTER[rev(ord)]) |>
    group_by(cl) |> summarise(lo = min(pos) - 0.5, hi = max(pos) + 0.5, .groups = "drop")
  ggplot(df, aes(s2, s1, fill = bc)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f", bc), colour = bc > 0.8 | bc < 0.15), size = 1.9,
              show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey20")) +
    annotate("segment", x = bx$lo, xend = bx$hi, y = 0.3, yend = 0.3,
             colour = CLUSTER_COLORS[bx$cl], linewidth = 2) +
    annotate("segment", x = 0.3, xend = 0.3, y = by$lo, yend = by$hi,
             colour = CLUSTER_COLORS[by$cl], linewidth = 2) +
    scale_fill_distiller(palette = "RdBu", direction = -1, limits = limits,
                         breaks = seq(0, 1, 0.25), name = "Bray\u2013Curtis\ndissimilarity",
                         guide = if (legend) guide_colourbar(barwidth = 0.5, barheight = 3.5)
                                 else "none") +
    scale_x_discrete(labels = function(x) SITE_LABEL[x], drop = FALSE,
                     expand = expansion(add = c(0.7, 0.4))) +
    scale_y_discrete(labels = function(x) SITE_LABEL[x], drop = FALSE,
                     expand = expansion(add = c(0.7, 0.4))) +
    labs(x = NULL, y = NULL, tag = tag, title = title) +
    coord_fixed() +
    theme_classic(base_size = 7) +
    theme(plot.tag = element_text(face = "bold", size = 8),
          plot.title = element_text(size = 7, hjust = 0.5),
          axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5, colour = "black"),
          axis.text.y = element_text(size = 6.5, colour = "black"),
          axis.line = element_blank(), axis.ticks = element_blank(),
          legend.title = element_text(size = 6.5, face = "bold"),
          legend.text = element_text(size = 6),
          panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.4))
}
lims <- c(0, ceiling(max(pairs$BC_taxonomic, pairs$BC_functional) * 10) / 10)
fig <- bc_panel(bc_tax, "A", "Gene-encoding genera", lims, legend = FALSE) +
       bc_panel(bc_func, "B", "Functional profiles", lims) +
       plot_layout(guides = "collect")
ggsave(file.path(dirs$out, "FigureS6.pdf"), fig, width = 16, height = 9,
       units = "cm", device = cairo_pdf)
ggsave(file.path(dirs$out, "FigureS6.png"), fig, width = 16, height = 9,
       units = "cm", dpi = 300, bg = "white")

write_session_info(dirs$out, "04_FigureS6")
message(sprintf("Genera in taxonomic profile: %d | functional genes: %d",
                ncol(tax_site), ncol(func_site)))
message(sprintf("Mean BC: functional = %.3f, gene-encoding genera = %.3f",
                mean(pairs$BC_functional), mean(pairs$BC_taxonomic)))
message(sprintf("Mean ΔBC = %.3f (jackknife SE = %.3f); ΔBC > 0 in %d of %d pairs",
                mean(pairs$delta_BC), jk_se, sum(pairs$delta_BC > 0), nrow(pairs)))
message(sprintf("Jackknife: mean ΔBC range %.3f–%.3f; minimum pairs with ΔBC > 0: %d of 21",
                min(jk$mean_delta_BC), max(jk$mean_delta_BC), min(jk$pairs_delta_positive)))
