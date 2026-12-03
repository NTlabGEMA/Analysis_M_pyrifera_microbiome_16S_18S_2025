# =============================================================================
# 03_functional_profile_statistics.R
# Table S8 and the ANOSIM / PERMANOVA tests on the metagenomic functional
# profiles (Results, "Main predicted bacterial functions of the M. pyrifera
# holobiont").
#
# Input : data/Metagenoma_funciones_RPKG.txt
# Output: results/functional_ANOSIM_PERMANOVA.tsv
#         results/TableS8_gene_RPKG_by_site.tsv
#         results/TableS8_gene_RPKG_by_cluster.tsv
#
# Processing:
#   * Bray–Curtis dissimilarities between the 24 metagenomes computed on
#     untransformed RPKG of all 64 genes (including the symbiotic-lifestyle
#     genes).
#   * ANOSIM and PERMANOVA (adonis2), one model per factor (morphotype,
#     genetic cluster, site), 9,999 permutations, fixed seed.
#   * Per-gene mean ± SD RPKG and prevalence (number of metagenomes with
#     RPKG > 0) by site and by genetic cluster.
#
# Usage: Rscript scripts/03_functional_profile_statistics.R data results
# =============================================================================

suppressPackageStartupMessages(library(vegan))
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else "scripts"
})
source(file.path(script_dir, "utils.R"))
dirs <- get_dirs()

N_PERM <- 9999
SEED   <- 123

func <- read_rpkg(file.path(dirs$data, "Metagenoma_funciones_RPKG.txt"))
meta <- sample_metadata(func)
rpkg <- as.matrix(func[, setdiff(colnames(func), META_COLS)])
rownames(rpkg) <- meta$sample
meta$site    <- factor(meta$site, levels = SITE_ORDER)
meta$cluster <- factor(meta$cluster, levels = CLUSTER_ORDER)
meta$morphotype <- factor(meta$morphotype)

# ── ANOSIM and PERMANOVA ─────────────────────────────────────────────────────
bc <- vegdist(rpkg, method = "bray")
factors <- c(Morphotype = "morphotype", `Genetic cluster` = "cluster", Site = "site")

res <- do.call(rbind, lapply(names(factors), function(lbl) {
  g <- meta[[factors[[lbl]]]]
  set.seed(SEED); an <- anosim(bc, g, permutations = N_PERM)
  set.seed(SEED); pm <- adonis2(bc ~ g, permutations = N_PERM)
  data.frame(factor = lbl, n_groups = nlevels(g),
             ANOSIM_R = round(an$statistic, 3), ANOSIM_p = an$signif,
             PERMANOVA_F = round(pm$F[1], 3), PERMANOVA_R2 = round(pm$R2[1], 3),
             PERMANOVA_p = pm$`Pr(>F)`[1], permutations = N_PERM,
             check.names = FALSE)
}))
write.table(res, file.path(dirs$out, "functional_ANOSIM_PERMANOVA.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── Table S8: per-gene summaries ─────────────────────────────────────────────
summarise_by <- function(group, levels) {
  out <- lapply(levels, function(l) {
    x <- rpkg[group == l, , drop = FALSE]
    data.frame(group = l, gene = colnames(x),
               mean_RPKG = round(colMeans(x), 4),
               sd_RPKG   = round(apply(x, 2, sd), 4),
               n_detected = colSums(x > 0), n_metagenomes = nrow(x),
               row.names = NULL)
  })
  do.call(rbind, out)
}
by_site <- summarise_by(as.character(meta$site), SITE_ORDER)
by_site$site_name <- SITE_NAME[by_site$group]
by_clus <- summarise_by(as.character(meta$cluster), CLUSTER_ORDER)
write.table(by_site, file.path(dirs$out, "TableS8_gene_RPKG_by_site.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(by_clus, file.path(dirs$out, "TableS8_gene_RPKG_by_cluster.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Symbiotic-lifestyle genes summed per metagenome, summarised by cluster
sym <- rowSums(rpkg[, SYMBIOTIC_GENES])
sym_cl <- tapply(sym, meta$cluster, function(v) sprintf("%.1f ± %.1f", mean(v), sd(v)))

write_session_info(dirs$out, "03_statistics")
message("ANOSIM (Bray–Curtis, untransformed RPKG, 64 genes):")
for (i in seq_len(nrow(res)))
  message(sprintf("  %-16s R = %6.3f  p = %.4f", res$factor[i], res$ANOSIM_R[i], res$ANOSIM_p[i]))
message("Symbiotic-lifestyle genes (RPKG per metagenome): ",
        paste(names(sym_cl), sym_cl, sep = " ", collapse = "; "))
