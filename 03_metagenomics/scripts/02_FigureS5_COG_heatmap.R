# =============================================================================
# 02_FigureS5_COG_heatmap.R
# Figure S5 and Table S7 — COG functional categories in the 24 bacterial
# metagenomes.
#
# Input : data/Metagenoma_COG_reads.txt  (24 metagenomes x 24 COG categories,
#         number of reads assigned to each category)
# Output: results/FigureS5.pdf, results/FigureS5.png
#         results/TableS7_COG_relative_abundance.tsv
#
# Processing:
#   * reads converted to relative abundance (% of COG-assigned reads per
#     metagenome), the metric reported in Results (e.g. 'Function unknown',
#     16 ± 3 %). Total COG-assigned reads differ ~36-fold among metagenomes,
#     so raw counts are not comparable across samples.
#   * colour on a log10 scale; samples clustered by UPGMA on Bray–Curtis
#     dissimilarities of the relative abundances; categories ordered by mean
#     relative abundance.
#
# Usage: Rscript scripts/02_FigureS5_COG_heatmap.R data results
# =============================================================================

suppressPackageStartupMessages({
  library(ComplexHeatmap); library(circlize); library(grid); library(vegan)
})
script_dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else "scripts"
})
source(file.path(script_dir, "utils.R"))
dirs <- get_dirs()

FONTSIZE <- 7
FIG_W <- 9; FIG_H <- 6.6

# ── Data ─────────────────────────────────────────────────────────────────────
cog  <- read.delim(file.path(dirs$data, "Metagenoma_COG_reads.txt"),
                   check.names = FALSE, stringsAsFactors = FALSE)
meta <- sample_metadata(cog)
reads <- as.matrix(cog[, setdiff(colnames(cog), META_COLS)])
rownames(reads) <- meta$label

rel <- 100 * reads / rowSums(reads)
rel <- rel[, order(colMeans(rel), decreasing = TRUE)]

# ── Table S7 ─────────────────────────────────────────────────────────────────
tab <- data.frame(
  COG_category = colnames(rel),
  mean_pct = round(colMeans(rel), 2), sd_pct = round(apply(rel, 2, sd), 2),
  min_pct  = round(apply(rel, 2, min), 3), max_pct = round(apply(rel, 2, max), 2),
  check.names = FALSE)
write.table(tab, file.path(dirs$out, "TableS7_COG_relative_abundance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(sample = cog$sample, round(rel, 4)),
            file.path(dirs$out, "TableS7_COG_relative_abundance_per_sample.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ── Heatmap ──────────────────────────────────────────────────────────────────
row_hc  <- hclust(vegdist(rel, method = "bray"), method = "average")
col_fun <- colorRamp2(log10(c(0.001, 0.01, 0.1, 1, 10, 25)),
                      c("#f7fcfd", "#e0ecf4", "#bfd3e6", "#8c96c6", "#88419d", "#4d004b"))
lgd_title <- gpar(fontsize = FONTSIZE, fontface = "bold")
lgd_lab   <- gpar(fontsize = FONTSIZE - 1)

row_anno <- rowAnnotation(
  Morphotype = meta$morphotype, `Genetic cluster` = meta$cluster,
  col = list(Morphotype = MORPHO_COLORS, `Genetic cluster` = CLUSTER_COLORS),
  annotation_name_gp = gpar(fontsize = FONTSIZE),
  simple_anno_size = unit(3, "mm"), gap = unit(1, "mm"), show_legend = FALSE)

legends <- list(
  Legend(title = "Morphotype", labels = names(MORPHO_COLORS),
         legend_gp = gpar(fill = MORPHO_COLORS), title_gp = lgd_title,
         labels_gp = gpar(fontsize = FONTSIZE - 1, fontface = "italic")),
  Legend(title = "Genetic cluster",
         labels = sprintf("%s (%s)", CLUSTER_ORDER, CLUSTER_ABBREV[CLUSTER_ORDER]),
         legend_gp = gpar(fill = CLUSTER_COLORS[CLUSTER_ORDER]),
         title_gp = lgd_title, labels_gp = lgd_lab))

ht <- Heatmap(
  log10(rel), name = "relab", col = col_fun,
  cluster_rows = row_hc, cluster_columns = FALSE,
  row_dend_side = "right", row_dend_width = unit(18, "mm"),
  row_names_side = "left", row_names_gp = gpar(fontsize = FONTSIZE),
  column_labels = sub("^([A-Z])-", "\\1 \u2013 ", colnames(rel)),
  column_names_gp = gpar(fontsize = FONTSIZE - 1), column_names_rot = 50,
  rect_gp = gpar(col = "white", lwd = 0.4),
  cell_fun = function(j, i, x, y, w, h, fill) {
    v <- rel[i, j]
    if (v >= 1) grid.text(sprintf("%.0f", v), x, y,
                          gp = gpar(fontsize = 4.5, col = ifelse(v >= 8, "white", "grey15")))
  },
  right_annotation = row_anno,
  heatmap_legend_param = list(title = "Relative\nabundance (%)",
                              at = log10(c(0.001, 0.01, 0.1, 1, 10)),
                              labels = c("0.001", "0.01", "0.1", "1", "10"),
                              title_gp = lgd_title, labels_gp = lgd_lab,
                              legend_height = unit(25, "mm")),
  width = unit(4.2 * ncol(rel), "mm"), height = unit(3.6 * nrow(rel), "mm"))

draw_figure <- function() {
  draw(ht, heatmap_legend_side = "left", annotation_legend_side = "left",
       annotation_legend_list = legends, merge_legend = TRUE,
       padding = unit(c(8, 4, 4, 4), "mm"))
  decorate_row_dend("relab", {
    at <- pretty(c(0, max(row_hc$height)), n = 3)
    grid.xaxis(at = at[at <= max(row_hc$height)],
               gp = gpar(fontsize = FONTSIZE - 2, lwd = 0.5))
    grid.text("Bray\u2013Curtis", y = unit(-7, "mm"), gp = gpar(fontsize = FONTSIZE - 1.5))
  })
}
cairo_pdf(file.path(dirs$out, "FigureS5.pdf"), width = FIG_W, height = FIG_H)
draw_figure(); invisible(dev.off())
png(file.path(dirs$out, "FigureS5.png"), width = FIG_W, height = FIG_H,
    units = "in", res = 300)
draw_figure(); invisible(dev.off())

write_session_info(dirs$out, "02_FigureS5")
message("Top five COG categories (mean ± SD, % of COG-assigned reads):")
for (k in 1:5) message(sprintf("  %-60s %5.1f ± %.1f", tab$COG_category[k],
                               tab$mean_pct[k], tab$sd_pct[k]))
