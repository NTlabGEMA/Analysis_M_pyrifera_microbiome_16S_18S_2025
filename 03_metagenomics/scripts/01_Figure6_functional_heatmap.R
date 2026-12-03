# =============================================================================
# 01_Figure6_functional_heatmap.R
# Figure 6 — Specific functions related to nutrient acquisition and symbiont
# lifestyle in the bacterial communities associated with M. pyrifera.
#
# Input : data/Metagenoma_funciones_RPKG.txt  (24 metagenomes x 64 genes, RPKG)
# Output: results/Figure6.pdf, results/Figure6.png
#
# Processing (Methods, "Metagenomic analysis"):
#   * values shown as log2(RPKG + 0.001); RPKG = 0 is drawn in gray (absence)
#   * samples clustered by UPGMA (average linkage) on Manhattan distances
#     (vegan::vegdist) computed on log2(RPKG + 0.001)
#   * genes kept in a fixed order and grouped by functional category
#
# Usage (from the metagenomics/ folder):
#   Rscript scripts/01_Figure6_functional_heatmap.R data results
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

# ── Parameters ───────────────────────────────────────────────────────────────
PSEUDOCOUNT  <- 0.001
DIST_METHOD  <- "manhattan"
LINKAGE      <- "average"      # UPGMA
FONTSIZE     <- 7
FIG_W <- 11; FIG_H <- 6.2      # inches

# ── Data ─────────────────────────────────────────────────────────────────────
func <- read_rpkg(file.path(dirs$data, "Metagenoma_funciones_RPKG.txt"))
meta <- sample_metadata(func)
rpkg <- as.matrix(func[, setdiff(colnames(func), META_COLS)])
rownames(rpkg) <- meta$label

mat_clust <- log2(rpkg + PSEUDOCOUNT)      # used for clustering
mat_viz   <- mat_clust
mat_viz[rpkg == 0] <- NA                   # absence -> gray

# ── Functional groups (column order of the input table) ──────────────────────
GROUPS <- list(
  "Nitrogen metabolism"   = c("nirB", "napA", "napB", "narGZ", "nifH", "ureA"),
  "Alkaline phosphatase"  = c("phoA", "PhoD"),
  "Laminarin degradation" = c("GH141", "GH29", "GH95"),
  "Alginate degradation"  = c("PL6", "PL7", "PL17", "PL14", "PL18", "PL15", "PL5"),
  "Vit B12 anaerobic"     = c("cbiA", "cbiC", "cbiET", "cbiF", "cbiH", "cbiL"),
  "Vit B12 aerobic"       = c("cobS", "cobA", "cobB", "cobH", "cobH-2", "cobI",
                              "cobJ", "cobK", "cobL", "cobL1", "cobM", "cobT"),
  "Vit B7 (biotin)"       = c("bioA", "bioB", "bioC", "bioD", "bioF", "bioH"),
  "Vit B5 (pantothenate)" = c("PANB", "panB", "PANC", "panC", "panD", "panE"),
  "Vit B2 (riboflavin)"   = c("ribA", "ribB", "ribC", "ribD", "ribE", "ribF",
                              "ribG", "ribH"),
  "Vit B1 (thiamine)"     = c("thiC", "thiD", "thiE", "thiL", "thiM"),
  "Symbiotic lifestyle"   = SYMBIOTIC_GENES
)
GROUP_COLORS <- c(
  "Nitrogen metabolism" = "#2166ac", "Alkaline phosphatase" = "#4393c3",
  "Laminarin degradation" = "#74add1", "Alginate degradation" = "#abd9e9",
  "Vit B12 anaerobic" = "#fdae61", "Vit B12 aerobic" = "#fee090",
  "Vit B7 (biotin)" = "#f46d43", "Vit B5 (pantothenate)" = "#d73027",
  "Vit B2 (riboflavin)" = "#a50026", "Vit B1 (thiamine)" = "#762a83",
  "Symbiotic lifestyle" = "#1b7837"
)
gene2group <- setNames(rep(names(GROUPS), lengths(GROUPS)), unlist(GROUPS))
missing <- setdiff(colnames(rpkg), names(gene2group))
if (length(missing)) stop("Genes without functional group: ", paste(missing, collapse = ", "))

col_group <- gene2group[colnames(rpkg)]
col_split <- factor(col_group, levels = names(GROUPS))

col_labels <- sub("T-A_system", "T-A system", colnames(rpkg))
col_face   <- ifelse(grepl("^(GH|PL)[0-9]+$", colnames(rpkg)) |
                     colnames(rpkg) %in% SYMBIOTIC_GENES, "plain", "italic")

# ── Clustering ───────────────────────────────────────────────────────────────
row_hc <- hclust(vegdist(mat_clust, method = DIST_METHOD), method = LINKAGE)

# ── Annotations and legends ──────────────────────────────────────────────────
col_fun <- colorRamp2(c(-10, -5, 0, 5, 10),
                      c("#08519c", "#6baed6", "#f7f7f7", "#9e9ac8", "#54278f"))
NA_COL  <- "#bdbdbd"
lgd_title <- gpar(fontsize = FONTSIZE, fontface = "bold")
lgd_lab   <- gpar(fontsize = FONTSIZE - 1)

top_anno <- HeatmapAnnotation(
  `Functional group` = col_group, col = list(`Functional group` = GROUP_COLORS),
  annotation_name_side = "left", annotation_name_gp = gpar(fontsize = FONTSIZE),
  simple_anno_size = unit(3, "mm"), show_legend = FALSE)

row_anno <- rowAnnotation(
  Morphotype = meta$morphotype, `Genetic cluster` = meta$cluster,
  col = list(Morphotype = MORPHO_COLORS, `Genetic cluster` = CLUSTER_COLORS),
  annotation_name_gp = gpar(fontsize = FONTSIZE),
  simple_anno_size = unit(3, "mm"), gap = unit(1, "mm"), show_legend = FALSE)

legends <- list(
  Legend(title = "Functional group", labels = names(GROUPS),
         legend_gp = gpar(fill = GROUP_COLORS[names(GROUPS)]),
         title_gp = lgd_title, labels_gp = lgd_lab),
  Legend(title = "Morphotype", labels = names(MORPHO_COLORS),
         legend_gp = gpar(fill = MORPHO_COLORS), title_gp = lgd_title,
         labels_gp = gpar(fontsize = FONTSIZE - 1, fontface = "italic")),
  Legend(title = "Genetic cluster",
         labels = sprintf("%s (%s)", CLUSTER_ORDER, CLUSTER_ABBREV[CLUSTER_ORDER]),
         legend_gp = gpar(fill = CLUSTER_COLORS[CLUSTER_ORDER]),
         title_gp = lgd_title, labels_gp = lgd_lab),
  Legend(labels = "Absent (RPKG = 0)", legend_gp = gpar(fill = NA_COL),
         labels_gp = lgd_lab)
)

# ── Heatmap ──────────────────────────────────────────────────────────────────
ht <- Heatmap(
  mat_viz, name = "log2RPKG", col = col_fun, na_col = NA_COL,
  cluster_rows = row_hc, cluster_columns = FALSE,
  column_split = col_split, column_gap = unit(0.8, "mm"), column_title = NULL,
  row_dend_side = "right", row_dend_width = unit(18, "mm"),
  row_names_side = "left", row_names_gp = gpar(fontsize = FONTSIZE),
  column_labels = col_labels,
  column_names_gp = gpar(fontsize = FONTSIZE - 1.5, fontface = col_face),
  rect_gp = gpar(col = "white", lwd = 0.3),
  top_annotation = top_anno, right_annotation = row_anno,
  heatmap_legend_param = list(title = expression(log[2]~"RPKG"),
                              at = c(-10, -5, 0, 5, 10),
                              title_gp = lgd_title, labels_gp = lgd_lab,
                              legend_height = unit(25, "mm")),
  width = unit(2.4 * ncol(mat_viz), "mm"), height = unit(3.4 * nrow(mat_viz), "mm")
)

draw_figure <- function() {
  draw(ht, heatmap_legend_side = "left", annotation_legend_side = "left",
       annotation_legend_list = legends, merge_legend = TRUE,
       padding = unit(c(8, 4, 4, 4), "mm"))
  decorate_row_dend("log2RPKG", {       # native x scale = tree height
    at <- pretty(c(0, max(row_hc$height)), n = 3)
    grid.xaxis(at = at[at <= max(row_hc$height)],
               gp = gpar(fontsize = FONTSIZE - 2, lwd = 0.5))
    grid.text("Manhattan distance", y = unit(-7, "mm"),
              gp = gpar(fontsize = FONTSIZE - 1.5))
  })
}
cairo_pdf(file.path(dirs$out, "Figure6.pdf"), width = FIG_W, height = FIG_H)
draw_figure(); invisible(dev.off())
png(file.path(dirs$out, "Figure6.png"), width = FIG_W, height = FIG_H,
    units = "in", res = 300)
draw_figure(); invisible(dev.off())

write_session_info(dirs$out, "01_Figure6")
message(sprintf("Figure 6: %d metagenomes x %d genes; %d absent cells (gray).",
                nrow(rpkg), ncol(rpkg), sum(rpkg == 0)))
