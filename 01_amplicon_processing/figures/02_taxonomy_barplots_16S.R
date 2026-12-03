#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 02_taxonomy_barplots_16S.R
# Taxonomic composition of the 16S rRNA gene dataset per sampling site:
#   (1) bacterial classes (all ASVs)
#   (2) Proteobacteria families (composition within Proteobacteria)
#   (3) Bacteroidia families (composition within Bacteroidia)
# Counts are the sum of all samples of each site (01_make_site_tables.R).
# Classes below CLASS_MIN_ABUND (% in a site) are pooled in one category.
#
# Usage:
#   Rscript 02_taxonomy_barplots_16S.R [input_dir] [palette_dir] [output_dir]
# Defaults: data/figure_inputs, data/palettes, figures_out
# Palette file: <palette_dir>/colors_class.xlsx with sheets "1%" (class),
#   "fam_proteo_1%" and "family_bacteroidia" (columns <rank>, color_name)
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
in_dir  <- if (length(args) >= 1) args[1] else "data/figure_inputs"
pal_dir <- if (length(args) >= 2) args[2] else "data/palettes"
out_dir <- if (length(args) >= 3) args[3] else "figures_out"

this_file  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(this_file)) dirname(sub("^--file=", "", this_file[1])) else "."
source(file.path(script_dir, "plot_helpers.R"))

CLASS_MIN_ABUND <- 1      # % of the site; classes below are pooled
palette_file <- file.path(pal_dir, "colors_class.xlsx")

# ---- 1. Classes (all ASVs) ------------------------------------------------
ps  <- read_ps_tsv(file.path(in_dir, "asv_count_site_16S.tsv"),
                   file.path(in_dir, "asv_taxonomy_16S.tsv"))
class_colors <- read_palette(palette_file, "1%", "Class")
lump <- lump_label_from_palette(class_colors, CLASS_MIN_ABUND)
m <- melt_rank(relative_ps(ps), "Class", na_arm = TRUE, na_label = "Unclassified",
               min_abund = CLASS_MIN_ABUND, lump_label = lump)
save_figure(bar_plot(m, "Class", class_colors), "class_16S", out_dir)

# ---- 2. Families within one group -----------------------------------------
# Relative abundances are computed within the group: each site sums to 100%
# of the ASVs of that group, not of the whole community.
family_plot <- function(group, palette_sheet) {
  ps  <- read_ps_tsv(file.path(in_dir, paste0("asv_count_site_16S_", group, ".tsv")),
                     file.path(in_dir, paste0("asv_taxonomy_16S_", group, ".tsv")))
  pal <- read_palette(palette_file, palette_sheet, "Family")
  m   <- melt_rank(relative_ps(ps), "Family", na_arm = FALSE)
  save_figure(bar_plot(m, "Family", pal), paste0("family_", group, "_16S"), out_dir)
}
family_plot("Proteobacteria", "fam_proteo_1%")
family_plot("Bacteroidia",    "family_bacteroidia")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_figures_16S.txt"))
