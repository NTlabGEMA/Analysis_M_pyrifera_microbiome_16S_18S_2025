#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 03_taxonomy_barplots_18S.R
# Taxonomic composition (classes) of the 18S rRNA gene dataset per sampling
# site. Counts are the sum of all samples of each site (01_make_site_tables.R).
# Classes below CLASS_MIN_ABUND (% in a site) are pooled in one category.
#
# Usage:
#   Rscript 03_taxonomy_barplots_18S.R [input_dir] [palette_dir] [output_dir]
# Defaults: data/figure_inputs, data/palettes, figures_out
# Palette file: <palette_dir>/colors_18S.xlsx, sheet CLASS_PALETTE_SHEET
#   (columns Class, color_name)
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
in_dir  <- if (length(args) >= 1) args[1] else "data/figure_inputs"
pal_dir <- if (length(args) >= 2) args[2] else "data/palettes"
out_dir <- if (length(args) >= 3) args[3] else "figures_out"

this_file  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(this_file)) dirname(sub("^--file=", "", this_file[1])) else "."
source(file.path(script_dir, "plot_helpers.R"))

CLASS_MIN_ABUND     <- 0.8    # % of the site; classes below are pooled
CLASS_PALETTE_SHEET <- "0.5%" # sheet of colors_18S.xlsx (rename to match the table)

ps  <- read_ps_tsv(file.path(in_dir, "asv_count_site_18S.tsv"),
                   file.path(in_dir, "asv_taxonomy_18S.tsv"))
class_colors <- read_palette(file.path(pal_dir, "colors_18S.xlsx"),
                             CLASS_PALETTE_SHEET, "Class")
lump <- lump_label_from_palette(class_colors, CLASS_MIN_ABUND)
m <- melt_rank(relative_ps(ps), "Class", na_arm = FALSE,
               min_abund = CLASS_MIN_ABUND, lump_label = lump)
save_figure(bar_plot(m, "Class", class_colors), "class_18S", out_dir)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_figures_18S.txt"))
