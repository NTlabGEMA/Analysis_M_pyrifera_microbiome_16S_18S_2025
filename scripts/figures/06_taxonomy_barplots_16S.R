#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 06_taxonomy_barplots_16S.R
# Taxonomic composition of the 16S rRNA gene dataset per sampling site:
#   (1) bacterial classes (all ASVs)
#   (2) Proteobacteria families
#   (3) Bacteroidia families
#
# Usage:
#   Rscript 06_taxonomy_barplots_16S.R [input_dir] [output_dir]
# Defaults: input_dir = data/figures_16S, output_dir = figures_out
#
# Input tables (Excel) in <input_dir>:
#   asv_count_16s.xlsx, asv_taxonomy_16s.xlsx, sample_inf_16s.xlsx
#       ASV counts per site, taxonomy and site information (all ASVs)
#   asv_count_16s_Proteo.xlsx,  asv_taxonomy_16s_Proteobacteria.xlsx
#   asv_count_16s_Bactero.xlsx, asv_taxonomy_16s_Bacteroidia.xlsx
#       the same tables restricted to the ASVs of each group
#   colors_class.xlsx
#       colour palettes (sheets "1%", "fam_proteo_1%", "family_bacteroidia")
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
in_dir  <- if (length(args) >= 1) args[1] else "data/figures_16S"
out_dir <- if (length(args) >= 2) args[2] else "figures_out"

this_file  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(this_file)) dirname(sub("^--file=", "", this_file[1])) else "."
source(file.path(script_dir, "plot_helpers.R"))

inp <- function(f) file.path(in_dir, f)

# Pooling threshold (relative abundance, %) and label for the class plot.
# The label must exist in the palette sheet "1%" of colors_class.xlsx.
CLASS_MIN_ABUND  <- 0.1
CLASS_LUMP_LABEL <- "<10% Abundance"

# ---- 1. Class level (all ASVs) -----------------------------------------
ps  <- read_ps(inp("asv_count_16s.xlsx"), inp("asv_taxonomy_16s.xlsx"), inp("sample_inf_16s.xlsx"))
rel <- relative_ps(ps)
m   <- melt_rank(rel, "Class", na_arm = TRUE, na_label = "Unclassified",
                 min_abund = CLASS_MIN_ABUND, lump_label = CLASS_LUMP_LABEL)
class_colors <- read_palette(inp("colors_class.xlsx"), "1%", "Class")
p <- bar_plot(m, "Class", class_colors)
save_figure(p, "class_16S", out_dir)

# ---- 2. Family level within one group -----------------------------------
# NOTE: relative abundances are computed within the group (each site sums to
# 100% of the ASVs of that group), not relative to the whole community.
family_plot <- function(count_file, tax_file, palette_sheet, prefix) {
  ps  <- read_ps(inp(count_file), inp(tax_file), inp("sample_inf_16s.xlsx"))
  rel <- relative_ps(ps)
  m   <- melt_rank(rel, "Family", na_arm = FALSE)
  pal <- read_palette(inp("colors_class.xlsx"), palette_sheet, "Family")
  save_figure(bar_plot(m, "Family", pal), prefix, out_dir)
}

family_plot("asv_count_16s_Proteo.xlsx",  "asv_taxonomy_16s_Proteobacteria.xlsx",
            "fam_proteo_1%",     "family_Proteobacteria_16S")
family_plot("asv_count_16s_Bactero.xlsx", "asv_taxonomy_16s_Bacteroidia.xlsx",
            "family_bacteroidia", "family_Bacteroidia_16S")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_figures_16S.txt"))
