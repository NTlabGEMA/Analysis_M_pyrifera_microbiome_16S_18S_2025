#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 07_taxonomy_barplots_18S.R
# Taxonomic composition of the 18S rRNA gene dataset per sampling site:
#   (1) microeukaryotic classes (all ASVs)
#   (2) Bacillariophyceae families
#
# Usage:
#   Rscript 07_taxonomy_barplots_18S.R [input_dir] [output_dir]
# Defaults: input_dir = data/figures_18S, output_dir = figures_out
#
# Input tables (Excel) in <input_dir>:
#   asv_count_18s_all.xlsx, asv_taxonomy_18s.xlsx, sample_inf_18s_all.xlsx
#       ASV counts per site, taxonomy and site information (all ASVs)
#   asv_count_Bacilla_18s.xlsx, asv_tax_Bacilla_18s.xlsx, sample_inf_18s.xlsx
#       the same tables restricted to Bacillariophyceae ASVs
#   colors_18S.xlsx
#       colour palettes (sheets "0.5%" and "family_Bacilli")
# ----------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
in_dir  <- if (length(args) >= 1) args[1] else "data/figures_18S"
out_dir <- if (length(args) >= 2) args[2] else "figures_out"

this_file  <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- if (length(this_file)) dirname(sub("^--file=", "", this_file[1])) else "."
source(file.path(script_dir, "plot_helpers.R"))

inp <- function(f) file.path(in_dir, f)

# Pooling thresholds (relative abundance, %) and labels. Each label must exist
# in the corresponding palette sheet of colors_18S.xlsx.
CLASS_MIN_ABUND   <- 0.5
CLASS_LUMP_LABEL  <- "<0.5% Abundance"
FAMILY_MIN_ABUND  <- 0.8
FAMILY_LUMP_LABEL <- "<8% Abundance"
# TRUE: square-root transformed proportions re-normalised to 100 (as in the
# original family plot); FALSE: plain relative abundance.
FAMILY_SQRT_NORMALIZE <- TRUE

# ---- 1. Class level (all ASVs) -----------------------------------------
ps  <- read_ps(inp("asv_count_18s_all.xlsx"), inp("asv_taxonomy_18s.xlsx"),
               inp("sample_inf_18s_all.xlsx"))
rel <- relative_ps(ps)
m   <- melt_rank(rel, "Class", na_arm = FALSE,
                 min_abund = CLASS_MIN_ABUND, lump_label = CLASS_LUMP_LABEL)
class_colors <- read_palette(inp("colors_18S.xlsx"), "0.5%", "Class")
save_figure(bar_plot(m, "Class", class_colors), "class_18S", out_dir)

# ---- 2. Bacillariophyceae families --------------------------------------
# NOTE: composition within Bacillariophyceae (each site sums to 100% of its ASVs).
ps  <- read_ps(inp("asv_count_Bacilla_18s.xlsx"), inp("asv_tax_Bacilla_18s.xlsx"),
               inp("sample_inf_18s.xlsx"))
rel <- relative_ps(ps, sqrt_normalize = FALSE)
if (FAMILY_SQRT_NORMALIZE) rel <- relative_ps(ps, sqrt_normalize = TRUE)
m   <- melt_rank(rel, "Family", na_arm = FALSE,
                 min_abund = FAMILY_MIN_ABUND, lump_label = FAMILY_LUMP_LABEL)
family_colors <- read_palette(inp("colors_18S.xlsx"), "family_Bacilli", "Family")
p <- bar_plot(m, "Family", family_colors, legend_pos = "right", legend_ncol = 1)
save_figure(p, "family_Bacillariophyceae_18S", out_dir, legend_pos = "right",
            width = 30, height = 20, plot_height = 20, legend_size = c(12, 20))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_figures_18S.txt"))
