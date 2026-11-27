# 16S / 18S rRNA gene amplicon pipeline (*Macrocystis pyrifera* holobiont)

Scripts used to process the 16S V6-V8 (B969F/BA1406R) and 18S V4 (E572F/E1009R)
MiSeq 2x300 reads, from raw reads to the filtered ASV tables used in the
statistical analyses. Steps 03-05 take the marker (`16S` or `18S`) as the first argument.

| Step | Script | What it does |
|---|---|---|
| 1 | `01_qiime2_quality.sh` | Read-quality visualisation (QIIME2 2022.2), before and after primer removal |
| 2 | `02_cutadapt.sh` | Primer removal (cutadapt) |
| 3 | `03_dada2.R` | Filtering, denoising, merging, chimera removal (DADA2 1.26.0, R 4.2.2) |
| 4 | `04_taxonomy.R` | Taxonomy: SILVA NR99 v138.1 (16S), PR2 (18S), `minBoot = 80` |
| 5 | `05_filter_asv_tables.R` | Removal of organelle / host-derived ASVs, low-abundance ASVs and low-depth samples |

## Usage

```bash
# 16S V6-V8
conda activate qiime2-2022.2
bash 01_qiime2_quality.sh ParadaV6V8 16S_raw
bash 02_cutadapt.sh 16S ParadaV6V8 10
bash 01_qiime2_quality.sh ParadaV6V8/cutadapt 16S_cutadapt   # choose truncLen
Rscript 03_dada2.R 16S ParadaV6V8/cutadapt out_16S 6
Rscript 04_taxonomy.R 16S out_16S databases-16S 6
Rscript 05_filter_asv_tables.R 16S out_16S

# 18S V4: same, replacing 16S by 18S (and the 18S folders / databases)

## Taxonomy bar plots

Scripts in `figures/` (run from the repository root; they read the input tables
from `data/figures_16S` and `data/figures_18S` and write to `figures_out`):

| Script | Figures |
|---|---|
| `figures/06_taxonomy_barplots_16S.R` | 16S classes; Proteobacteria families; Bacteroidia families |
| `figures/07_taxonomy_barplots_18S.R` | 18S classes; Bacillariophyceae families |

```bash
Rscript figures/06_taxonomy_barplots_16S.R data/figures_16S figures_out
Rscript figures/07_taxonomy_barplots_18S.R data/figures_18S figures_out
```

Each figure is saved as TIFF and SVG, in three versions: complete, without
legend (`*_plot`) and legend only (`*_legend`). `figures/plot_helpers.R` holds
the shared functions. Required packages: phyloseq, readxl, tibble, ggplot2
(>= 3.5.0), cowplot, svglite.

Alpha-diversity plots (Shannon) were drawn in GraphPad Prism from the values
calculated in the statistical analysis of the diversity indices.

## Alpha and Beta diversity Analyzes


# Metagenomics analyzes

