# Analysis of the *Macrocystis pyrifera* holobiont microbiome (16S/18S rRNA genes and metagenomes)

Code used to process and analyse the amplicon and shotgun metagenomic data of the
*Macrocystis pyrifera* microbiome study.

| Folder | Content |
|---|---|
| `01_amplicon_processing/` | From raw 16S and 18S reads to filtered ASV tables (QIIME2, cutadapt, DADA2, taxonomy, filtering) |
| `02_amplicon_statistics/` | Diversity, community composition, differential abundance and RDA of the amplicon data |
| `03_metagenomics/` | Metagenome processing, functional annotation and functional analyses |
| `04_figures/` | Taxonomy bar plots and other figure scripts |
| `data/` | Input tables, colour palettes and templates (see `data/README.md`) |

## Software

QIIME2 2022.2, cutadapt, DADA2 1.26.0 (R 4.2.2), SILVA NR99 v138.1, PR2 v5.0.1, phyloseq,
ggplot2, vegan. The exact versions used in each step are saved in the
`sessionInfo*.txt` files written by the scripts.

## Run

```bash
cd 01_amplicon_processing
bash run_amplicon_pipeline.sh 16S      # and 18S
cd ..
Rscript 04_figures/01_make_site_tables.R 16S 01_amplicon_processing/out_16S data/sample_metadata.tsv
Rscript 04_figures/02_taxonomy_barplots_16S.R
```

## Data

Raw sequence reads: NCBI BioProject PRJNA1210579 (public upon publication).
