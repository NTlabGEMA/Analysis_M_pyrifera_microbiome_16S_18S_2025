# Metagenomic functional analyses (*Macrocystis pyrifera* bacterial microbiome)

This folder contains the data tables and R scripts that reproduce the metagenomic
results of:

> Parada-Pozo G.\*, Rodríguez-Valdecantos G.\*, Moreno-Pino M., Guajardo E., Faugeron S.,
> Camus C., Trefault N. *Bacterial and microbial eukaryotic communities of the giant kelp
> Macrocystis pyrifera are origin site-structured with conserved functions.* mSystems
> (under review, manuscript mSystems00867-26). \*Equal contribution.

The scripts start from the gene-abundance tables (RPKG) and COG read counts of the
24 bacterial metagenomes (8 sites × 3 sporophytes). They regenerate **Figure 6**, **Figure S5**
and **Figure S6**, **Tables S7–S11**, and the ANOSIM/PERMANOVA statistics reported in the
Results section *Main predicted bacterial functions of the M. pyrifera holobiont*.

## Contents

| Step | Script | Manuscript item | Main outputs (`results/`) |
|---|---|---|---|
| 0 | `scripts/00_install_packages.R` | – | Installs the required R packages |
| 1 | `scripts/01_Figure6_functional_heatmap.R` | Figure 6 | `Figure6.pdf`, `Figure6.png` |
| 2 | `scripts/02_FigureS5_COG_heatmap.R` | Figure S5, Table S7 | `FigureS5.pdf/.png`, `TableS7_COG_relative_abundance*.tsv` |
| 3 | `scripts/03_functional_profile_statistics.R` | Table S8; ANOSIM / PERMANOVA | `functional_ANOSIM_PERMANOVA.tsv`, `TableS8_gene_RPKG_by_site.tsv`, `TableS8_gene_RPKG_by_cluster.tsv` |
| 4 | `scripts/04_FigureS6_functional_redundancy.R` | Figure S6, Tables S9 and S11 | `FigureS6.pdf/.png`, `TableS9_pairwise_BC.tsv`, `TableS11_jackknife_deltaBC.tsv` |
| 5 | `scripts/05_gene_encoding_taxa.R` | Table S10 | `TableS10_gene_encoding_genera.tsv`, `TableS10_gene_encoding_genera_by_site.tsv` |
| – | `scripts/utils.R` | – | Site definitions, colours and helpers shared by all scripts |
| – | `run_all.sh` | – | Runs steps 1–5 in order |

Each script also writes its `sessionInfo_<step>.txt` to the output folder.

## Folder structure

```
metagenomics/
├── README.md
├── run_all.sh
├── data/
│   ├── Metagenoma_funciones_RPKG.txt     # 24 metagenomes × 64 selected genes (RPKG)
│   ├── Metagenoma_COG_reads.txt          # 24 metagenomes × 24 COG categories (reads)
│   ├── master_functional_data.tsv        # taxon-resolved RPKG per site and gene
│   └── taxon_table.tsv                   # NCBI taxid → genus … phylum
├── scripts/
│   ├── 00_install_packages.R
│   ├── 01_Figure6_functional_heatmap.R
│   ├── 02_FigureS5_COG_heatmap.R
│   ├── 03_functional_profile_statistics.R
│   ├── 04_FigureS6_functional_redundancy.R
│   ├── 05_gene_encoding_taxa.R
│   └── utils.R
└── results/                              # created by the scripts
```

## Requirements

The analyses were run and checked with **R 4.4.3** and the package versions below.
Any recent R (≥ 4.1, for the native pipe `|>`) and recent versions of these packages should give the same results.

| Package | Source | Tested version |
|---|---|---|
| ComplexHeatmap | Bioconductor | 2.22.0 |
| circlize | CRAN | 0.4.18 |
| vegan | CRAN | 2.7-5 |
| dplyr | CRAN | 1.2.1 |
| tidyr | CRAN | 1.3.2 |
| tibble | CRAN | 3.3.1 |
| readr | CRAN | 2.2.0 |
| ggplot2 | CRAN | 4.0.4 |
| patchwork | CRAN | 1.3.2 |

Install the missing packages with:

```bash
Rscript scripts/00_install_packages.R
```

Alternatively, with conda:

```bash
conda create -n kelp-metagenomics -c conda-forge -c bioconda \
  r-base=4.4 bioconductor-complexheatmap r-circlize r-vegan \
  r-dplyr r-tidyr r-tibble r-readr r-ggplot2 r-patchwork
conda activate kelp-metagenomics
```

## Usage

Run all steps from inside the `metagenomics/` folder:

```bash
bash run_all.sh                # reads data/, writes results/
```

or run a single step, giving the input and output folders as arguments:

```bash
Rscript scripts/04_FigureS6_functional_redundancy.R data results
```

The whole run takes less than one minute on a laptop.

## Input data

Each metagenome is identified by `<site code><replicate>` (e.g. `doc1`, `top3`).

| Code | Site | Genetic cluster | Morphotype |
|---|---|---|---|
| `doc` | Las Docas | North (N) | *integrifolia* |
| `al` | Algarrobo | North (N) | *integrifolia* |
| `nav` | Navidad | Center (C) | *pyrifera* |
| `top` | Topocalma | Center (C) | *pyrifera* |
| `par` | Pargua | Center (C) | *pyrifera* |
| `chon` | Los Chonos | Center (C) | *pyrifera* |
| `sant` | San Antonio | South (S) | *pyrifera* |
| `ilq` | Ilque | South (S) | *pyrifera* |

`utils.R` holds this table. Every script checks the `Genetic cluster` and `Morphotypes`
columns of the input files against it, and stops if they do not match.

### `Metagenoma_funciones_RPKG.txt`

Tab-separated, **decimal comma** (exported from a spreadsheet). One row per metagenome.

| Column | Description |
|---|---|
| `sample` | Metagenome ID |
| `Morphotypes` | `Integrifolia` or `Pyrifera` |
| `Genetic cluster` | `North`, `Center` or `South` |
| 64 gene columns | Abundance in reads per kilobase per genome equivalent (RPKG) |

The 64 genes and their functional groups, in the order shown in Figure 6:

| Functional group | Genes / CAZy families |
|---|---|
| Nitrogen metabolism | *nirB*, *napA*, *napB*, *narGZ*, *nifH*, *ureA* |
| Alkaline phosphatase | *phoA*, *phoD* |
| Laminarin degradation | GH141, GH29, GH95 |
| Alginate degradation | PL6, PL7, PL17, PL14, PL18, PL15, PL5 |
| Vitamin B12, anaerobic pathway | *cbiA*, *cbiC*, *cbiET*, *cbiF*, *cbiH*, *cbiL* |
| Vitamin B12, aerobic pathway | *cobS*, *cobA*, *cobB*, *cobH*, *cobH-2*, *cobI*, *cobJ*, *cobK*, *cobL*, *cobL1*, *cobM*, *cobT* |
| Vitamin B7 (biotin) | *bioA*, *bioB*, *bioC*, *bioD*, *bioF*, *bioH* |
| Vitamin B5 (pantothenate) | *PANB*, *panB*, *PANC*, *panC*, *panD*, *panE* |
| Vitamin B2 (riboflavin) | *ribA*, *ribB*, *ribC*, *ribD*, *ribE*, *ribF*, *ribG*, *ribH* |
| Vitamin B1 (thiamine) | *thiC*, *thiD*, *thiE*, *thiL*, *thiM* |
| Symbiotic lifestyle | transposases, TTP (tetratricopeptide-repeat eukaryotic-like proteins), T-A (toxin–antitoxin systems) |

### `Metagenoma_COG_reads.txt`

Tab-separated. Contains the same three metadata columns, plus one column per COG functional category (A–Z, 24 categories)
with the number of reads assigned to that category.

### `master_functional_data.tsv`

Tab-separated, one row per gene × site × NCBI taxon (55,211 rows; 49 genes).

| Column | Description |
|---|---|
| `gene` | Gene / CAZy family |
| `functional_group` | `Nitrogen`, `Phosphorus`, `CAZymes`, `Vit_B1`, `Vit_B2`, `Vit_B5`, `Vit_B7`, `Vit_B12` |
| `site`, `site_fullname` | Site code and name |
| `cluster`, `morphotype` | Genetic cluster and morphotype of the site |
| `taxid` | NCBI taxonomy ID of the eggNOG-mapper seed ortholog |
| `rpkg_mean` | Site-level RPKG of the gene assigned to that taxon |

### `taxon_table.tsv`

NCBI taxonomy for each `taxid` (3,441 taxa): `genus`, `family`, `order`, `class`, `phylum`,
`superkingdom`.

## Analysis details

### Figure 6 — selected functional genes (step 1)

- Values plotted: log2(RPKG + 0.001). Cells with RPKG = 0 are drawn in gray (absence).
- Rows (metagenomes) are clustered by UPGMA (`hclust`, `method = "average"`) on Manhattan
  distances (`vegan::vegdist`) computed on log2(RPKG + 0.001). Columns keep the fixed
  order of the table above, grouped by functional category.
- The colour scale is fixed from −10 to 10 and centred on 0 (RPKG = 1).

### Figure S5 and Table S7 — COG categories (step 2)

- Reads per COG category are converted to relative abundance: percentage of all
  COG-assigned reads in each metagenome. Total COG-assigned reads differ about 36-fold
  among metagenomes (393,387–14,359,937), so raw counts are not comparable across samples.
- The heatmap uses a log10 colour scale and prints percentages ≥ 1 % in the cells.
  Rows are clustered by UPGMA on Bray–Curtis dissimilarities. Categories are ordered by
  mean relative abundance.
- Table S7 gives the mean ± SD, minimum and maximum percentage of each category across the 24 metagenomes.

### ANOSIM, PERMANOVA and Table S8 (step 3)

- Bray–Curtis dissimilarities between the 24 metagenomes are computed on **untransformed RPKG
  of all 64 genes**, including the symbiotic-lifestyle genes.
- ANOSIM (`vegan::anosim`) and PERMANOVA (`vegan::adonis2`) are fitted for each factor
  separately (morphotype, genetic cluster, site), with 9,999 permutations and
  `set.seed(123)` before each test.
- Table S8 reports the mean ± SD RPKG of each gene and the number of metagenomes in which it was detected (RPKG > 0),
  by site and by genetic cluster.

### Functional redundancy: Figure S6, Tables S9 and S11 (step 4)

- **Functional profile.** Site × gene matrix of mean RPKG, averaged over the three
  metagenomes of each site, using the 61 genes of `Metagenoma_funciones_RPKG.txt`.
  The three symbiotic-lifestyle genes are **excluded**: transposases, TTP and
  toxin–antitoxin systems.
- **Taxonomic profile of gene-encoding genera.** `master_functional_data.tsv` is joined with
  `taxon_table.tsv` by `taxid`. RPKG is summed per site × genus over all 49 genes, and genes
  without a genus assignment are pooled as a single `Unknown` genus. The 1,547 genera are
  used as they are: no transformation, no abundance or domain filter.
- Bray–Curtis dissimilarity (`vegan::vegdist`) among the 8 sites is computed for both
  profiles. For each of the 28 site pairs, ΔBC = BC<sub>taxonomic</sub> − BC<sub>functional</sub> (Table S9).
- The uncertainty of the mean ΔBC is estimated by leave-one-site-out jackknife (Table S11).
  Each site is removed in turn and both dissimilarity matrices are recomputed from the
  remaining 7 sites (21 pairs).
- Figure S6 shows the lower triangle of both matrices on a common colour scale.

### Gene-encoding taxa: Table S10 (step 5)

- For each gene, and for each functional group, RPKG is summed by genus across sites and
  expressed as a percentage of the total for that gene or group. The five main genera
  are reported, together with the number of sites (of 8) in which each was detected.
  Per-site contributions are given in a second table.

## Expected results

Running `run_all.sh` on the files in `data/` prints, and writes to `results/`, the following values reported in the manuscript:

| Result | Manuscript | This code |
|---|---|---|
| ANOSIM, morphotype | R = −0.062, p = 0.65 | R = −0.062, p = 0.65 |
| ANOSIM, genetic cluster | R = −0.062, p = 0.74 | R = −0.062, p = 0.75 |
| ANOSIM, site | R = 0.40, p = 0.001 | R = 0.408, p = 0.0003 |
| Symbiotic-lifestyle genes, RPKG per metagenome (N / C / S) | 43.7 ± 86.0 / 18.8 ± 36.2 / 0.2 ± 0.3 | 43.7 ± 86.0 / 18.8 ± 36.2 / 0.2 ± 0.3 |
| Most abundant COG categories (S, L, M, E, O) | 16 ± 3, 13 ± 4, 8 ± 3, 8 ± 1, 6 ± 3 % | 15.6 ± 2.7, 12.6 ± 4.1, 8.4 ± 2.9, 8.1 ± 1.4, 6.3 ± 2.7 % |
| Mean BC among sites, functional profiles | 0.38 | 0.382 |
| Mean BC among sites, gene-encoding genera | 0.63 | 0.632 |
| Site pairs with BC<sub>taxonomic</sub> > BC<sub>functional</sub> | 27 of 28 | 27 of 28 (exception: Navidad–Topocalma, ΔBC = −0.002) |
| Mean ΔBC (jackknife SE) | – | 0.250 (0.060); range 0.210–0.289 when any one site is removed |
| Main genus encoding GH29 | *Rhodopirellula* | *Rhodopirellula* (39.3 % of GH29 RPKG) |
| Main genus encoding vitamin B12 genes | *Hellea*, detected at all sites | *Hellea* (22.5 %; 8 of 8 sites) |

ANOSIM and PERMANOVA p-values come from permutations. They can vary slightly with the
random seed, the number of permutations and the vegan version. The test statistics
(R, F, R²) and all Bray–Curtis values are deterministic.

## Upstream processing (not included here)

The input tables were generated from the raw metagenomes as described in the Methods of the
manuscript:

1. Adapter and quality trimming (Q < 28) with Skewer v0.0.2 and BBDuk v38.18.
2. Removal of host reads (*M. pyrifera* genome GCA_031763025.1) and of rRNA reads (SILVA) with BBDuk.
3. Assembly with SPAdes v3.15.5 (`--meta --only-assembler`, k = 21–121).
4. ORF prediction with Prodigal v2.6.3.
5. Functional annotation against eggNOG v6, KEGG Orthology, COG-20 and CAZy.
6. Gene abundances calculated from high-quality reads mapped to ORFs, normalised by gene length and genome equivalents (RPKG).
7. Taxonomic assignment of each gene from the NCBI taxid of its eggNOG-mapper seed ortholog.

## Data availability

Raw metagenomes are available in the NCBI SRA under BioProject
[PRJNA1210579](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1210579). The amplicon data
(16S rRNA: PRJNA1169779; 18S rRNA: PRJNA1197223) are processed by the scripts in the
`scripts/` folder at the root of this repository.

## Citation

If you use these scripts or data, please cite the article above. For questions, contact the corresponding author,
Nicole Trefault (nicole.trefault@umayor.cl), Centro GEMA, Universidad Mayor, Chile.
