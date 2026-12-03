#!/usr/bin/env Rscript
# ----------------------------------------------------------------------
# 03_dada2.R
# DADA2 (v1.26.0, R 4.2.2) denoising of cutadapt-trimmed MiSeq 2x300 reads
# for the 16S V6-V8 and 18S V4 datasets.
#
# Usage:
#   Rscript 03_dada2.R <16S|18S> <reads_dir> <out_dir> [threads]
# Example:
#   Rscript 03_dada2.R 16S ParadaV6V8/cutadapt out_16S 6
#
# Outputs (in <out_dir>):
#   results/ASV_table_nochim.tsv   ASV x sample counts
#   results/asv_map.tsv            ASV id <-> sequence
#   results/ASV_no_taxo.fasta      ASV sequences
#   results/track.tsv              reads kept at each step
#   rds-files/*.rds                intermediate objects
# ----------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 03_dada2.R <16S|18S> <reads_dir> <out_dir> [threads]")
}
marker    <- args[1]
reads_dir <- args[2]
out_dir   <- args[3]
threads   <- if (length(args) >= 4) as.integer(args[4]) else 6L

# Marker-specific parameters (as described in the Methods).
# len_range: optional window of merged-ASV lengths to keep (NULL = no length
# filter, which is what the Methods describe).
params <- list(
  "16S" = list(trunc_len = c(270, 210), len_range = NULL),
  "18S" = list(trunc_len = c(250, 210), len_range = NULL)
)
if (!marker %in% names(params)) stop("Marker must be 16S or 18S")
p <- params[[marker]]

filt_dir <- file.path(out_dir, "filtered")
res_dir  <- file.path(out_dir, "results")
rds_dir  <- file.path(out_dir, "rds-files")
for (d in c(filt_dir, res_dir, rds_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

set.seed(100)

# ---- 1. Input files and sample names ----------------------------------
fnFs <- sort(list.files(reads_dir, pattern = "_R1_001.fastq.gz$", full.names = TRUE))
fnRs <- sort(list.files(reads_dir, pattern = "_R2_001.fastq.gz$", full.names = TRUE))
stopifnot(length(fnFs) > 0, length(fnFs) == length(fnRs))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
saveRDS(sample.names, file.path(rds_dir, "sample_names.rds"))

# ---- 2. Filter and trim ------------------------------------------------
filtFs <- file.path(filt_dir, paste0(sample.names, "_R1_filt.fastq"))
filtRs <- file.path(filt_dir, paste0(sample.names, "_R2_filt.fastq"))
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = p$trunc_len, maxN = 0, maxEE = c(2, 2),
                     truncQ = 2, rm.phix = TRUE, compress = FALSE,
                     multithread = threads)
rownames(out) <- sample.names
saveRDS(out, file.path(rds_dir, "out.rds"))

# Samples that lost all reads produce no filtered file
keep <- file.exists(filtFs) & file.exists(filtRs)
if (!all(keep)) {
  message("Samples without reads after filtering: ", paste(sample.names[!keep], collapse = ", "))
}
filtFs <- filtFs[keep]; filtRs <- filtRs[keep]
names(filtFs) <- names(filtRs) <- sample.names[keep]

# ---- 3. Error model, dereplication, denoising -------------------------
errF <- learnErrors(filtFs, multithread = threads)
errR <- learnErrors(filtRs, multithread = threads)
pdf(file.path(res_dir, paste0("error_plots_", marker, ".pdf")))
print(plotErrors(errF, nominalQ = TRUE))
print(plotErrors(errR, nominalQ = TRUE))
dev.off()

derepFs <- derepFastq(filtFs, verbose = FALSE)
derepRs <- derepFastq(filtRs, verbose = FALSE)
names(derepFs) <- names(filtFs)
names(derepRs) <- names(filtRs)

dadaFs <- dada(derepFs, err = errF, multithread = threads, pool = FALSE)
dadaRs <- dada(derepRs, err = errR, multithread = threads, pool = FALSE)

# ---- 4. Merge pairs and build the sequence table ----------------------
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose = TRUE)
seqtab  <- makeSequenceTable(mergers)

write.table(table(nchar(getSequences(seqtab))),
            file.path(res_dir, "distrib_seqlength_before_length_filter.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE,
            col.names = c("length", "n_ASVs"))

# Optional length window (not applied by default)
if (!is.null(p$len_range)) {
  seqtab <- seqtab[, nchar(colnames(seqtab)) %in% p$len_range[1]:p$len_range[2], drop = FALSE]
}

# ---- 5. Chimera removal -------------------------------------------------
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                    multithread = threads, verbose = TRUE)
message("Non-chimeric reads: ", round(100 * sum(seqtab.nochim) / sum(seqtab), 2), "%")

# ---- 6. Read tracking ---------------------------------------------------
getN <- function(x) sum(getUniques(x))
track <- data.frame(input = out[, 1], filtered = out[, 2],
                    `denoised R1` = 0, `denoised R2` = 0, merged = 0,
                    tabled = 0, nonchim = 0,
                    row.names = sample.names, check.names = FALSE)
track[names(dadaFs), "denoised R1"] <- sapply(dadaFs, getN)
track[names(dadaRs), "denoised R2"] <- sapply(dadaRs, getN)
track[names(mergers), "merged"]     <- sapply(mergers, getN)
track[rownames(seqtab), "tabled"]   <- rowSums(seqtab)
track[rownames(seqtab.nochim), "nonchim"] <- rowSums(seqtab.nochim)
write.table(track, file.path(res_dir, "track.tsv"), sep = "\t", quote = FALSE,
            col.names = NA)

# ---- 7. ASV ids, fasta and tables --------------------------------------
asv_ids <- sprintf("ASV%04d", seq_len(ncol(seqtab.nochim)))
asv_map <- data.frame(ASV = asv_ids, sequence = colnames(seqtab.nochim))
write.table(asv_map, file.path(res_dir, "asv_map.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

seq_out <- DNAStringSet(asv_map$sequence)
names(seq_out) <- asv_ids
writeXStringSet(seq_out, file.path(res_dir, "ASV_no_taxo.fasta"),
                compress = FALSE, width = 20000)

asv_tab <- data.frame(ASV = asv_ids, t(seqtab.nochim), check.names = FALSE)
write.table(asv_tab, file.path(res_dir, "ASV_table_nochim.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---- 8. Save objects and session info ------------------------------------
saveRDS(errF,          file.path(rds_dir, "errF.rds"))
saveRDS(errR,          file.path(rds_dir, "errR.rds"))
saveRDS(dadaFs,        file.path(rds_dir, "dadaFs.rds"))
saveRDS(dadaRs,        file.path(rds_dir, "dadaRs.rds"))
saveRDS(mergers,       file.path(rds_dir, "mergers.rds"))
saveRDS(seqtab,        file.path(rds_dir, "seqtab.rds"))
saveRDS(seqtab.nochim, file.path(rds_dir, "seqtab_nochim.rds"))
writeLines(capture.output(sessionInfo()),
           file.path(res_dir, paste0("sessionInfo_dada2_", marker, ".txt")))
