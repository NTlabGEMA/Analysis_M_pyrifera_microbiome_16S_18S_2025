# =============================================================================
# utils.R — shared metadata, colours and helpers for the metagenomic analyses
# Sourced by scripts 01–05. Not meant to be run on its own.
# =============================================================================

# ── Command-line arguments: data directory and output directory ─────────────
get_dirs <- function() {
  args     <- commandArgs(trailingOnly = TRUE)
  data_dir <- if (length(args) >= 1) args[1] else "data"
  out_dir  <- if (length(args) >= 2) args[2] else "results"
  if (!dir.exists(data_dir)) stop("Data directory not found: ", data_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  list(data = data_dir, out = out_dir)
}

# ── Sampling sites (single source of truth) ──────────────────────────────────
# Order: genetic cluster (North → Center → South), then latitude.
# Sample IDs in the input tables are <site code><replicate>, e.g. doc1, top3.
SITES <- data.frame(
  code    = c("doc", "al", "nav", "top", "par", "chon", "sant", "ilq"),
  name    = c("Las Docas", "Algarrobo", "Navidad", "Topocalma",
              "Pargua", "Los Chonos", "San Antonio", "Ilque"),
  cluster = c("North", "North", "Center", "Center",
              "Center", "Center", "South", "South"),
  stringsAsFactors = FALSE
)
SITE_ORDER     <- SITES$code
SITE_NAME      <- setNames(SITES$name, SITES$code)
SITE_CLUSTER   <- setNames(SITES$cluster, SITES$code)
CLUSTER_ORDER  <- c("North", "Center", "South")
CLUSTER_ABBREV <- c(North = "N", Center = "C", South = "S")

# ── Colours (shared by all figures of the manuscript) ────────────────────────
CLUSTER_COLORS <- c(North = "#B23449", Center = "#C8AA51", South = "#3B709B")
MORPHO_COLORS  <- c(integrifolia = "#e08214", pyrifera = "#542788")

# ── Metadata columns present in the per-sample tables ────────────────────────
META_COLS <- c("sample", "Morphotypes", "Genetic cluster")

# Parse and validate the per-sample metadata of an input table
sample_metadata <- function(df) {
  stopifnot(all(META_COLS %in% colnames(df)))
  code <- sub("[0-9]+$", "", df$sample)
  rep  <- sub("^[a-z]+", "", df$sample)
  if (any(!code %in% SITE_ORDER))
    stop("Unknown site codes: ", paste(setdiff(code, SITE_ORDER), collapse = ", "))
  meta <- data.frame(
    sample     = df$sample,
    site       = code,
    replicate  = rep,
    cluster    = df[["Genetic cluster"]],
    morphotype = tolower(df$Morphotypes),
    stringsAsFactors = FALSE
  )
  # Consistency checks against the study design (Methods)
  if (any(meta$cluster != SITE_CLUSTER[meta$site]))
    stop("Genetic cluster in the table does not match the site definition.")
  if (any(meta$morphotype[meta$cluster == "North"] != "integrifolia") ||
      any(meta$morphotype[meta$cluster != "North"] != "pyrifera"))
    stop("Morphotype does not match genetic cluster (integrifolia = North only).")
  meta$label <- sprintf("%s-%s (%s)", SITE_NAME[meta$site], meta$replicate,
                        CLUSTER_ABBREV[meta$cluster])
  meta
}

# Read the RPKG table (Excel-exported, decimal comma)
read_rpkg <- function(path) {
  read.delim(path, dec = ",", check.names = FALSE, stringsAsFactors = FALSE)
}

# Genes of the "symbiotic lifestyle" group (excluded from the functional
# redundancy analysis; see script 04)
SYMBIOTIC_GENES <- c("transposase", "TTP", "T-A_system")

# Write session information next to the outputs
write_session_info <- function(out_dir, tag) {
  writeLines(capture.output(sessionInfo()),
             file.path(out_dir, paste0("sessionInfo_", tag, ".txt")))
}
