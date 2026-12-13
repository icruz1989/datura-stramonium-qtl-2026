############################################################
# Full R/qtl2 QTL pipeline for TEO-only F2 Datura data
# FIXED VERSION: safe marker names for numeric markers
#
# Main fixes:
#   - No covariate file is used because this is TEO-only.
#   - Numeric marker names such as 3059 are converted to safe names: m_3059.
#   - The same safe marker names are applied to genotype and map files.
#   - Genotype and map marker overlap is checked after safe-name conversion.
#   - Marker QC, duplicate marker filtering, LOCO kinship, LMM scans,
#     permutations, peak detection, LOD plots and effect plots are produced.
#
# Run in RStudio:
#   source("run_TEO_qtl2_LMM_pipeline_FIXED_marker_names.R")
############################################################

############################################################
# 0. Packages
############################################################

required_pkgs <- c("qtl2", "data.table")

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(qtl2)
library(data.table)

############################################################
# 1. User settings
############################################################

# The script will use the SAFE files if present.
# If they are absent, it will use the original files and fix marker names internally.

GENO_CANDIDATES <- c(
  "genotypes_TEO_markerNames_SAFE_for_Rqtl2.csv",
  "genotypes_t_qtls_TEO_only_same_orientation_as_uploaded.csv"
)

GMAP_CANDIDATES <- c(
  "gen_map_markerNames_SAFE_for_Rqtl2.csv",
  "gen_map.csv"
)

PHENO_FILE_ORIGINAL <- "phenotypes_TEO_selected_traits_TRANSFORMED_for_Rqtl2.csv"

GENO_FILE_ORIGINAL <- GENO_CANDIDATES[file.exists(GENO_CANDIDATES)][1]
GMAP_FILE_ORIGINAL <- GMAP_CANDIDATES[file.exists(GMAP_CANDIDATES)][1]

if (is.na(GENO_FILE_ORIGINAL)) {
  stop("No genotype file found. Expected one of:\n",
       paste(GENO_CANDIDATES, collapse = "\n"))
}

if (is.na(GMAP_FILE_ORIGINAL)) {
  stop("No genetic map file found. Expected one of:\n",
       paste(GMAP_CANDIDATES, collapse = "\n"))
}

if (!file.exists(PHENO_FILE_ORIGINAL)) {
  stop("Phenotype file not found: ", PHENO_FILE_ORIGINAL)
}

# Output directory
OUTDIR <- "QTL2_TEO_LMM_RESULTS_FIXED_marker_names"

# R/qtl2 analysis parameters
CROSSTYPE  <- "f2"
ALLELES    <- c("A", "B")
STEP_CM    <- 1
ERROR_PROB <- 0.002

# Use fewer cores if your computer becomes slow.
CORES <- max(1, parallel::detectCores() - 1)

# Permutations
# Use 100 for testing.
# For final manuscript analyses, change to 1000 or 5000.
N_PERM <- 100

# Marker filtering
MAX_MARKER_MISSING <- 0.20

# Segregation distortion filter
# For an F2, expected AA:AB:BB is 1:2:1.
# Default: flag strongly distorted markers but do not remove them.
DROP_SEGREGATION_DISTORTED <- FALSE
SEG_DISTORTION_P_MIN <- 1e-8

# Duplicate markers
# Dropping duplicate marker genotype patterns reduces computation.
DROP_DUPLICATE_MARKERS <- FALSE

# Minimum phenotype sample size per trait
MIN_N_PHENO <- 30

# LOD support interval
LOD_DROP <- 1.5

# Maximum number of effect plots per trait
MAX_EFFECT_PLOTS_PER_TRAIT <- 5

# Binary traits:
# R/qtl2 binary model does not use kinship.
# Therefore, binary traits are scanned separately using model = "binary".
RUN_BINARY_TRAITS <- TRUE

# Optional sensitivity analysis:
# Treat binary traits as normal quantitative traits in LMM.
# Not recommended as the main analysis.
RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY <- FALSE

############################################################
# 2. Output folders and logging
############################################################

dir.create(OUTDIR, showWarnings = FALSE)

DIR_INPUTS     <- file.path(OUTDIR, "01_qtl2_input_files")
DIR_QC         <- file.path(OUTDIR, "02_marker_QC")
DIR_OBJECTS    <- file.path(OUTDIR, "03_R_objects")
DIR_SCANS      <- file.path(OUTDIR, "04_scan_outputs")
DIR_PEAKS      <- file.path(OUTDIR, "05_peak_tables")
DIR_PLOTS_LOD  <- file.path(OUTDIR, "06_LOD_plots")
DIR_PLOTS_COEF <- file.path(OUTDIR, "07_QTL_effect_plots")
DIR_BINARY     <- file.path(OUTDIR, "08_binary_trait_scans")
DIR_LOGS       <- file.path(OUTDIR, "09_logs")

for (d in c(DIR_INPUTS, DIR_QC, DIR_OBJECTS, DIR_SCANS,
            DIR_PEAKS, DIR_PLOTS_LOD, DIR_PLOTS_COEF,
            DIR_BINARY, DIR_LOGS)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

LOG_FILE <- file.path(DIR_LOGS, "qtl2_pipeline_log.txt")

log_msg <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}

writeLines(character(), LOG_FILE)

log_msg("############################################################")
log_msg("R/qtl2 TEO-only LMM QTL pipeline")
log_msg("Started: ", as.character(Sys.time()))
log_msg("############################################################")
log_msg("")
log_msg("Working directory: ", getwd())
log_msg("Genotype file: ", GENO_FILE_ORIGINAL)
log_msg("Phenotype file: ", PHENO_FILE_ORIGINAL)
log_msg("Genetic map file: ", GMAP_FILE_ORIGINAL)
log_msg("Using cores: ", CORES)
log_msg("Number of permutations: ", N_PERM)
log_msg("")

############################################################
# 3. Helper functions
############################################################

make_marker_safe <- function(x) {
  x <- trimws(as.character(x))
  
  # If R has converted numeric marker names to X3059, convert back to 3059 first.
  x <- sub("^X(?=\\d)", "", x, perl = TRUE)
  
  # Replace unsafe characters with underscores.
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  
  # Marker names must start with a letter or underscore to avoid R renaming.
  x <- ifelse(grepl("^[A-Za-z_]", x), x, paste0("m_", x))
  
  x
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

is_binary_trait <- function(x) {
  ux <- sort(unique(x[!is.na(x)]))
  length(ux) == 2 && all(ux %in% c(0, 1))
}

############################################################
# Helper: extract permutation thresholds safely
############################################################

extract_perm_thresholds <- function(perm_obj, alpha, trait_names) {
  
  th <- summary(perm_obj, alpha = alpha)
  
  # Convert possible output formats to numeric vector
  if (is.data.frame(th)) {
    th <- as.matrix(th)
  }
  
  if (is.matrix(th)) {
    
    if (nrow(th) == 1 && ncol(th) == length(trait_names)) {
      v <- as.numeric(th[1, ])
      nm <- colnames(th)
    } else if (ncol(th) == 1 && nrow(th) == length(trait_names)) {
      v <- as.numeric(th[, 1])
      nm <- rownames(th)
    } else {
      v <- as.numeric(th)
      nm <- names(th)
    }
    
  } else {
    v <- as.numeric(th)
    nm <- names(th)
  }
  
  if (length(v) != length(trait_names)) {
    stop(
      "Permutation threshold length does not match number of traits.\n",
      "Number of thresholds: ", length(v), "\n",
      "Number of traits: ", length(trait_names)
    )
  }
  
  # If qtl2 did not return trait names, force them
  if (is.null(nm) || length(nm) != length(v) || all(is.na(nm)) || all(nm == "")) {
    nm <- trait_names
  }
  
  names(v) <- nm
  
  # If names still do not match, force the expected order
  if (!all(trait_names %in% names(v))) {
    names(v) <- trait_names
  }
  
  v <- v[trait_names]
  
  return(v)
}

############################################################
# 4. Read genotype, phenotype and map files
############################################################

log_msg("Reading input files...")

geno_raw <- fread(
  GENO_FILE_ORIGINAL,
  data.table = TRUE,
  check.names = FALSE,
  na.strings = c("-", "NA", "")
)

pheno_raw <- fread(
  PHENO_FILE_ORIGINAL,
  data.table = TRUE,
  check.names = FALSE,
  na.strings = c("-", "NA", "")
)

gmap_raw <- fread(
  GMAP_FILE_ORIGINAL,
  data.table = TRUE,
  check.names = FALSE,
  na.strings = c("-", "NA", "")
)

log_msg("Original genotype dimensions: ", paste(dim(geno_raw), collapse = " x "))
log_msg("Original phenotype dimensions: ", paste(dim(pheno_raw), collapse = " x "))
log_msg("Original map dimensions: ", paste(dim(gmap_raw), collapse = " x "))
log_msg("")

############################################################
# 5. Standardize ID columns
############################################################

geno_id_col <- names(geno_raw)[1]
pheno_id_col <- names(pheno_raw)[1]

setnames(geno_raw, geno_id_col, "genotypes_ids")
setnames(pheno_raw, pheno_id_col, "genotypes_ids")

geno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]
pheno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]

############################################################
# 6. Standardize genetic map columns
############################################################

old_names <- names(gmap_raw)
lower_names <- tolower(old_names)

marker_col <- old_names[lower_names %in% c("marker", "markers", "snp", "id", "marker_id")][1]
chr_col    <- old_names[lower_names %in% c("chr", "chromosome", "chrom")][1]
pos_col    <- old_names[lower_names %in% c("pos", "position", "cm", "gpos", "map", "cM")][1]

if (is.na(marker_col) | is.na(chr_col) | is.na(pos_col)) {
  stop(
    "Could not identify marker, chr, and pos columns in the map file.\n",
    "Please make sure the map file has columns equivalent to: marker, chr, pos."
  )
}

setnames(gmap_raw, marker_col, "marker")
setnames(gmap_raw, chr_col, "chr")
setnames(gmap_raw, pos_col, "pos")

gmap_raw[, marker_original := trimws(as.character(marker))]
gmap_raw[, marker := make_marker_safe(marker_original)]
gmap_raw[, chr := as.character(chr)]
gmap_raw[, pos := as.numeric(pos)]

############################################################
# 7. Fix genotype marker names safely
############################################################

geno_marker_original <- setdiff(names(geno_raw), "genotypes_ids")
geno_marker_safe <- make_marker_safe(geno_marker_original)

marker_key <- data.table(
  genotype_marker_original = geno_marker_original,
  genotype_marker_safe = geno_marker_safe
)

# Check for duplicated safe marker names in genotype columns.
if (any(duplicated(geno_marker_safe))) {
  dup <- unique(geno_marker_safe[duplicated(geno_marker_safe)])
  stop(
    "Duplicated marker names appeared after safe-name conversion in genotype file:\n",
    paste(head(dup, 20), collapse = ", "),
    "\nPlease inspect marker names."
  )
}

setnames(geno_raw, old = geno_marker_original, new = geno_marker_safe)

# Check for duplicated safe marker names in map.
if (any(duplicated(gmap_raw$marker))) {
  dup <- unique(gmap_raw$marker[duplicated(gmap_raw$marker)])
  stop(
    "Duplicated marker names appeared after safe-name conversion in map file:\n",
    paste(head(dup, 20), collapse = ", "),
    "\nPlease inspect marker names."
  )
}

# Save marker key.
map_key <- gmap_raw[, .(map_marker_original = marker_original,
                        map_marker_safe = marker,
                        chr,
                        pos)]

marker_key_full <- merge(
  marker_key,
  map_key,
  by.x = "genotype_marker_safe",
  by.y = "map_marker_safe",
  all = TRUE
)

fwrite(
  marker_key_full,
  file.path(DIR_QC, "marker_name_key_original_to_safe.csv")
)

############################################################
# 8. Align individuals between genotype and phenotype
############################################################

geno_ids <- geno_raw$genotypes_ids
pheno_ids <- pheno_raw$genotypes_ids

ids_common <- intersect(geno_ids, pheno_ids)

log_msg("Individuals in genotype file: ", length(geno_ids))
log_msg("Individuals in phenotype file: ", length(pheno_ids))
log_msg("Individuals common to both: ", length(ids_common))
log_msg("")

if (length(ids_common) < 50) {
  warning("Fewer than 50 common individuals. Check ID matching.")
}

# Keep genotype order as master order.
geno_raw <- geno_raw[genotypes_ids %in% ids_common]
pheno_raw <- pheno_raw[match(geno_raw$genotypes_ids, pheno_raw$genotypes_ids)]

if (!all(geno_raw$genotypes_ids == pheno_raw$genotypes_ids)) {
  stop("Genotype and phenotype IDs are not aligned after matching.")
}

fwrite(
  data.table(genotypes_ids = geno_raw$genotypes_ids),
  file.path(DIR_QC, "individuals_used_TEO_QTL.csv")
)

############################################################
# 9. Phenotype cleaning
############################################################

log_msg("Cleaning phenotype file...")

# Convert survival if still coded as alive/dead.
if ("survival" %in% names(pheno_raw)) {
  surv <- tolower(trimws(as.character(pheno_raw$survival)))
  pheno_raw[, survival_binary := fifelse(
    surv %in% c("alive", "live", "living", "1", "yes"), 1,
    fifelse(surv %in% c("dead", "0", "no"), 0, NA_real_)
  )]
  pheno_raw[, survival := NULL]
}

pheno_cols <- setdiff(names(pheno_raw), "genotypes_ids")

# Convert all phenotype columns except ID to numeric.
for (tr in pheno_cols) {
  pheno_raw[[tr]] <- suppressWarnings(as.numeric(as.character(pheno_raw[[tr]])))
}

# Remove columns that are completely NA.
all_na_traits <- pheno_cols[sapply(pheno_raw[, ..pheno_cols], function(x) all(is.na(x)))]

if (length(all_na_traits) > 0) {
  log_msg("Removing all-NA phenotype columns: ", paste(all_na_traits, collapse = ", "))
  pheno_raw[, (all_na_traits) := NULL]
}

pheno_cols <- setdiff(names(pheno_raw), "genotypes_ids")

trait_summary <- data.table(
  trait = pheno_cols,
  n_non_missing = sapply(pheno_raw[, ..pheno_cols], function(x) sum(!is.na(x))),
  variance = sapply(pheno_raw[, ..pheno_cols], function(x) var(x, na.rm = TRUE))
)

trait_summary[, keep := n_non_missing >= MIN_N_PHENO & is.finite(variance) & variance > 0]

fwrite(
  trait_summary,
  file.path(DIR_QC, "phenotype_trait_QC_summary.csv")
)

traits_keep <- trait_summary[keep == TRUE, trait]

log_msg("Traits retained after phenotype QC: ", length(traits_keep))
log_msg("Traits removed after phenotype QC: ", sum(!trait_summary$keep))
log_msg("")

pheno_qc <- pheno_raw[, c("genotypes_ids", traits_keep), with = FALSE]

############################################################
# 10. Identify quantitative and binary traits
############################################################

binary_traits <- traits_keep[sapply(pheno_qc[, ..traits_keep], is_binary_trait)]
quant_traits <- setdiff(traits_keep, binary_traits)

if (RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY) {
  quant_traits <- traits_keep
}

log_msg("Quantitative traits for LMM scan:")
log_msg(paste(quant_traits, collapse = ", "))
log_msg("")
log_msg("Binary traits for logistic scan without kinship:")
log_msg(ifelse(length(binary_traits) == 0, "none", paste(binary_traits, collapse = ", ")))
log_msg("")

PHENO_FILE_QC <- file.path(DIR_INPUTS, "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv")
fwrite(pheno_qc, PHENO_FILE_QC)

############################################################
# 11. Marker QC before reading with R/qtl2
############################################################

log_msg("Performing marker QC...")

marker_cols <- setdiff(names(geno_raw), "genotypes_ids")
markers_in_map <- gmap_raw$marker

common_markers <- intersect(marker_cols, markers_in_map)

log_msg("Markers in genotype file: ", length(marker_cols))
log_msg("Markers in map file: ", length(markers_in_map))
log_msg("Markers common to genotype and map after safe-name fix: ", length(common_markers))
log_msg("")

if (length(common_markers) < 100) {
  writeLines(head(marker_cols, 20), file.path(DIR_QC, "first_20_genotype_marker_names.txt"))
  writeLines(head(markers_in_map, 20), file.path(DIR_QC, "first_20_map_marker_names.txt"))
  stop(
    "Very few markers overlap between genotype file and map even after safe-name conversion.\n",
    "Check files in: ", DIR_QC
  )
}

# Keep only markers present in both genotype and map.
geno_qc <- geno_raw[, c("genotypes_ids", common_markers), with = FALSE]
gmap_qc <- gmap_raw[marker %in% common_markers]

# Order map and genotype markers by chromosome and position.
setorder(gmap_qc, chr, pos)
ordered_markers <- gmap_qc$marker
geno_qc <- geno_qc[, c("genotypes_ids", ordered_markers), with = FALSE]

valid_genotypes <- c("AA", "AB", "BB")

marker_qc <- data.table(
  marker = ordered_markers,
  chr = gmap_qc$chr,
  pos = gmap_qc$pos
)

calc_marker_stats <- function(x) {
  x <- as.character(x)
  x[!(x %in% valid_genotypes)] <- NA
  
  n_total <- length(x)
  n_missing <- sum(is.na(x))
  n_typed <- n_total - n_missing
  
  n_AA <- sum(x == "AA", na.rm = TRUE)
  n_AB <- sum(x == "AB", na.rm = TRUE)
  n_BB <- sum(x == "BB", na.rm = TRUE)
  
  obs_classes <- sum(c(n_AA, n_AB, n_BB) > 0)
  missing_rate <- ifelse(n_total > 0, n_missing / n_total, 1)
  
  # F2 segregation distortion test: AA:AB:BB = 1:2:1.
  if (n_typed >= 10 && obs_classes >= 2) {
    expected <- c(0.25, 0.50, 0.25) * n_typed
    chisq <- suppressWarnings(
      sum((c(n_AA, n_AB, n_BB) - expected)^2 / expected)
    )
    p_seg <- pchisq(chisq, df = 2, lower.tail = FALSE)
  } else {
    p_seg <- NA_real_
  }
  
  c(
    n_total = n_total,
    n_typed = n_typed,
    n_missing = n_missing,
    missing_rate = missing_rate,
    n_AA = n_AA,
    n_AB = n_AB,
    n_BB = n_BB,
    obs_classes = obs_classes,
    segdist_p = p_seg
  )
}

stats_list <- lapply(ordered_markers, function(m) {
  calc_marker_stats(geno_qc[[m]])
})

stats_mat <- do.call(rbind, stats_list)
marker_qc <- cbind(marker_qc, as.data.table(stats_mat))

marker_qc[, fail_missing := missing_rate > MAX_MARKER_MISSING]
marker_qc[, fail_monomorphic := obs_classes < 2]
marker_qc[, fail_segdist := !is.na(segdist_p) & segdist_p < SEG_DISTORTION_P_MIN]

if (DROP_SEGREGATION_DISTORTED) {
  marker_qc[, keep := !fail_missing & !fail_monomorphic & !fail_segdist]
} else {
  marker_qc[, keep := !fail_missing & !fail_monomorphic]
}

fwrite(
  marker_qc,
  file.path(DIR_QC, "marker_QC_summary_before_qtl2.csv")
)

log_msg("Markers failing missingness filter: ", sum(marker_qc$fail_missing))
log_msg("Markers failing monomorphic filter: ", sum(marker_qc$fail_monomorphic))
log_msg("Markers flagged for extreme segregation distortion: ", sum(marker_qc$fail_segdist, na.rm = TRUE))
log_msg("Markers retained before duplicate-marker filtering: ", sum(marker_qc$keep))
log_msg("")

markers_keep <- marker_qc[keep == TRUE, marker]

geno_qc <- geno_qc[, c("genotypes_ids", markers_keep), with = FALSE]
gmap_qc <- gmap_qc[marker %in% markers_keep]
setorder(gmap_qc, chr, pos)

geno_qc <- geno_qc[, c("genotypes_ids", gmap_qc$marker), with = FALSE]

GENO_FILE_QC <- file.path(DIR_INPUTS, "genotypes_TEO_markerQC_SAFE_for_Rqtl2.csv")
GMAP_FILE_QC <- file.path(DIR_INPUTS, "gen_map_TEO_markerQC_SAFE_for_Rqtl2.csv")

fwrite(geno_qc, GENO_FILE_QC)
fwrite(gmap_qc[, .(marker, chr, pos)], GMAP_FILE_QC)

############################################################
# 12. Write R/qtl2 control file without covariates
############################################################

CONTROL_FILE <- file.path(DIR_INPUTS, "controlFile_RQTL_TEO_noCovar_markerQC_SAFE.yaml")

control_lines <- c(
  "# QTL detection for plant resistance Datura TEO-only dataset",
  "crosstype: f2",
  paste0("geno: ", basename(GENO_FILE_QC)),
  paste0("pheno: ", basename(PHENO_FILE_QC)),
  paste0("gmap: ", basename(GMAP_FILE_QC)),
  "alleles:",
  "- A",
  "- B",
  "genotypes:",
  "  AA: 1",
  "  AB: 2",
  "  BB: 3",
  "na.strings:",
  "- '-'",
  "- NA",
  "- ''"
)

writeLines(control_lines, CONTROL_FILE)

log_msg("Wrote R/qtl2 control file:")
log_msg(CONTROL_FILE)
log_msg("")

############################################################
# 13. Read cross object
############################################################

log_msg("Reading cross object with read_cross2()...")

cross <- read_cross2(CONTROL_FILE)

capture.output(
  summary(cross),
  file = file.path(DIR_LOGS, "cross2_summary.txt")
)

log_msg("Summary of cross object saved to 09_logs/cross2_summary.txt")

check_result <- check_cross2(cross)

capture.output(
  check_result,
  file = file.path(DIR_LOGS, "check_cross2_output.txt")
)

log_msg("check_cross2 output saved to 09_logs/check_cross2_output.txt")
log_msg("")

saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_before_duplicate_drop.rds"))

############################################################
# 14. Duplicate marker filtering inside R/qtl2
############################################################

log_msg("Finding duplicate markers using R/qtl2...")

dup_markers <- find_dup_markers(cross)

dup_table <- data.table(
  duplicate_group = integer(),
  representative = character(),
  duplicate_marker = character()
)

if (length(dup_markers) > 0) {
  for (i in seq_along(dup_markers)) {
    group <- dup_markers[[i]]
    if (length(group) > 1) {
      tmp <- data.table(
        duplicate_group = i,
        representative = group[1],
        duplicate_marker = group[-1]
      )
      dup_table <- rbind(dup_table, tmp)
    }
  }
}

fwrite(
  dup_table,
  file.path(DIR_QC, "duplicate_markers_qtl2.csv")
)

log_msg("Duplicate marker groups: ", length(dup_markers))
log_msg("Duplicate markers to drop: ", nrow(dup_table))

if (DROP_DUPLICATE_MARKERS && nrow(dup_table) > 0) {
  markers_to_drop <- dup_table$duplicate_marker
  cross <- drop_markers(cross, markers_to_drop)
  log_msg("Dropped duplicate markers.")
  log_msg("Markers remaining: ", sum(n_mar(cross)))
}

log_msg("")

saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_markerQC_noDup.rds"))

############################################################
# 15. Map diagnostics
############################################################

log_msg("Checking map gaps...")

map_gaps <- tryCatch(
  {
    find_map_gaps(cross$gmap, min_gap = 20)
  },
  error = function(e) {
    data.frame(note = paste("find_map_gaps failed:", e$message))
  }
)

write.csv(
  map_gaps,
  file.path(DIR_QC, "map_gaps_larger_than_20cM.csv"),
  row.names = FALSE
)

############################################################
# 16. Calculate genotype probabilities
############################################################

log_msg("Inserting pseudomarkers every ", STEP_CM, " cM...")

map <- insert_pseudomarkers(cross$gmap, step = STEP_CM)

log_msg("Calculating genotype probabilities with error_prob = ", ERROR_PROB, "...")

probs <- calc_genoprob(
  cross,
  map,
  error_prob = ERROR_PROB,
  cores = CORES
)

probs <- clean(probs)

saveRDS(map, file.path(DIR_OBJECTS, "map_with_pseudomarkers.rds"))
saveRDS(probs, file.path(DIR_OBJECTS, "genotype_probabilities.rds"))

############################################################
# 17. Calculate LOCO kinship matrix
############################################################

log_msg("Calculating LOCO kinship matrix...")

grid <- calc_grid(cross$gmap, step = STEP_CM)
probs_grid <- probs_to_grid(probs, grid)

kinship_loco <- calc_kinship(
  probs_grid,
  type = "loco",
  cores = CORES
)

saveRDS(probs_grid, file.path(DIR_OBJECTS, "genotype_probabilities_grid_for_kinship.rds"))
saveRDS(kinship_loco, file.path(DIR_OBJECTS, "kinship_LOCO.rds"))

############################################################
# 18. Prepare phenotype matrices
############################################################

pheno <- cross$pheno

available_traits <- colnames(pheno)

quant_traits <- intersect(quant_traits, available_traits)
binary_traits <- intersect(binary_traits, available_traits)

pheno_quant <- pheno[, quant_traits, drop = FALSE]
pheno_binary <- pheno[, binary_traits, drop = FALSE]

log_msg("Final quantitative traits for LMM: ", ncol(pheno_quant))
log_msg("Final binary traits for logistic scan: ", ncol(pheno_binary))
log_msg("")

write.csv(
  data.frame(trait = colnames(pheno_quant)),
  file.path(DIR_QC, "traits_scanned_quantitative_LMM.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(trait = colnames(pheno_binary)),
  file.path(DIR_QC, "traits_scanned_binary_logistic.csv"),
  row.names = FALSE
)

############################################################
# 19. Quantitative trait LMM genome scan
############################################################

if (ncol(pheno_quant) > 0) {
  
  log_msg("Running LMM genome scan for quantitative traits...")
  
  out_lmm <- scan1(
    probs,
    pheno_quant,
    kinship = kinship_loco,
    cores = CORES
  )
  
  saveRDS(out_lmm, file.path(DIR_OBJECTS, "scan1_LMM_LOCO_all_quantitative_traits.rds"))
  
  out_lmm_df <- as.data.frame(out_lmm)
  out_lmm_df$position_id <- rownames(out_lmm_df)
  out_lmm_df <- out_lmm_df[, c("position_id", setdiff(names(out_lmm_df), "position_id"))]
  
  write.csv(
    out_lmm_df,
    file.path(DIR_SCANS, "scan1_LMM_LOCO_LOD_scores_all_quantitative_traits.csv"),
    row.names = FALSE,
    na = ""
  )
  
  ##########################################################
  # 20. LMM permutations
  ##########################################################
  
  log_msg("Running LMM permutations for quantitative traits...")
  
  perm_lmm <- scan1perm(
    probs,
    pheno_quant,
    kinship = kinship_loco,
    n_perm = N_PERM,
    cores = CORES
  )
  
  saveRDS(perm_lmm, file.path(DIR_OBJECTS, "scan1perm_LMM_LOCO_quantitative_traits.rds"))
  
  thresholds_05_lmm <- extract_perm_thresholds(
    perm_obj = perm_lmm,
    alpha = 0.05,
    trait_names = colnames(pheno_quant)
  )
  
  thresholds_20_lmm <- extract_perm_thresholds(
    perm_obj = perm_lmm,
    alpha = 0.20,
    trait_names = colnames(pheno_quant)
  )
  
  thresholds_lmm <- data.frame(
    trait = colnames(pheno_quant),
    lod_threshold_05 = as.numeric(thresholds_05_lmm[colnames(pheno_quant)]),
    lod_threshold_20 = as.numeric(thresholds_20_lmm[colnames(pheno_quant)])
  )
  
  write.csv(
    thresholds_lmm,
    file.path(DIR_SCANS, "permutation_thresholds_LMM_LOCO_quantitative_traits.csv"),
    row.names = FALSE
  )
  
  ##########################################################
  # 21. Peak detection
  ##########################################################
  
  log_msg("Finding QTL peaks for quantitative traits...")
  
  peaks_lmm_05 <- find_peaks(
    out_lmm,
    map,
    threshold = thresholds_05_lmm,
    drop = LOD_DROP,
    expand2markers = TRUE
  )
  
  peaks_lmm_20 <- find_peaks(
    out_lmm,
    map,
    threshold = thresholds_20_lmm,
    drop = LOD_DROP,
    expand2markers = TRUE
  )
  
  write.csv(
    peaks_lmm_05,
    file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_alpha_0.05.csv"),
    row.names = FALSE,
    na = ""
  )
  
  write.csv(
    peaks_lmm_20,
    file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_suggestive_alpha_0.20.csv"),
    row.names = FALSE,
    na = ""
  )
  
  ##########################################################
  # 22. Genome-wide heatmap
  ##########################################################
  
  log_msg("Plotting genome-wide LOD heatmap...")
  
  pdf(
    file.path(DIR_PLOTS_LOD, "LOD_heatmap_all_quantitative_traits_LMM_LOCO.pdf"),
    width = 14,
    height = max(8, 0.20 * ncol(out_lmm))
  )
  plot_scan1_heatmap(out_lmm, map)
  dev.off()
  
  ##########################################################
  # 23. Per-trait LOD plots
  ##########################################################
  
  log_msg("Plotting per-trait LOD curves...")
  
  for (tr in colnames(out_lmm)) {
    
    safe_tr <- safe_filename(tr)
    
    pdf(
      file.path(DIR_PLOTS_LOD, paste0("LOD_LMM_LOCO_", safe_tr, ".pdf")),
      width = 12,
      height = 5
    )
    
    ymx <- max(out_lmm[, tr], na.rm = TRUE)
    ymax <- max(ymx, thresholds_05_lmm[tr], thresholds_20_lmm[tr], na.rm = TRUE) * 1.10
    
    plot(
      out_lmm,
      map,
      lodcolumn = tr,
      main = paste0("LMM LOCO QTL scan: ", tr),
      ylab = "LOD score",
      ylim = c(0, ymax)
    )
    
    abline(h = thresholds_05_lmm[tr], col = "red", lty = 2, lwd = 2)
    abline(h = thresholds_20_lmm[tr], col = "blue", lty = 3, lwd = 2)
    
    legend(
      "topright",
      legend = c("alpha = 0.05", "suggestive alpha = 0.20"),
      col = c("red", "blue"),
      lty = c(2, 3),
      lwd = 2,
      bg = "white"
    )
    
    dev.off()
  }
  
  ##########################################################
  # 24. QTL effect plots at detected suggestive peaks
  ##########################################################
  
  log_msg("Creating QTL effect plots for detected quantitative peaks...")
  
  if (nrow(peaks_lmm_20) > 0) {
    
    peaks_dt <- as.data.table(peaks_lmm_20)
    
    if (!"lodcolumn" %in% names(peaks_dt)) {
      stop("Could not find column 'lodcolumn' in peaks table.")
    }
    
    setorder(peaks_dt, lodcolumn, -lod)
    
    peaks_dt[, rank_within_trait := seq_len(.N), by = lodcolumn]
    peaks_dt <- peaks_dt[rank_within_trait <= MAX_EFFECT_PLOTS_PER_TRAIT]
    
    for (i in seq_len(nrow(peaks_dt))) {
      
      tr  <- peaks_dt$lodcolumn[i]
      chr <- as.character(peaks_dt$chr[i])
      pos <- peaks_dt$pos[i]
      lod <- round(peaks_dt$lod[i], 3)
      
      safe_tr <- safe_filename(tr)
      safe_chr <- safe_filename(chr)
      
      coef_obj <- tryCatch(
        {
          scan1coef(
            probs[, chr],
            pheno_quant[, tr, drop = FALSE],
            kinship = kinship_loco[[chr]]
          )
        },
        error = function(e) {
          message("scan1coef failed for ", tr, " chr ", chr, ": ", e$message)
          NULL
        }
      )
      
      if (!is.null(coef_obj)) {
        
        pdf(
          file.path(
            DIR_PLOTS_COEF,
            paste0("QTL_effect_", safe_tr, "_chr", safe_chr, "_pos", round(pos, 2), ".pdf")
          ),
          width = 8,
          height = 5
        )
        
        plot(
          coef_obj,
          map[chr],
          main = paste0(
            "QTL effects: ", tr,
            " | chr ", chr,
            " | pos ", round(pos, 2),
            " cM | LOD ", lod
          ),
          ylab = "Estimated phenotype mean"
        )
        
        abline(v = pos, lty = 2, col = "red")
        
        dev.off()
      }
    }
  } else {
    log_msg("No suggestive quantitative peaks found at alpha = 0.20.")
  }
}

############################################################
# 25. Binary trait scans
############################################################

if (RUN_BINARY_TRAITS && ncol(pheno_binary) > 0) {
  
  log_msg("Running binary/logistic QTL scans without kinship...")
  log_msg("Note: R/qtl2 binary scan does not include kinship.")
  
  out_bin <- scan1(
    probs,
    pheno_binary,
    model = "binary",
    cores = CORES
  )
  
  saveRDS(out_bin, file.path(DIR_BINARY, "scan1_binary_traits_logistic_no_kinship.rds"))
  
  out_bin_df <- as.data.frame(out_bin)
  out_bin_df$position_id <- rownames(out_bin_df)
  out_bin_df <- out_bin_df[, c("position_id", setdiff(names(out_bin_df), "position_id"))]
  
  write.csv(
    out_bin_df,
    file.path(DIR_BINARY, "scan1_binary_traits_logistic_LOD_scores.csv"),
    row.names = FALSE,
    na = ""
  )
  
  log_msg("Running permutations for binary traits...")
  
  perm_bin <- scan1perm(
    probs,
    pheno_binary,
    model = "binary",
    n_perm = N_PERM,
    cores = CORES
  )
  
  saveRDS(perm_bin, file.path(DIR_BINARY, "scan1perm_binary_traits_logistic_no_kinship.rds"))
  
  thresholds_05_bin <- extract_perm_thresholds(
    perm_obj = perm_bin,
    alpha = 0.05,
    trait_names = colnames(pheno_binary)
  )
  
  thresholds_20_bin <- extract_perm_thresholds(
    perm_obj = perm_bin,
    alpha = 0.20,
    trait_names = colnames(pheno_binary)
  )
  
  thresholds_bin <- data.frame(
    trait = colnames(pheno_binary),
    lod_threshold_05 = as.numeric(thresholds_05_bin[colnames(pheno_binary)]),
    lod_threshold_20 = as.numeric(thresholds_20_bin[colnames(pheno_binary)])
  )
  
  
  write.csv(
    thresholds_bin,
    file.path(DIR_BINARY, "permutation_thresholds_binary_traits.csv"),
    row.names = FALSE
  )
  
  peaks_bin_05 <- find_peaks(
    out_bin,
    map,
    threshold = thresholds_05_bin,
    drop = LOD_DROP,
    expand2markers = TRUE
  )
  
  peaks_bin_20 <- find_peaks(
    out_bin,
    map,
    threshold = thresholds_20_bin,
    drop = LOD_DROP,
    expand2markers = TRUE
  )
  
  write.csv(
    peaks_bin_05,
    file.path(DIR_BINARY, "QTL_peaks_binary_traits_alpha_0.05.csv"),
    row.names = FALSE,
    na = ""
  )
  
  write.csv(
    peaks_bin_20,
    file.path(DIR_BINARY, "QTL_peaks_binary_traits_suggestive_alpha_0.20.csv"),
    row.names = FALSE,
    na = ""
  )
  
  for (tr in colnames(out_bin)) {
    
    safe_tr <- safe_filename(tr)
    
    pdf(
      file.path(DIR_BINARY, paste0("LOD_binary_logistic_", safe_tr, ".pdf")),
      width = 12,
      height = 5
    )
    
    ymx <- max(out_bin[, tr], na.rm = TRUE)
    ymax <- max(ymx, thresholds_05_bin[tr], thresholds_20_bin[tr], na.rm = TRUE) * 1.10
    
    plot(
      out_bin,
      map,
      lodcolumn = tr,
      main = paste0("Binary/logistic QTL scan: ", tr),
      ylab = "LOD score",
      ylim = c(0, ymax)
    )
    
    abline(h = thresholds_05_bin[tr], col = "red", lty = 2, lwd = 2)
    abline(h = thresholds_20_bin[tr], col = "blue", lty = 3, lwd = 2)
    
    legend(
      "topright",
      legend = c("alpha = 0.05", "suggestive alpha = 0.20"),
      col = c("red", "blue"),
      lty = c(2, 3),
      lwd = 2,
      bg = "white"
    )
    
    dev.off()
  }
}

############################################################
# 26. Optional sensitivity: binary traits as normal LMM
############################################################

if (RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY && ncol(pheno_binary) > 0) {
  
  log_msg("Running optional sensitivity scan: binary traits as normal LMM...")
  
  out_bin_lmm_sens <- scan1(
    probs,
    pheno_binary,
    kinship = kinship_loco,
    cores = CORES
  )
  
  saveRDS(
    out_bin_lmm_sens,
    file.path(DIR_BINARY, "SENSITIVITY_binary_traits_as_normal_LMM_LOCO.rds")
  )
  
  out_bin_lmm_sens_df <- as.data.frame(out_bin_lmm_sens)
  out_bin_lmm_sens_df$position_id <- rownames(out_bin_lmm_sens_df)
  
  write.csv(
    out_bin_lmm_sens_df,
    file.path(DIR_BINARY, "SENSITIVITY_binary_traits_as_normal_LMM_LOD_scores.csv"),
    row.names = FALSE,
    na = ""
  )
}

############################################################
# 27. Session information
############################################################

capture.output(
  sessionInfo(),
  file = file.path(DIR_LOGS, "sessionInfo.txt")
)

log_msg("")
log_msg("############################################################")
log_msg("Pipeline completed successfully.")
log_msg("Finished: ", as.character(Sys.time()))
log_msg("Main output folder: ", OUTDIR)
log_msg("############################################################")