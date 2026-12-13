############################################################
# Full advanced R/qtl2 QTL pipeline for TEO-only F2 Datura data
# ADVANCED EFFECT VERSION
#
# Adds: genotype-mean effects, additive/dominance effects, BLUPs,
# fit1 fixed-position confidence intervals, raw phenotype-vs-genotype plots,
# and local marker/SNP-like associations around QTL peaks.
#
# Run in RStudio:
#   source("run_TEO_qtl2_ADVANCED_effects_SNPmarker_pipeline.R")
############################################################

required_pkgs <- c("qtl2", "data.table")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(qtl2)
library(data.table)

############################################################
# 1. User settings
############################################################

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

if (is.na(GENO_FILE_ORIGINAL)) stop("No genotype file found.")
if (is.na(GMAP_FILE_ORIGINAL)) stop("No genetic map file found.")
if (!file.exists(PHENO_FILE_ORIGINAL)) stop("Phenotype file not found: ", PHENO_FILE_ORIGINAL)

OUTDIR <- "QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED"

CROSSTYPE  <- "f2"
ALLELES    <- c("A", "B")
STEP_CM    <- 1
ERROR_PROB <- 0.002
CORES <- max(1, parallel::detectCores() - 1)

# Use 100 for testing; for final manuscript analyses use 1000 or 5000.
N_PERM <- 1000

MAX_MARKER_MISSING <- 0.20
DROP_SEGREGATION_DISTORTED <- FALSE
SEG_DISTORTION_P_MIN <- 1e-8
DROP_DUPLICATE_MARKERS <- FALSE
MIN_N_PHENO <- 30
LOD_DROP <- 1.5
RUN_BINARY_TRAITS <- TRUE
RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY <- FALSE

# Advanced outputs
MAKE_TOP_LOD_EFFECTS_FOR_ALL_TRAITS <- TRUE
MAKE_EFFECTS_FOR_SUGGESTIVE_PEAKS <- TRUE
MAX_SUGGESTIVE_PEAKS_PER_TRAIT_FOR_EFFECTS <- 5
PXG_MINPROB <- 0.70
LOCAL_ASSOC_WINDOW_CM <- 10

CHR_ORDER <- as.character(1:12)

############################################################
# 2. Output folders and logging
############################################################

dir.create(OUTDIR, showWarnings = FALSE)
DIR_INPUTS      <- file.path(OUTDIR, "01_qtl2_input_files")
DIR_QC          <- file.path(OUTDIR, "02_marker_QC")
DIR_OBJECTS     <- file.path(OUTDIR, "03_R_objects")
DIR_SCANS       <- file.path(OUTDIR, "04_scan_outputs")
DIR_PEAKS       <- file.path(OUTDIR, "05_peak_tables")
DIR_PLOTS_LOD   <- file.path(OUTDIR, "06_LOD_plots")
DIR_EFFECT_BASE <- file.path(OUTDIR, "07_QTL_effects_advanced")
DIR_EFF_MEAN    <- file.path(DIR_EFFECT_BASE, "07a_genotype_mean_effects_scan1coef")
DIR_EFF_AD      <- file.path(DIR_EFFECT_BASE, "07b_additive_dominance_effects")
DIR_EFF_FIT1    <- file.path(DIR_EFFECT_BASE, "07c_fixed_position_fit1_CI")
DIR_EFF_PXG     <- file.path(DIR_EFFECT_BASE, "07d_raw_phenotype_vs_genotype")
DIR_EFF_BLUP    <- file.path(DIR_EFFECT_BASE, "07e_BLUP_effects_scan1blup")
DIR_LOCAL_ASSOC <- file.path(OUTDIR, "10_local_marker_SNP_like_associations")
DIR_BINARY      <- file.path(OUTDIR, "08_binary_trait_scans")
DIR_LOGS        <- file.path(OUTDIR, "09_logs")

for (d in c(DIR_INPUTS, DIR_QC, DIR_OBJECTS, DIR_SCANS, DIR_PEAKS,
            DIR_PLOTS_LOD, DIR_EFFECT_BASE, DIR_EFF_MEAN, DIR_EFF_AD,
            DIR_EFF_FIT1, DIR_EFF_PXG, DIR_EFF_BLUP, DIR_LOCAL_ASSOC,
            DIR_BINARY, DIR_LOGS)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

LOG_FILE <- file.path(DIR_LOGS, "qtl2_advanced_pipeline_log.txt")
log_msg <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}
writeLines(character(), LOG_FILE)

log_msg("############################################################")
log_msg("R/qtl2 TEO-only ADVANCED LMM QTL pipeline")
log_msg("Started: ", as.character(Sys.time()))
log_msg("############################################################")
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
  x <- sub("^X(?=\\d)", "", x, perl = TRUE)
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(grepl("^[A-Za-z_]", x), x, paste0("m_", x))
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

is_binary_trait <- function(x) {
  ux <- sort(unique(x[!is.na(x)]))
  length(ux) == 2 && all(ux %in% c(0, 1))
}

extract_perm_thresholds <- function(perm_obj, alpha, trait_names) {
  th <- summary(perm_obj, alpha = alpha)
  if (is.data.frame(th)) th <- as.matrix(th)
  if (is.matrix(th)) {
    if (nrow(th) == 1 && ncol(th) == length(trait_names)) {
      v <- as.numeric(th[1, ]); nm <- colnames(th)
    } else if (ncol(th) == 1 && nrow(th) == length(trait_names)) {
      v <- as.numeric(th[, 1]); nm <- rownames(th)
    } else {
      v <- as.numeric(th); nm <- names(th)
    }
  } else {
    v <- as.numeric(th); nm <- names(th)
  }
  if (length(v) != length(trait_names)) {
    stop("Permutation threshold length does not match number of traits. Thresholds: ",
         length(v), "; traits: ", length(trait_names))
  }
  if (is.null(nm) || length(nm) != length(v) || all(is.na(nm)) || all(nm == "")) nm <- trait_names
  names(v) <- nm
  if (!all(trait_names %in% names(v))) names(v) <- trait_names
  v[trait_names]
}

map_to_dt <- function(map_obj, marker_set = NULL) {
  rbindlist(lapply(names(map_obj), function(chr) {
    data.table(chr = as.character(chr),
               position_id = names(map_obj[[chr]]),
               pos = as.numeric(map_obj[[chr]]),
               is_marker = if (is.null(marker_set)) TRUE else names(map_obj[[chr]]) %in% marker_set)
  }))
}

scan_to_dt <- function(scan_obj, map_obj, marker_set = NULL) {
  scan_dt <- as.data.table(as.data.frame(scan_obj), keep.rownames = "position_id")
  map_dt <- map_to_dt(map_obj, marker_set = marker_set)
  merge(map_dt, scan_dt, by = "position_id", all.y = TRUE)
}

get_top_lod_table <- function(scan_obj, map_obj, traits) {
  scan_dt <- scan_to_dt(scan_obj, map_obj)
  rbindlist(lapply(traits, function(tr) {
    tmp <- scan_dt[is.finite(get(tr))]
    if (nrow(tmp) == 0) {
      return(data.table(source = "top_lod_all_traits", lodcolumn = tr,
                        chr = NA_character_, pos = NA_real_, lod = NA_real_,
                        ci_lo = NA_real_, ci_hi = NA_real_))
    }
    i <- which.max(tmp[[tr]])
    data.table(source = "top_lod_all_traits", lodcolumn = tr,
               chr = as.character(tmp$chr[i]), pos = tmp$pos[i], lod = tmp[[tr]][i],
               ci_lo = NA_real_, ci_hi = NA_real_)
  }), fill = TRUE)
}

clean_peak_table_for_effects <- function(peaks_dt, source_label) {
  if (is.null(peaks_dt) || nrow(peaks_dt) == 0) return(data.table())
  peaks_dt <- as.data.table(peaks_dt)
  if (!"lodcolumn" %in% names(peaks_dt)) return(data.table())
  if (!"ci_lo" %in% names(peaks_dt)) peaks_dt[, ci_lo := NA_real_]
  if (!"ci_hi" %in% names(peaks_dt)) peaks_dt[, ci_hi := NA_real_]
  peaks_dt[, source := source_label]
  peaks_dt[, chr := as.character(chr)]
  peaks_dt[, pos := as.numeric(pos)]
  peaks_dt[, lod := as.numeric(lod)]
  peaks_dt[, ci_lo := as.numeric(ci_lo)]
  peaks_dt[, ci_hi := as.numeric(ci_hi)]
  peaks_dt[, .(source, lodcolumn, chr, pos, lod, ci_lo, ci_hi)]
}

safe_coef_columns <- function(coef_obj, preferred = NULL, max_cols = 3) {
  cn <- colnames(coef_obj)
  if (!is.null(preferred)) {
    hit <- intersect(preferred, cn)
    if (length(hit) > 0) return(hit)
  }
  cn[seq_len(min(length(cn), max_cols))]
}

plot_scan1coef_object <- function(coef_obj, map_chr, columns, pdf_file, main, ylab) {
  pdf(pdf_file, width = 8, height = 5)
  par(mar = c(4.1, 4.1, 2.1, 2.6), las = 1)
  plot(coef_obj, map_chr, columns = columns, main = main, ylab = ylab)
  last_coef <- tryCatch(unclass(coef_obj)[nrow(coef_obj), columns], error = function(e) NULL)
  if (!is.null(last_coef)) {
    for (i in seq_along(last_coef)) axis(side = 4, at = last_coef[i], names(last_coef)[i], tick = FALSE)
  }
  dev.off()
}

reorder_named_list <- function(x, chr_order) {
  nm <- names(x)
  chr_present <- chr_order[chr_order %in% nm]
  other_chr <- setdiff(nm, chr_present)
  x[c(chr_present, other_chr)]
}

############################################################
# 4. Read input files
############################################################

log_msg("Reading input files...")
geno_raw <- fread(GENO_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
pheno_raw <- fread(PHENO_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
gmap_raw <- fread(GMAP_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
log_msg("Original genotype dimensions: ", paste(dim(geno_raw), collapse = " x "))
log_msg("Original phenotype dimensions: ", paste(dim(pheno_raw), collapse = " x "))
log_msg("Original map dimensions: ", paste(dim(gmap_raw), collapse = " x "))
log_msg("")

setnames(geno_raw, names(geno_raw)[1], "genotypes_ids")
setnames(pheno_raw, names(pheno_raw)[1], "genotypes_ids")
geno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]
pheno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]

old_names <- names(gmap_raw)
lower_names <- tolower(old_names)
marker_col <- old_names[lower_names %in% c("marker", "markers", "snp", "id", "marker_id")][1]
chr_col    <- old_names[lower_names %in% c("chr", "chromosome", "chrom")][1]
pos_col    <- old_names[lower_names %in% c("pos", "position", "cm", "gpos", "map")][1]
if (is.na(marker_col) | is.na(chr_col) | is.na(pos_col)) stop("Could not identify marker, chr, and pos columns in map file.")
setnames(gmap_raw, marker_col, "marker")
setnames(gmap_raw, chr_col, "chr")
setnames(gmap_raw, pos_col, "pos")
gmap_raw[, marker_original := trimws(as.character(marker))]
gmap_raw[, marker := make_marker_safe(marker_original)]
gmap_raw[, chr := as.character(chr)]
gmap_raw[, pos := as.numeric(pos)]

geno_marker_original <- setdiff(names(geno_raw), "genotypes_ids")
geno_marker_safe <- make_marker_safe(geno_marker_original)
if (any(duplicated(geno_marker_safe))) stop("Duplicated safe marker names in genotype file.")
setnames(geno_raw, old = geno_marker_original, new = geno_marker_safe)
if (any(duplicated(gmap_raw$marker))) stop("Duplicated safe marker names in map file.")

marker_key <- data.table(genotype_marker_original = geno_marker_original,
                         genotype_marker_safe = geno_marker_safe)
map_key <- gmap_raw[, .(map_marker_original = marker_original, map_marker_safe = marker, chr, pos)]
marker_key_full <- merge(marker_key, map_key, by.x = "genotype_marker_safe", by.y = "map_marker_safe", all = TRUE)
fwrite(marker_key_full, file.path(DIR_QC, "marker_name_key_original_to_safe.csv"))

############################################################
# 5. Align individuals and clean phenotypes
############################################################

ids_common <- intersect(geno_raw$genotypes_ids, pheno_raw$genotypes_ids)
log_msg("Individuals in genotype file: ", nrow(geno_raw))
log_msg("Individuals in phenotype file: ", nrow(pheno_raw))
log_msg("Individuals common to both: ", length(ids_common))
log_msg("")
if (length(ids_common) < 50) warning("Fewer than 50 common individuals. Check ID matching.")

geno_raw <- geno_raw[genotypes_ids %in% ids_common]
pheno_raw <- pheno_raw[match(geno_raw$genotypes_ids, pheno_raw$genotypes_ids)]
if (!all(geno_raw$genotypes_ids == pheno_raw$genotypes_ids)) stop("Genotype and phenotype IDs are not aligned.")
fwrite(data.table(genotypes_ids = geno_raw$genotypes_ids), file.path(DIR_QC, "individuals_used_TEO_QTL.csv"))

log_msg("Cleaning phenotype file...")
if ("survival" %in% names(pheno_raw)) {
  surv <- tolower(trimws(as.character(pheno_raw$survival)))
  pheno_raw[, survival_binary := fifelse(surv %in% c("alive", "live", "living", "1", "yes"), 1,
                                         fifelse(surv %in% c("dead", "0", "no"), 0, NA_real_))]
  pheno_raw[, survival := NULL]
}
pheno_cols <- setdiff(names(pheno_raw), "genotypes_ids")
for (tr in pheno_cols) pheno_raw[[tr]] <- suppressWarnings(as.numeric(as.character(pheno_raw[[tr]])))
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
fwrite(trait_summary, file.path(DIR_QC, "phenotype_trait_QC_summary.csv"))
traits_keep <- trait_summary[keep == TRUE, trait]
log_msg("Traits retained after phenotype QC: ", length(traits_keep))
log_msg("Traits removed after phenotype QC: ", sum(!trait_summary$keep))
log_msg("")
pheno_qc <- pheno_raw[, c("genotypes_ids", traits_keep), with = FALSE]

binary_traits <- traits_keep[sapply(pheno_qc[, ..traits_keep], is_binary_trait)]
quant_traits <- setdiff(traits_keep, binary_traits)
if (RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY) quant_traits <- traits_keep
log_msg("Quantitative traits for LMM scan:")
log_msg(paste(quant_traits, collapse = ", "))
log_msg("")
log_msg("Binary traits for logistic scan without kinship:")
log_msg(ifelse(length(binary_traits) == 0, "none", paste(binary_traits, collapse = ", ")))
log_msg("")
PHENO_FILE_QC <- file.path(DIR_INPUTS, "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv")
fwrite(pheno_qc, PHENO_FILE_QC)

############################################################
# 6. Marker QC and R/qtl2 control file
############################################################

log_msg("Performing marker QC...")
marker_cols <- setdiff(names(geno_raw), "genotypes_ids")
markers_in_map <- gmap_raw$marker
common_markers <- intersect(marker_cols, markers_in_map)
log_msg("Markers in genotype file: ", length(marker_cols))
log_msg("Markers in map file: ", length(markers_in_map))
log_msg("Markers common to genotype and map after safe-name fix: ", length(common_markers))
log_msg("")
if (length(common_markers) < 100) stop("Very few markers overlap after safe-name conversion.")

geno_qc <- geno_raw[, c("genotypes_ids", common_markers), with = FALSE]
gmap_qc <- gmap_raw[marker %in% common_markers]
gmap_qc[, chr := as.character(chr)]
gmap_qc[, chr_rank := match(chr, CHR_ORDER)]

if (any(is.na(gmap_qc$chr_rank))) {
  extra_chr <- sort(unique(gmap_qc$chr[is.na(gmap_qc$chr_rank)]))
  warning("Some chromosome names were not in CHR_ORDER: ",
          paste(extra_chr, collapse = ", "))
  gmap_qc[is.na(chr_rank), chr_rank := max(match(CHR_ORDER, CHR_ORDER), na.rm = TRUE) + seq_len(.N),
          by = chr]
}

setorder(gmap_qc, chr_rank, pos)
gmap_qc[, chr_rank := NULL]
ordered_markers <- gmap_qc$marker
geno_qc <- geno_qc[, c("genotypes_ids", ordered_markers), with = FALSE]
valid_genotypes <- c("AA", "AB", "BB")
marker_qc <- data.table(marker = ordered_markers, chr = gmap_qc$chr, pos = gmap_qc$pos)
calc_marker_stats <- function(x) {
  x <- as.character(x); x[!(x %in% valid_genotypes)] <- NA
  n_total <- length(x); n_missing <- sum(is.na(x)); n_typed <- n_total - n_missing
  n_AA <- sum(x == "AA", na.rm = TRUE); n_AB <- sum(x == "AB", na.rm = TRUE); n_BB <- sum(x == "BB", na.rm = TRUE)
  obs_classes <- sum(c(n_AA, n_AB, n_BB) > 0)
  missing_rate <- ifelse(n_total > 0, n_missing / n_total, 1)
  if (n_typed >= 10 && obs_classes >= 2) {
    expected <- c(0.25, 0.50, 0.25) * n_typed
    chisq <- suppressWarnings(sum((c(n_AA, n_AB, n_BB) - expected)^2 / expected))
    p_seg <- pchisq(chisq, df = 2, lower.tail = FALSE)
  } else p_seg <- NA_real_
  c(n_total = n_total, n_typed = n_typed, n_missing = n_missing, missing_rate = missing_rate,
    n_AA = n_AA, n_AB = n_AB, n_BB = n_BB, obs_classes = obs_classes, segdist_p = p_seg)
}
stats_mat <- do.call(rbind, lapply(ordered_markers, function(m) calc_marker_stats(geno_qc[[m]])))
marker_qc <- cbind(marker_qc, as.data.table(stats_mat))
marker_qc[, fail_missing := missing_rate > MAX_MARKER_MISSING]
marker_qc[, fail_monomorphic := obs_classes < 2]
marker_qc[, fail_segdist := !is.na(segdist_p) & segdist_p < SEG_DISTORTION_P_MIN]
if (DROP_SEGREGATION_DISTORTED) marker_qc[, keep := !fail_missing & !fail_monomorphic & !fail_segdist] else marker_qc[, keep := !fail_missing & !fail_monomorphic]
fwrite(marker_qc, file.path(DIR_QC, "marker_QC_summary_before_qtl2.csv"))
log_msg("Markers failing missingness filter: ", sum(marker_qc$fail_missing))
log_msg("Markers failing monomorphic filter: ", sum(marker_qc$fail_monomorphic))
log_msg("Markers flagged for extreme segregation distortion: ", sum(marker_qc$fail_segdist, na.rm = TRUE))
log_msg("Markers retained before duplicate-marker filtering: ", sum(marker_qc$keep))
log_msg("")
markers_keep <- marker_qc[keep == TRUE, marker]
geno_qc <- geno_qc[, c("genotypes_ids", markers_keep), with = FALSE]
gmap_qc <- gmap_qc[marker %in% markers_keep]
gmap_qc[, chr := as.character(chr)]
gmap_qc[, chr_rank := match(chr, CHR_ORDER)]

if (any(is.na(gmap_qc$chr_rank))) {
  extra_chr <- sort(unique(gmap_qc$chr[is.na(gmap_qc$chr_rank)]))
  warning("Some chromosome names were not in CHR_ORDER: ",
          paste(extra_chr, collapse = ", "))
  gmap_qc[is.na(chr_rank), chr_rank := max(match(CHR_ORDER, CHR_ORDER), na.rm = TRUE) + seq_len(.N),
          by = chr]
}

setorder(gmap_qc, chr_rank, pos)
gmap_qc[, chr_rank := NULL]
geno_qc <- geno_qc[, c("genotypes_ids", gmap_qc$marker), with = FALSE]

GENO_FILE_QC <- file.path(DIR_INPUTS, "genotypes_TEO_markerQC_SAFE_for_Rqtl2.csv")
GMAP_FILE_QC <- file.path(DIR_INPUTS, "gen_map_TEO_markerQC_SAFE_for_Rqtl2.csv")
fwrite(geno_qc, GENO_FILE_QC)
fwrite(gmap_qc[, .(marker, chr, pos)], GMAP_FILE_QC)

CONTROL_FILE <- file.path(DIR_INPUTS, "controlFile_RQTL_TEO_noCovar_markerQC_SAFE.yaml")
control_lines <- c(
  "# QTL detection for plant resistance Datura TEO-only dataset",
  "crosstype: f2",
  paste0("geno: ", basename(GENO_FILE_QC)),
  paste0("pheno: ", basename(PHENO_FILE_QC)),
  paste0("gmap: ", basename(GMAP_FILE_QC)),
  "alleles:", "- A", "- B",
  "genotypes:", "  AA: 1", "  AB: 2", "  BB: 3",
  "na.strings:", "- '-'", "- NA", "- ''"
)
writeLines(control_lines, CONTROL_FILE)
log_msg("Wrote R/qtl2 control file:")
log_msg(CONTROL_FILE)
log_msg("")

############################################################
# 7. Read cross, duplicate-marker report, probabilities, kinship
############################################################

log_msg("Reading cross object with read_cross2()...")
cross <- read_cross2(CONTROL_FILE)
cross$gmap <- reorder_named_list(cross$gmap, CHR_ORDER)
cross$geno <- reorder_named_list(cross$geno, CHR_ORDER)

if (!is.null(cross$pmap)) {
  cross$pmap <- reorder_named_list(cross$pmap, CHR_ORDER)
}

if (!is.null(cross$founder_geno)) {
  cross$founder_geno <- reorder_named_list(cross$founder_geno, CHR_ORDER)
}
capture.output(summary(cross), file = file.path(DIR_LOGS, "cross2_summary.txt"))
log_msg("Summary of cross object saved to 09_logs/cross2_summary.txt")
check_result <- check_cross2(cross)
capture.output(check_result, file = file.path(DIR_LOGS, "check_cross2_output.txt"))
log_msg("check_cross2 output saved to 09_logs/check_cross2_output.txt")
log_msg("")
saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_before_duplicate_drop.rds"))

log_msg("Finding duplicate markers using R/qtl2...")
dup_markers <- find_dup_markers(cross)
dup_table <- data.table(duplicate_group = integer(), representative = character(), duplicate_marker = character())
if (length(dup_markers) > 0) {
  for (i in seq_along(dup_markers)) {
    group <- dup_markers[[i]]
    if (length(group) > 1) dup_table <- rbind(dup_table, data.table(duplicate_group = i, representative = group[1], duplicate_marker = group[-1]))
  }
}
fwrite(dup_table, file.path(DIR_QC, "duplicate_markers_qtl2_FLAGGED_NOT_DROPPED_by_default.csv"))
log_msg("Duplicate marker groups: ", length(dup_markers))
log_msg("Duplicate markers flagged: ", nrow(dup_table))
if (DROP_DUPLICATE_MARKERS && nrow(dup_table) > 0) {
  cross <- drop_markers(cross, dup_table$duplicate_marker)
  log_msg("Dropped duplicate markers.")
  log_msg("Markers remaining: ", sum(n_mar(cross)))
} else {
  log_msg("Duplicate markers were NOT dropped.")
  log_msg("Markers retained: ", sum(n_mar(cross)))
}
log_msg("")
saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_markerQC_duplicatePolicy_applied.rds"))

log_msg("Checking map gaps...")
map_gaps <- tryCatch(find_map_gaps(cross$gmap, min_gap = 20), error = function(e) data.frame(note = paste("find_map_gaps failed:", e$message)))
write.csv(map_gaps, file.path(DIR_QC, "map_gaps_larger_than_20cM.csv"), row.names = FALSE)

log_msg("Inserting pseudomarkers every ", STEP_CM, " cM...")
map <- insert_pseudomarkers(cross$gmap, step = STEP_CM)
map <- reorder_named_list(map, CHR_ORDER)
CHR_PRESENT <- names(map)
log_msg("Calculating genotype probabilities with error_prob = ", ERROR_PROB, "...")
probs <- calc_genoprob(cross, map, error_prob = ERROR_PROB, cores = CORES)
probs <- clean(probs)
saveRDS(map, file.path(DIR_OBJECTS, "map_with_pseudomarkers.rds"))
saveRDS(probs, file.path(DIR_OBJECTS, "genotype_probabilities.rds"))

log_msg("Calculating LOCO kinship matrix...")
grid <- calc_grid(cross$gmap, step = STEP_CM)
probs_grid <- probs_to_grid(probs, grid)
kinship_loco <- calc_kinship(probs_grid, type = "loco", cores = CORES)
saveRDS(probs_grid, file.path(DIR_OBJECTS, "genotype_probabilities_grid_for_kinship.rds"))
saveRDS(kinship_loco, file.path(DIR_OBJECTS, "kinship_LOCO.rds"))

############################################################
# 8. QTL scans
############################################################

pheno <- cross$pheno
quant_traits <- intersect(quant_traits, colnames(pheno))
binary_traits <- intersect(binary_traits, colnames(pheno))
pheno_quant <- pheno[, quant_traits, drop = FALSE]
pheno_binary <- pheno[, binary_traits, drop = FALSE]
log_msg("Final quantitative traits for LMM: ", ncol(pheno_quant))
log_msg("Final binary traits for logistic scan: ", ncol(pheno_binary))
log_msg("")
write.csv(data.frame(trait = colnames(pheno_quant)), file.path(DIR_QC, "traits_scanned_quantitative_LMM.csv"), row.names = FALSE)
write.csv(data.frame(trait = colnames(pheno_binary)), file.path(DIR_QC, "traits_scanned_binary_logistic.csv"), row.names = FALSE)

out_lmm <- NULL; perm_lmm <- NULL; peaks_lmm_05 <- data.frame(); peaks_lmm_20 <- data.frame()
if (ncol(pheno_quant) > 0) {
  log_msg("Running LMM genome scan for quantitative traits...")
  out_lmm <- scan1(probs, pheno_quant, kinship = kinship_loco, cores = CORES)
  saveRDS(out_lmm, file.path(DIR_OBJECTS, "scan1_LMM_LOCO_all_quantitative_traits.rds"))
  out_lmm_df <- as.data.frame(out_lmm); out_lmm_df$position_id <- rownames(out_lmm_df)
  out_lmm_df <- out_lmm_df[, c("position_id", setdiff(names(out_lmm_df), "position_id"))]
  write.csv(out_lmm_df, file.path(DIR_SCANS, "scan1_LMM_LOCO_LOD_scores_all_quantitative_traits.csv"), row.names = FALSE, na = "")
  
  log_msg("Running LMM permutations for quantitative traits...")
  perm_lmm <- scan1perm(probs, pheno_quant, kinship = kinship_loco, n_perm = N_PERM, cores = CORES)
  saveRDS(perm_lmm, file.path(DIR_OBJECTS, "scan1perm_LMM_LOCO_quantitative_traits.rds"))
  thresholds_05_lmm <- extract_perm_thresholds(perm_lmm, alpha = 0.05, trait_names = colnames(pheno_quant))
  thresholds_20_lmm <- extract_perm_thresholds(perm_lmm, alpha = 0.20, trait_names = colnames(pheno_quant))
  thresholds_lmm <- data.frame(trait = colnames(pheno_quant),
                               lod_threshold_05 = as.numeric(thresholds_05_lmm[colnames(pheno_quant)]),
                               lod_threshold_20 = as.numeric(thresholds_20_lmm[colnames(pheno_quant)]))
  write.csv(thresholds_lmm, file.path(DIR_SCANS, "permutation_thresholds_LMM_LOCO_quantitative_traits.csv"), row.names = FALSE)
  
  log_msg("Finding QTL peaks for quantitative traits...")
  peaks_lmm_05 <- find_peaks(out_lmm, map, threshold = thresholds_05_lmm, drop = LOD_DROP, expand2markers = TRUE)
  peaks_lmm_20 <- find_peaks(out_lmm, map, threshold = thresholds_20_lmm, drop = LOD_DROP, expand2markers = TRUE)
  write.csv(peaks_lmm_05, file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_alpha_0.05.csv"), row.names = FALSE, na = "")
  write.csv(peaks_lmm_20, file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_suggestive_alpha_0.20.csv"), row.names = FALSE, na = "")
  
  log_msg("Plotting genome-wide LOD heatmap...")
  pdf(file.path(DIR_PLOTS_LOD, "LOD_heatmap_all_quantitative_traits_LMM_LOCO.pdf"), width = 14, height = max(8, 0.20 * ncol(out_lmm)))
  plot_scan1_heatmap(out_lmm, map, chr = CHR_PRESENT)
  dev.off()
  
  log_msg("Plotting per-trait LOD curves...")
  for (tr in colnames(out_lmm)) {
    safe_tr <- safe_filename(tr)
    pdf(file.path(DIR_PLOTS_LOD, paste0("LOD_LMM_LOCO_", safe_tr, ".pdf")), width = 12, height = 5)
    ymx <- max(out_lmm[, tr], na.rm = TRUE)
    ymax <- max(ymx, thresholds_05_lmm[tr], thresholds_20_lmm[tr], na.rm = TRUE) * 1.10
    plot(
      out_lmm,
      map,
      lodcolumn = tr,
      chr = CHR_PRESENT,
      main = paste0("LMM LOCO QTL scan: ", tr),
      ylab = "LOD score",
      ylim = c(0, ymax)
    )
    abline(h = thresholds_05_lmm[tr], col = "red", lty = 2, lwd = 2)
    abline(h = thresholds_20_lmm[tr], col = "blue", lty = 3, lwd = 2)
    legend("topright", legend = c("alpha = 0.05", "suggestive alpha = 0.20"), col = c("red", "blue"), lty = c(2, 3), lwd = 2, bg = "white")
    dev.off()
  }
}

############################################################
# 9. Advanced QTL effects and local marker associations
############################################################

effect_targets <- data.table()
if (!is.null(out_lmm) && ncol(pheno_quant) > 0) {
  if (MAKE_TOP_LOD_EFFECTS_FOR_ALL_TRAITS) {
    top_lod <- get_top_lod_table(out_lmm, map, traits = colnames(pheno_quant))
    effect_targets <- rbind(effect_targets, top_lod, fill = TRUE)
    write.csv(top_lod, file.path(DIR_PEAKS, "top_LOD_position_per_quantitative_trait.csv"), row.names = FALSE, na = "")
  }
  if (MAKE_EFFECTS_FOR_SUGGESTIVE_PEAKS && nrow(peaks_lmm_20) > 0) {
    sug <- clean_peak_table_for_effects(as.data.table(peaks_lmm_20), "suggestive_alpha_0.20")
    if (nrow(sug) > 0) {
      setorder(sug, lodcolumn, -lod)
      sug[, rank_within_trait := seq_len(.N), by = lodcolumn]
      sug <- sug[rank_within_trait <= MAX_SUGGESTIVE_PEAKS_PER_TRAIT_FOR_EFFECTS]
      sug[, rank_within_trait := NULL]
      effect_targets <- rbind(effect_targets, sug, fill = TRUE)
    }
  }
  effect_targets <- effect_targets[!is.na(chr) & !is.na(pos)]
  effect_targets[, target_id := paste0(source, "__", lodcolumn, "__chr", chr, "__pos", round(pos, 4))]
  effect_targets <- unique(effect_targets, by = "target_id")
  fwrite(effect_targets, file.path(DIR_EFFECT_BASE, "effect_analysis_targets.csv"))
}

if (nrow(effect_targets) > 0) {
  log_msg("Running advanced QTL effect analyses for ", nrow(effect_targets), " target QTL positions...")
  f2_contrasts <- cbind(mu = c(1, 1, 1), additive = c(-1, 0, 1), dominance = c(-0.5, 1, -0.5))
  rownames(f2_contrasts) <- c("AA", "AB", "BB")
  fixed_effect_summary <- data.table()
  genotype_pxg_summary <- data.table()
  marker_set <- gmap_qc$marker
  scan_dt <- scan_to_dt(out_lmm, map, marker_set = marker_set)
  
  for (ii in seq_len(nrow(effect_targets))) {
    tr <- effect_targets$lodcolumn[ii]
    chr_i <- as.character(effect_targets$chr[ii])
    peak_pos <- as.numeric(effect_targets$pos[ii])
    peak_lod <- as.numeric(effect_targets$lod[ii])
    ci_lo <- suppressWarnings(as.numeric(effect_targets$ci_lo[ii]))
    ci_hi <- suppressWarnings(as.numeric(effect_targets$ci_hi[ii]))
    src <- effect_targets$source[ii]
    safe_tr <- safe_filename(tr); safe_chr <- safe_filename(chr_i)
    tag <- safe_filename(paste0(src, "__", safe_tr, "__chr", safe_chr, "__pos", round(peak_pos, 3)))
    y <- pheno_quant[, tr]
    
    # 9a. Estimated genotype means along chromosome: scan1coef()
    coef_mean <- tryCatch(scan1coef(probs[, chr_i], y, kinship = kinship_loco[[chr_i]]),
                          error = function(e) { log_msg("scan1coef genotype means failed for ", tag, ": ", e$message); NULL })
    if (!is.null(coef_mean)) {
      fwrite(as.data.table(as.data.frame(coef_mean), keep.rownames = "position_id"), file.path(DIR_EFF_MEAN, paste0("scan1coef_genotype_means_", tag, ".csv")))
      cols <- safe_coef_columns(coef_mean, preferred = c("AA", "AB", "BB"), max_cols = 3)
      try(plot_scan1coef_object(coef_mean, map[chr_i], columns = cols,
                                pdf_file = file.path(DIR_EFF_MEAN, paste0("scan1coef_genotype_means_", tag, ".pdf")),
                                main = paste0("Genotype mean effects | ", tr, " | chr ", chr_i),
                                ylab = "Estimated phenotype mean"), silent = TRUE)
    }
    
    # 9b. Additive and dominance effects with F2 contrasts
    coef_ad <- tryCatch(scan1coef(probs[, chr_i], y, kinship = kinship_loco[[chr_i]], contrasts = f2_contrasts),
                        error = function(e) { log_msg("scan1coef additive/dominance failed for ", tag, ": ", e$message); NULL })
    if (!is.null(coef_ad)) {
      fwrite(as.data.table(as.data.frame(coef_ad), keep.rownames = "position_id"), file.path(DIR_EFF_AD, paste0("scan1coef_additive_dominance_", tag, ".csv")))
      cols_ad <- safe_coef_columns(coef_ad, preferred = c("additive", "dominance"), max_cols = 2)
      try(plot_scan1coef_object(coef_ad, map[chr_i], columns = cols_ad,
                                pdf_file = file.path(DIR_EFF_AD, paste0("scan1coef_additive_dominance_", tag, ".pdf")),
                                main = paste0("Additive/dominance effects | ", tr, " | chr ", chr_i),
                                ylab = "Estimated effect"), silent = TRUE)
    }
    
    # 9c. BLUP effects
    blup_obj <- tryCatch(scan1blup(probs[, chr_i], y, kinship = kinship_loco[[chr_i]]),
                         error = function(e) { log_msg("scan1blup failed for ", tag, ": ", e$message); NULL })
    if (!is.null(blup_obj)) {
      fwrite(as.data.table(as.data.frame(blup_obj), keep.rownames = "position_id"), file.path(DIR_EFF_BLUP, paste0("scan1blup_", tag, ".csv")))
      cols_blup <- safe_coef_columns(blup_obj, max_cols = 3)
      try(plot_scan1coef_object(blup_obj, map[chr_i], columns = cols_blup,
                                pdf_file = file.path(DIR_EFF_BLUP, paste0("scan1blup_", tag, ".pdf")),
                                main = paste0("BLUP QTL effects | ", tr, " | chr ", chr_i),
                                ylab = "BLUP effect"), silent = TRUE)
    }
    
    # 9d. Fixed-position QTL effects: pull_genoprobpos() + fit1() + plot_ci()
    fit_fixed <- tryCatch({
      qtl_pr <- pull_genoprobpos(probs, map, chr = chr_i, pos = peak_pos)
      fit1(qtl_pr, y, kinship = kinship_loco[[chr_i]], se = TRUE)
    }, error = function(e) { log_msg("fit1 fixed-position failed for ", tag, ": ", e$message); NULL })
    if (!is.null(fit_fixed)) {
      coef_vec <- fit_fixed$coef; se_vec <- fit_fixed$SE
      fit_dt <- data.table(term = names(coef_vec), estimate = as.numeric(coef_vec), SE = as.numeric(se_vec),
                           chr = chr_i, pos = peak_pos, trait = tr, lod = peak_lod, source = src)
      fwrite(fit_dt, file.path(DIR_EFF_FIT1, paste0("fit1_fixed_position_CI_", tag, ".csv")))
      fixed_effect_summary <- rbind(fixed_effect_summary, fit_dt, fill = TRUE)
      n_plot <- min(3, length(coef_vec), length(se_vec))
      if (n_plot >= 2) {
        pdf(file.path(DIR_EFF_FIT1, paste0("fit1_fixed_position_CI_", tag, ".pdf")), width = 7, height = 5)
        par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
        plot_ci(coef_vec[seq_len(n_plot)], se_vec[seq_len(n_plot)], xlab = "Genotype/effect term", ylab = "Estimate ± 2 SE",
                main = paste0("Fixed-position QTL effect | ", tr, "\nchr ", chr_i, " @ ", round(peak_pos, 2), " cM"))
        dev.off()
      }
    }
    
    # 9e. Raw phenotype vs inferred genotype: maxmarg() + plot_pxg()
    geno_call <- tryCatch(maxmarg(probs, map, chr = chr_i, pos = peak_pos, return_char = TRUE, minprob = PXG_MINPROB),
                          error = function(e) { log_msg("maxmarg failed for ", tag, ": ", e$message); NULL })
    if (!is.null(geno_call)) {
      pxg_dt <- data.table(genotypes_ids = rownames(pheno_quant), trait = tr, phenotype = as.numeric(y),
                           inferred_genotype = as.character(geno_call), chr = chr_i, pos = peak_pos,
                           lod = peak_lod, source = src)
      fwrite(pxg_dt, file.path(DIR_EFF_PXG, paste0("raw_pheno_vs_inferred_genotype_", tag, ".csv")))
      genotype_pxg_summary <- rbind(genotype_pxg_summary,
                                    pxg_dt[, .(n = sum(!is.na(phenotype)), mean = mean(phenotype, na.rm = TRUE),
                                               sd = sd(phenotype, na.rm = TRUE), se = sd(phenotype, na.rm = TRUE) / sqrt(sum(!is.na(phenotype)))),
                                           by = .(trait, chr, pos, lod, source, inferred_genotype)], fill = TRUE)
      pdf(file.path(DIR_EFF_PXG, paste0("raw_pheno_vs_inferred_genotype_", tag, ".pdf")), width = 7, height = 5)
      par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
      plot_pxg(geno_call, y, ylab = tr, SEmult = 2,
               main = paste0("Raw phenotype vs genotype | ", tr, "\nchr ", chr_i, " @ ", round(peak_pos, 2), " cM"))
      dev.off()
    }
    
    # 9f. Local marker/SNP-like association around peak or QTL interval
    # Important: use external variable chr_i; do not use !!chr in data.table.
    lo <- ci_lo; hi <- ci_hi
    if (!is.finite(lo) || !is.finite(hi)) { lo <- peak_pos - LOCAL_ASSOC_WINDOW_CM; hi <- peak_pos + LOCAL_ASSOC_WINDOW_CM }
    local_dt <- scan_dt[chr == chr_i & pos >= lo & pos <= hi & is_marker == TRUE,
                        .(position_id, chr, pos, is_marker, lod = get(tr))]
    if (nrow(local_dt) > 0) {
      local_dt[, trait := tr]
      local_dt[, qtl_peak_pos := peak_pos]
      local_dt[, qtl_peak_lod := peak_lod]
      local_dt[, source := src]
      fwrite(local_dt, file.path(DIR_LOCAL_ASSOC, paste0("local_marker_association_", tag, ".csv")))
      pdf(file.path(DIR_LOCAL_ASSOC, paste0("local_marker_association_", tag, ".pdf")), width = 8, height = 5)
      par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
      plot(local_dt$pos, local_dt$lod, type = "h", xlab = paste0("Chr ", chr_i, " position (cM)"), ylab = "LOD score",
           main = paste0("Local marker/SNP-like associations | ", tr, "\nchr ", chr_i, " interval ", round(lo, 2), "-", round(hi, 2), " cM"))
      points(local_dt$pos, local_dt$lod, pch = 16, cex = 0.6)
      abline(v = peak_pos, col = "red", lty = 2, lwd = 2)
      dev.off()
    }
  }
  if (nrow(fixed_effect_summary) > 0) fwrite(fixed_effect_summary, file.path(DIR_EFF_FIT1, "ALL_fit1_fixed_position_effects_summary.csv"))
  if (nrow(genotype_pxg_summary) > 0) fwrite(genotype_pxg_summary, file.path(DIR_EFF_PXG, "ALL_raw_pheno_vs_genotype_group_summary.csv"))
}

############################################################
# 10. Binary trait scans and binary effect plots
############################################################

if (RUN_BINARY_TRAITS && ncol(pheno_binary) > 0) {
  log_msg("Running binary/logistic QTL scans without kinship...")
  log_msg("Note: R/qtl2 binary scan does not include kinship.")
  out_bin <- scan1(probs, pheno_binary, model = "binary", cores = CORES)
  saveRDS(out_bin, file.path(DIR_BINARY, "scan1_binary_traits_logistic_no_kinship.rds"))
  out_bin_df <- as.data.frame(out_bin); out_bin_df$position_id <- rownames(out_bin_df)
  out_bin_df <- out_bin_df[, c("position_id", setdiff(names(out_bin_df), "position_id"))]
  write.csv(out_bin_df, file.path(DIR_BINARY, "scan1_binary_traits_logistic_LOD_scores.csv"), row.names = FALSE, na = "")
  
  log_msg("Running permutations for binary traits...")
  perm_bin <- scan1perm(probs, pheno_binary, model = "binary", n_perm = N_PERM, cores = CORES)
  saveRDS(perm_bin, file.path(DIR_BINARY, "scan1perm_binary_traits_logistic_no_kinship.rds"))
  thresholds_05_bin <- extract_perm_thresholds(perm_bin, alpha = 0.05, trait_names = colnames(pheno_binary))
  thresholds_20_bin <- extract_perm_thresholds(perm_bin, alpha = 0.20, trait_names = colnames(pheno_binary))
  thresholds_bin <- data.frame(trait = colnames(pheno_binary),
                               lod_threshold_05 = as.numeric(thresholds_05_bin[colnames(pheno_binary)]),
                               lod_threshold_20 = as.numeric(thresholds_20_bin[colnames(pheno_binary)]))
  write.csv(thresholds_bin, file.path(DIR_BINARY, "permutation_thresholds_binary_traits.csv"), row.names = FALSE)
  peaks_bin_05 <- find_peaks(out_bin, map, threshold = thresholds_05_bin, drop = LOD_DROP, expand2markers = TRUE)
  peaks_bin_20 <- find_peaks(out_bin, map, threshold = thresholds_20_bin, drop = LOD_DROP, expand2markers = TRUE)
  write.csv(peaks_bin_05, file.path(DIR_BINARY, "QTL_peaks_binary_traits_alpha_0.05.csv"), row.names = FALSE, na = "")
  write.csv(peaks_bin_20, file.path(DIR_BINARY, "QTL_peaks_binary_traits_suggestive_alpha_0.20.csv"), row.names = FALSE, na = "")
  
  for (tr in colnames(out_bin)) {
    safe_tr <- safe_filename(tr)
    pdf(file.path(DIR_BINARY, paste0("LOD_binary_logistic_", safe_tr, ".pdf")), width = 12, height = 5)
    ymx <- max(out_bin[, tr], na.rm = TRUE)
    ymax <- max(ymx, thresholds_05_bin[tr], thresholds_20_bin[tr], na.rm = TRUE) * 1.10
    plot(out_bin, map, lodcolumn = tr, main = paste0("Binary/logistic QTL scan: ", tr), ylab = "LOD score", ylim = c(0, ymax))
    abline(h = thresholds_05_bin[tr], col = "red", lty = 2, lwd = 2)
    abline(h = thresholds_20_bin[tr], col = "blue", lty = 3, lwd = 2)
    legend("topright", legend = c("alpha = 0.05", "suggestive alpha = 0.20"), col = c("red", "blue"), lty = c(2, 3), lwd = 2, bg = "white")
    dev.off()
  }
  
  bin_top <- get_top_lod_table(out_bin, map, traits = colnames(pheno_binary))
  fwrite(bin_top, file.path(DIR_BINARY, "top_LOD_position_per_binary_trait.csv"))
  for (ii in seq_len(nrow(bin_top))) {
    tr <- bin_top$lodcolumn[ii]; chr_i <- as.character(bin_top$chr[ii]); peak_pos <- as.numeric(bin_top$pos[ii])
    safe_tr <- safe_filename(tr); tag <- safe_filename(paste0("binary_", safe_tr, "_chr", chr_i, "_pos", round(peak_pos, 3)))
    y <- pheno_binary[, tr]
    coef_bin <- tryCatch(scan1coef(probs[, chr_i], y, model = "binary"),
                         error = function(e) { log_msg("binary scan1coef failed for ", tag, ": ", e$message); NULL })
    if (!is.null(coef_bin)) {
      fwrite(as.data.table(as.data.frame(coef_bin), keep.rownames = "position_id"), file.path(DIR_BINARY, paste0("scan1coef_binary_log_odds_", tag, ".csv")))
      cols <- safe_coef_columns(coef_bin, preferred = c("AA", "AB", "BB"), max_cols = 3)
      try(plot_scan1coef_object(coef_bin, map[chr_i], columns = cols,
                                pdf_file = file.path(DIR_BINARY, paste0("scan1coef_binary_log_odds_", tag, ".pdf")),
                                main = paste0("Binary QTL effects | ", tr, " | chr ", chr_i), ylab = "Log-odds effect"), silent = TRUE)
    }
    geno_call <- tryCatch(maxmarg(probs, map, chr = chr_i, pos = peak_pos, return_char = TRUE, minprob = PXG_MINPROB), error = function(e) NULL)
    if (!is.null(geno_call)) {
      pdf(file.path(DIR_BINARY, paste0("raw_binary_pheno_vs_genotype_", tag, ".pdf")), width = 7, height = 5)
      par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
      plot_pxg(geno_call, y, ylab = tr, SEmult = 2,
               main = paste0("Binary phenotype vs genotype | ", tr, "\nchr ", chr_i, " @ ", round(peak_pos, 2), " cM"))
      dev.off()
    }
  }
}

############################################################
# 11. Optional sensitivity: binary traits as normal LMM
############################################################

if (RUN_BINARY_AS_NORMAL_LMM_SENSITIVITY && ncol(pheno_binary) > 0) {
  log_msg("Running optional sensitivity scan: binary traits as normal LMM...")
  out_bin_lmm_sens <- scan1(probs, pheno_binary, kinship = kinship_loco, cores = CORES)
  saveRDS(out_bin_lmm_sens, file.path(DIR_BINARY, "SENSITIVITY_binary_traits_as_normal_LMM_LOCO.rds"))
  out_bin_lmm_sens_df <- as.data.frame(out_bin_lmm_sens)
  out_bin_lmm_sens_df$position_id <- rownames(out_bin_lmm_sens_df)
  write.csv(out_bin_lmm_sens_df, file.path(DIR_BINARY, "SENSITIVITY_binary_traits_as_normal_LMM_LOD_scores.csv"), row.names = FALSE, na = "")
}

############################################################
# 12. Session information
############################################################

capture.output(sessionInfo(), file = file.path(DIR_LOGS, "sessionInfo.txt"))
log_msg("")
log_msg("############################################################")
log_msg("Advanced pipeline completed successfully.")
log_msg("Finished: ", as.character(Sys.time()))
log_msg("Main output folder: ", OUTDIR)
log_msg("############################################################")
