############################################################
# R/qtl2 QTL pipeline for SELECTED herbivore-pressure traits
# TEO-only F2 Datura data
#
# Purpose:
#   1) Use only selected herbivore abundance / pressure phenotypes.
#   2) Check that phenotype IDs match the genotype IDs used for QTL mapping.
#   3) Reorder phenotypes to match genotype order.
#   4) Run R/qtl2 LMM genome scans with LOCO kinship.
#   5) Produce permutation thresholds, QTL peak tables, top-LOD tables,
#      LOD plots, effect estimates, genotype-by-phenotype plots,
#      and local marker association tables around peaks.
#   6) Optionally compare herbivore top-LOD peaks with previous trait top-LOD peaks.
#
# How to run in RStudio:
# Local working-directory example omitted.
#   source("run_TEO_qtl2_HERBIVORE_PRESSURE_SELECTED_traits.R")
#
# Notes:
#   - This script assumes the genotype file contains F2 genotype calls AA/AB/BB.
#   - The phenotype file must contain genotypes_ids as the first ID column.
#   - All selected herbivore traits are treated as quantitative traits.
############################################################

############################################################
# 0. Packages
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

# Leave as NULL if you already setwd() manually before source().
# Otherwise, uncomment and edit this line.
# Local working-directory example omitted.
WORKDIR <- NULL
if (!is.null(WORKDIR)) setwd(WORKDIR)

# Input files in your QTL_2026 folder
GENO_FILE_ORIGINAL  <- "genotypes_TEO_markerNames_SAFE_for_Rqtl2.csv"
GMAP_FILE_ORIGINAL  <- "gen_map_markerNames_SAFE_for_Rqtl2.csv"
PHENO_FILE_ORIGINAL <- "phenotypes_TEO_herbivore_pressure_DERIVED_for_Rqtl2.csv"

# Output folder for this specific herbivore-pressure analysis
OUTDIR <- "QTL2_TEO_HERBIVORE_PRESSURE_SELECTED_LMM_LOCO"

# Cross and R/qtl2 settings
CROSSTYPE  <- "f2"
ALLELES    <- c("A", "B")
STEP_CM    <- 1
ERROR_PROB <- 0.002
CORES      <- max(1, parallel::detectCores() - 1)

# Final manuscript run: use 1000 or 5000.
# For quick testing: use 100.
N_PERM <- 1000

# Marker and phenotype QC
MAX_MARKER_MISSING <- 0.10
DROP_SEGREGATION_DISTORTED <- FALSE
SEG_DISTORTION_P_MIN <- 1e-8
DROP_DUPLICATE_MARKERS <- FALSE
MIN_N_PHENO <- 30
LOD_DROP <- 1.5

# Advanced outputs
MAKE_TOP_LOD_EFFECTS_FOR_ALL_TRAITS <- TRUE
MAKE_EFFECTS_FOR_SUGGESTIVE_PEAKS <- TRUE
MAX_SUGGESTIVE_PEAKS_PER_TRAIT_FOR_EFFECTS <- 5
PXG_MINPROB <- 0.70
LOCAL_ASSOC_WINDOW_CM <- 10
OVERLAP_WINDOW_CM <- 10

# Chromosome order expected for Datura map
CHR_ORDER <- as.character(1:12)

# Selected herbivore traits only
SELECTED_TRAITS <- c(
  "log1p_adult_ld_15",
  "log1p_adult_ld_30",
  "log1p_adult_ld_45",
  "log1p_adult_ep_15",
  "log1p_adult_ep_30",
  "log1p_adult_ep_45",
  "log1p_adult_ts_15",
  "log1p_adult_ts_30",
  "log1p_adult_ts_45",
  "log1p_adult_ts_fruits",
  "log1p_larva_ld_15",
  "log1p_larva_ld_30",
  "log1p_larva_ld_45",
  "log1p_cluster_ld_15",
  "log1p_cluster_ld_30",
  "log1p_cluster_ld_45",
  "herbivore_pressure_15_zmean",
  "herbivore_pressure_30_zmean",
  "herbivore_pressure_45_zmean"
)

############################################################
# 2. Output folders and logging
############################################################

dir.create(OUTDIR, showWarnings = FALSE)
DIR_INPUTS      <- file.path(OUTDIR, "01_qtl2_input_files")
DIR_QC          <- file.path(OUTDIR, "02_QC")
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
DIR_LOCAL_ASSOC <- file.path(OUTDIR, "08_local_marker_SNP_like_associations")
DIR_OVERLAPS    <- file.path(OUTDIR, "09_overlap_with_previous_QTLs")
DIR_LOGS        <- file.path(OUTDIR, "10_logs")
DIR_CORR        <- file.path(OUTDIR, "11_trait_correlations")

for (d in c(DIR_INPUTS, DIR_QC, DIR_OBJECTS, DIR_SCANS, DIR_PEAKS,
            DIR_PLOTS_LOD, DIR_EFFECT_BASE, DIR_EFF_MEAN, DIR_EFF_AD,
            DIR_EFF_FIT1, DIR_EFF_PXG, DIR_EFF_BLUP, DIR_LOCAL_ASSOC,
            DIR_OVERLAPS, DIR_LOGS, DIR_CORR)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

LOG_FILE <- file.path(DIR_LOGS, "qtl2_herbivore_pressure_pipeline_log.txt")
writeLines(character(), LOG_FILE)
log_msg <- function(...) {
  txt <- paste0(..., collapse = "")
  cat(txt, "\n")
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
}

log_msg("############################################################")
log_msg("R/qtl2 TEO-only SELECTED HERBIVORE-PRESSURE QTL pipeline")
log_msg("Started: ", as.character(Sys.time()))
log_msg("############################################################")
log_msg("Working directory: ", getwd())
log_msg("Genotype file: ", GENO_FILE_ORIGINAL)
log_msg("Phenotype file: ", PHENO_FILE_ORIGINAL)
log_msg("Genetic map file: ", GMAP_FILE_ORIGINAL)
log_msg("Output folder: ", OUTDIR)
log_msg("Cores: ", CORES)
log_msg("Permutations: ", N_PERM)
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

cluster_top_lod_regions <- function(top_dt, window_cm = 10) {
  if (nrow(top_dt) == 0) return(data.table())
  dt <- copy(as.data.table(top_dt))
  dt <- dt[!is.na(chr) & is.finite(pos)]
  dt[, chr := as.character(chr)]
  dt[, pos := as.numeric(pos)]
  setorder(dt, chr, pos)
  out <- data.table()
  cluster_id <- 0
  for (cc in unique(dt$chr)) {
    tmp <- dt[chr == cc]
    if (nrow(tmp) == 0) next
    cluster_id <- cluster_id + 1
    current_start <- tmp$pos[1]
    current_end <- tmp$pos[1]
    members <- list(tmp[1])
    if (nrow(tmp) > 1) {
      for (i in 2:nrow(tmp)) {
        if (tmp$pos[i] <= current_end + window_cm) {
          current_end <- max(current_end, tmp$pos[i])
          members[[length(members) + 1]] <- tmp[i]
        } else {
          block <- rbindlist(members, fill = TRUE)
          out <- rbind(out, data.table(
            top_region_id = paste0("HREGION_", cluster_id),
            chr = cc,
            region_start_cm = min(block$pos, na.rm = TRUE),
            region_end_cm = max(block$pos, na.rm = TRUE),
            n_traits = uniqueN(block$lodcolumn),
            traits = paste(unique(block$lodcolumn), collapse = ";"),
            max_lod = max(block$lod, na.rm = TRUE),
            trait_with_max_lod = block$lodcolumn[which.max(block$lod)]
          ), fill = TRUE)
          cluster_id <- cluster_id + 1
          current_start <- tmp$pos[i]
          current_end <- tmp$pos[i]
          members <- list(tmp[i])
        }
      }
    }
    block <- rbindlist(members, fill = TRUE)
    out <- rbind(out, data.table(
      top_region_id = paste0("HREGION_", cluster_id),
      chr = cc,
      region_start_cm = min(block$pos, na.rm = TRUE),
      region_end_cm = max(block$pos, na.rm = TRUE),
      n_traits = uniqueN(block$lodcolumn),
      traits = paste(unique(block$lodcolumn), collapse = ";"),
      max_lod = max(block$lod, na.rm = TRUE),
      trait_with_max_lod = block$lodcolumn[which.max(block$lod)]
    ), fill = TRUE)
  }
  out[]
}

find_previous_toplod_file <- function() {
  candidates <- c(
    file.path("QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED", "05_peak_tables", "top_LOD_position_per_quantitative_trait.csv"),
    file.path("QTL2_TEO_LMM_RESULTS_FIXED_marker_names", "05_peak_tables", "top_LOD_position_per_quantitative_trait.csv"),
    "top_LOD_position_per_quantitative_trait.csv"
  )
  candidates[file.exists(candidates)][1]
}

############################################################
# 4. Read input files and selected phenotypes
############################################################

log_msg("Reading input files...")
if (!file.exists(GENO_FILE_ORIGINAL)) stop("Genotype file not found: ", GENO_FILE_ORIGINAL)
if (!file.exists(GMAP_FILE_ORIGINAL)) stop("Genetic map file not found: ", GMAP_FILE_ORIGINAL)
if (!file.exists(PHENO_FILE_ORIGINAL)) stop("Phenotype file not found: ", PHENO_FILE_ORIGINAL)

geno_raw  <- fread(GENO_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
gmap_raw  <- fread(GMAP_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
pheno_raw <- fread(PHENO_FILE_ORIGINAL, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))

log_msg("Original genotype dimensions: ", paste(dim(geno_raw), collapse = " x "))
log_msg("Original phenotype dimensions: ", paste(dim(pheno_raw), collapse = " x "))
log_msg("Original map dimensions: ", paste(dim(gmap_raw), collapse = " x "))
log_msg("")

# Standardize ID column names
setnames(geno_raw, names(geno_raw)[1], "genotypes_ids")
setnames(pheno_raw, names(pheno_raw)[1], "genotypes_ids")
geno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]
pheno_raw[, genotypes_ids := trimws(as.character(genotypes_ids))]

# Check selected traits exist
missing_selected <- setdiff(SELECTED_TRAITS, names(pheno_raw))
if (length(missing_selected) > 0) {
  stop("These selected traits are missing from the phenotype file: ", paste(missing_selected, collapse = ", "))
}

# Keep only selected traits, in exactly the requested order
pheno_raw <- pheno_raw[, c("genotypes_ids", SELECTED_TRAITS), with = FALSE]

# Convert all selected phenotypes to numeric
for (tr in SELECTED_TRAITS) {
  pheno_raw[[tr]] <- suppressWarnings(as.numeric(as.character(pheno_raw[[tr]])))
}

############################################################
# 5. Align IDs with genotype file and write reduced phenotype file
############################################################

ids_geno <- geno_raw$genotypes_ids
ids_pheno <- pheno_raw$genotypes_ids
ids_common <- intersect(ids_geno, ids_pheno)

id_summary <- data.table(
  category = c("n_genotype_ids", "n_phenotype_ids", "n_common_ids", "n_genotype_not_in_phenotype", "n_phenotype_not_in_genotype"),
  n = c(length(ids_geno), length(ids_pheno), length(ids_common),
        length(setdiff(ids_geno, ids_pheno)), length(setdiff(ids_pheno, ids_geno)))
)
fwrite(id_summary, file.path(DIR_QC, "ID_alignment_summary.csv"))
fwrite(data.table(genotype_id_not_in_phenotype = setdiff(ids_geno, ids_pheno)), file.path(DIR_QC, "IDs_in_genotype_not_in_phenotype.csv"))
fwrite(data.table(phenotype_id_not_in_genotype = setdiff(ids_pheno, ids_geno)), file.path(DIR_QC, "IDs_in_phenotype_not_in_genotype.csv"))

log_msg("Individuals in genotype file: ", length(ids_geno))
log_msg("Individuals in phenotype file: ", length(ids_pheno))
log_msg("Individuals common to both: ", length(ids_common))
log_msg("Genotype IDs missing from phenotype file: ", length(setdiff(ids_geno, ids_pheno)))
log_msg("Phenotype IDs missing from genotype file: ", length(setdiff(ids_pheno, ids_geno)))
log_msg("")

if (length(ids_common) < 50) stop("Fewer than 50 common IDs. Check ID matching before QTL analysis.")

# Reorder both files to genotype order, but keep only common IDs.
# This ensures the phenotype file is ready for R/qtl2 and follows the genotype order.
geno_raw <- geno_raw[genotypes_ids %in% ids_common]
pheno_aligned <- pheno_raw[match(geno_raw$genotypes_ids, pheno_raw$genotypes_ids)]
if (!all(geno_raw$genotypes_ids == pheno_aligned$genotypes_ids)) stop("Genotype and phenotype IDs are not aligned after matching.")

fwrite(data.table(genotypes_ids = geno_raw$genotypes_ids), file.path(DIR_QC, "individuals_used_HERBIVORE_QTL.csv"))

# Trait QC: retain traits with enough non-missing observations and nonzero variance
trait_summary <- data.table(
  trait = SELECTED_TRAITS,
  n_non_missing = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) sum(!is.na(x))),
  n_missing = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) sum(is.na(x))),
  mean = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) mean(x, na.rm = TRUE)),
  sd = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) sd(x, na.rm = TRUE)),
  variance = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) var(x, na.rm = TRUE)),
  min = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) min(x, na.rm = TRUE)),
  max = sapply(pheno_aligned[, ..SELECTED_TRAITS], function(x) max(x, na.rm = TRUE))
)
trait_summary[, keep := n_non_missing >= MIN_N_PHENO & is.finite(variance) & variance > 0]
fwrite(trait_summary, file.path(DIR_QC, "selected_herbivore_trait_QC_summary.csv"))

traits_keep <- trait_summary[keep == TRUE, trait]
traits_drop <- trait_summary[keep == FALSE, trait]
log_msg("Selected traits requested: ", length(SELECTED_TRAITS))
log_msg("Traits retained after phenotype QC: ", length(traits_keep))
if (length(traits_drop) > 0) log_msg("Traits dropped after phenotype QC: ", paste(traits_drop, collapse = ", "))
log_msg("")

pheno_qc <- pheno_aligned[, c("genotypes_ids", traits_keep), with = FALSE]
PHENO_FILE_QC <- file.path(DIR_INPUTS, "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv")
fwrite(pheno_qc, PHENO_FILE_QC)

############################################################
# 6. Optional trait correlation matrix
############################################################

if (length(traits_keep) >= 2) {
  cor_mat <- cor(as.matrix(pheno_qc[, ..traits_keep]), use = "pairwise.complete.obs")
  fwrite(as.data.table(cor_mat, keep.rownames = "trait"), file.path(DIR_CORR, "selected_herbivore_trait_correlation_matrix.csv"))
  pdf(file.path(DIR_CORR, "selected_herbivore_trait_correlation_heatmap.pdf"), width = 9, height = 8)
  op <- par(no.readonly = TRUE)
  par(mar = c(10, 10, 2, 2), las = 2)
  image(seq_len(ncol(cor_mat)), seq_len(nrow(cor_mat)), t(cor_mat[nrow(cor_mat):1, ]),
        axes = FALSE, xlab = "", ylab = "", main = "Correlation among selected herbivore traits")
  axis(1, at = seq_len(ncol(cor_mat)), labels = colnames(cor_mat), cex.axis = 0.55)
  axis(2, at = seq_len(nrow(cor_mat)), labels = rev(rownames(cor_mat)), cex.axis = 0.55)
  par(op)
  dev.off()
}

############################################################
# 7. Marker names, map names, and marker QC
############################################################

log_msg("Preparing markers and genetic map...")

# Standardize genetic map columns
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

# Standardize genotype marker names
geno_marker_original <- setdiff(names(geno_raw), "genotypes_ids")
geno_marker_safe <- make_marker_safe(geno_marker_original)
if (any(duplicated(geno_marker_safe))) stop("Duplicated safe marker names in genotype file after name cleaning.")
setnames(geno_raw, old = geno_marker_original, new = geno_marker_safe)
if (any(duplicated(gmap_raw$marker))) stop("Duplicated safe marker names in map file after name cleaning.")

marker_key <- data.table(genotype_marker_original = geno_marker_original,
                         genotype_marker_safe = geno_marker_safe)
map_key <- gmap_raw[, .(map_marker_original = marker_original, map_marker_safe = marker, chr, pos)]
marker_key_full <- merge(marker_key, map_key, by.x = "genotype_marker_safe", by.y = "map_marker_safe", all = TRUE)
fwrite(marker_key_full, file.path(DIR_QC, "marker_name_key_original_to_safe.csv"))

marker_cols <- setdiff(names(geno_raw), "genotypes_ids")
markers_in_map <- gmap_raw$marker
common_markers <- intersect(marker_cols, markers_in_map)

log_msg("Markers in genotype file: ", length(marker_cols))
log_msg("Markers in map file: ", length(markers_in_map))
log_msg("Markers common to genotype and map: ", length(common_markers))
log_msg("")
if (length(common_markers) < 100) stop("Very few markers overlap after safe-name conversion.")

geno_qc <- geno_raw[, c("genotypes_ids", common_markers), with = FALSE]
gmap_qc <- gmap_raw[marker %in% common_markers]
gmap_qc[, chr := as.character(chr)]
gmap_qc[, chr_rank := match(chr, CHR_ORDER)]
if (any(is.na(gmap_qc$chr_rank))) {
  extra_chr <- sort(unique(gmap_qc$chr[is.na(gmap_qc$chr_rank)]))
  warning("Some chromosome names were not in CHR_ORDER: ", paste(extra_chr, collapse = ", "))
  gmap_qc[is.na(chr_rank), chr_rank := length(CHR_ORDER) + .GRP, by = chr]
}
setorder(gmap_qc, chr_rank, pos)
gmap_qc[, chr_rank := NULL]
ordered_markers <- gmap_qc$marker
geno_qc <- geno_qc[, c("genotypes_ids", ordered_markers), with = FALSE]

valid_genotypes <- c("AA", "AB", "BB")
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
  if (n_typed >= 10 && obs_classes >= 2) {
    expected <- c(0.25, 0.50, 0.25) * n_typed
    chisq <- suppressWarnings(sum((c(n_AA, n_AB, n_BB) - expected)^2 / expected))
    p_seg <- pchisq(chisq, df = 2, lower.tail = FALSE)
  } else {
    p_seg <- NA_real_
  }
  c(n_total = n_total, n_typed = n_typed, n_missing = n_missing, missing_rate = missing_rate,
    n_AA = n_AA, n_AB = n_AB, n_BB = n_BB, obs_classes = obs_classes, segdist_p = p_seg)
}

marker_qc <- data.table(marker = ordered_markers, chr = gmap_qc$chr, pos = gmap_qc$pos)
stats_mat <- do.call(rbind, lapply(ordered_markers, function(m) calc_marker_stats(geno_qc[[m]])))
marker_qc <- cbind(marker_qc, as.data.table(stats_mat))
marker_qc[, fail_missing := missing_rate > MAX_MARKER_MISSING]
marker_qc[, fail_monomorphic := obs_classes < 2]
marker_qc[, fail_segdist := !is.na(segdist_p) & segdist_p < SEG_DISTORTION_P_MIN]
if (DROP_SEGREGATION_DISTORTED) {
  marker_qc[, keep := !fail_missing & !fail_monomorphic & !fail_segdist]
} else {
  marker_qc[, keep := !fail_missing & !fail_monomorphic]
}
fwrite(marker_qc, file.path(DIR_QC, "marker_QC_summary_before_qtl2.csv"))

log_msg("Markers failing missingness filter: ", sum(marker_qc$fail_missing))
log_msg("Markers failing monomorphic filter: ", sum(marker_qc$fail_monomorphic))
log_msg("Markers flagged for extreme segregation distortion: ", sum(marker_qc$fail_segdist, na.rm = TRUE))
log_msg("Markers retained before duplicate-marker policy: ", sum(marker_qc$keep))
log_msg("")

markers_keep <- marker_qc[keep == TRUE, marker]
geno_qc <- geno_qc[, c("genotypes_ids", markers_keep), with = FALSE]
gmap_qc <- gmap_qc[marker %in% markers_keep]
gmap_qc[, chr := as.character(chr)]
gmap_qc[, chr_rank := match(chr, CHR_ORDER)]
if (any(is.na(gmap_qc$chr_rank))) {
  gmap_qc[is.na(chr_rank), chr_rank := length(CHR_ORDER) + .GRP, by = chr]
}
setorder(gmap_qc, chr_rank, pos)
gmap_qc[, chr_rank := NULL]
geno_qc <- geno_qc[, c("genotypes_ids", gmap_qc$marker), with = FALSE]

GENO_FILE_QC <- file.path(DIR_INPUTS, "genotypes_TEO_HERBIVORE_markerQC_SAFE_for_Rqtl2.csv")
GMAP_FILE_QC <- file.path(DIR_INPUTS, "gen_map_TEO_HERBIVORE_markerQC_SAFE_for_Rqtl2.csv")
fwrite(geno_qc, GENO_FILE_QC)
fwrite(gmap_qc[, .(marker, chr, pos)], GMAP_FILE_QC)

############################################################
# 8. Create R/qtl2 control file and read cross
############################################################

CONTROL_FILE <- file.path(DIR_INPUTS, "controlFile_RQTL_TEO_HERBIVORE_SELECTED_noCovar_markerQC_SAFE.yaml")
control_lines <- c(
  "# QTL detection for selected herbivore-pressure traits, TEO-only F2 dataset",
  paste0("crosstype: ", CROSSTYPE),
  paste0("geno: ", basename(GENO_FILE_QC)),
  paste0("pheno: ", basename(PHENO_FILE_QC)),
  paste0("gmap: ", basename(GMAP_FILE_QC)),
  "alleles:", "- A", "- B",
  "genotypes:", "  AA: 1", "  AB: 2", "  BB: 3",
  "na.strings:", "- '-'", "- NA", "- ''"
)
writeLines(control_lines, CONTROL_FILE)
log_msg("Wrote R/qtl2 control file: ", CONTROL_FILE)
log_msg("")

log_msg("Reading cross object with read_cross2()...")
cross <- read_cross2(CONTROL_FILE)
cross$gmap <- reorder_named_list(cross$gmap, CHR_ORDER)
cross$geno <- reorder_named_list(cross$geno, CHR_ORDER)
if (!is.null(cross$pmap)) cross$pmap <- reorder_named_list(cross$pmap, CHR_ORDER)
if (!is.null(cross$founder_geno)) cross$founder_geno <- reorder_named_list(cross$founder_geno, CHR_ORDER)

capture.output(summary(cross), file = file.path(DIR_LOGS, "cross2_summary.txt"))
check_result <- check_cross2(cross)
capture.output(check_result, file = file.path(DIR_LOGS, "check_cross2_output.txt"))
saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_HERBIVORE_before_duplicate_drop.rds"))

log_msg("Finding duplicate markers using R/qtl2...")
dup_markers <- find_dup_markers(cross)
dup_table <- data.table(duplicate_group = integer(), representative = character(), duplicate_marker = character())
if (length(dup_markers) > 0) {
  for (i in seq_along(dup_markers)) {
    group <- dup_markers[[i]]
    if (length(group) > 1) {
      dup_table <- rbind(dup_table, data.table(duplicate_group = i,
                                               representative = group[1],
                                               duplicate_marker = group[-1]))
    }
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
saveRDS(cross, file.path(DIR_OBJECTS, "cross_TEO_HERBIVORE_markerQC_duplicatePolicy_applied.rds"))

map_gaps <- tryCatch(find_map_gaps(cross$gmap, min_gap = 20),
                     error = function(e) data.frame(note = paste("find_map_gaps failed:", e$message)))
write.csv(map_gaps, file.path(DIR_QC, "map_gaps_larger_than_20cM.csv"), row.names = FALSE)

############################################################
# 9. Genotype probabilities and LOCO kinship
############################################################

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
# 10. LMM QTL scans for selected herbivore traits
############################################################

pheno <- cross$pheno
quant_traits <- intersect(traits_keep, colnames(pheno))
pheno_quant <- pheno[, quant_traits, drop = FALSE]

log_msg("Final quantitative herbivore traits for LMM: ", ncol(pheno_quant))
log_msg("Traits scanned:")
log_msg(paste(colnames(pheno_quant), collapse = ", "))
log_msg("")
write.csv(data.frame(trait = colnames(pheno_quant)), file.path(DIR_QC, "traits_scanned_selected_herbivore_LMM.csv"), row.names = FALSE)

out_lmm <- NULL
perm_lmm <- NULL
peaks_lmm_05 <- data.frame()
peaks_lmm_20 <- data.frame()

if (ncol(pheno_quant) > 0) {
  log_msg("Running LMM LOCO genome scan for selected herbivore traits...")
  out_lmm <- scan1(probs, pheno_quant, kinship = kinship_loco, cores = CORES)
  saveRDS(out_lmm, file.path(DIR_OBJECTS, "scan1_LMM_LOCO_selected_herbivore_traits.rds"))
  out_lmm_df <- as.data.frame(out_lmm)
  out_lmm_df$position_id <- rownames(out_lmm_df)
  out_lmm_df <- out_lmm_df[, c("position_id", setdiff(names(out_lmm_df), "position_id"))]
  write.csv(out_lmm_df, file.path(DIR_SCANS, "scan1_LMM_LOCO_LOD_scores_selected_herbivore_traits.csv"), row.names = FALSE, na = "")

  log_msg("Running LMM permutations for selected herbivore traits...")
  perm_lmm <- scan1perm(probs, pheno_quant, kinship = kinship_loco, n_perm = N_PERM, cores = CORES)
  saveRDS(perm_lmm, file.path(DIR_OBJECTS, "scan1perm_LMM_LOCO_selected_herbivore_traits.rds"))

  thresholds_05_lmm <- extract_perm_thresholds(perm_lmm, alpha = 0.05, trait_names = colnames(pheno_quant))
  thresholds_20_lmm <- extract_perm_thresholds(perm_lmm, alpha = 0.20, trait_names = colnames(pheno_quant))
  thresholds_lmm <- data.frame(trait = colnames(pheno_quant),
                               lod_threshold_05 = as.numeric(thresholds_05_lmm[colnames(pheno_quant)]),
                               lod_threshold_20 = as.numeric(thresholds_20_lmm[colnames(pheno_quant)]))
  write.csv(thresholds_lmm, file.path(DIR_SCANS, "permutation_thresholds_LMM_LOCO_selected_herbivore_traits.csv"), row.names = FALSE)

  log_msg("Finding significant and suggestive QTL peaks for selected herbivore traits...")
  peaks_lmm_05 <- find_peaks(out_lmm, map, threshold = thresholds_05_lmm, drop = LOD_DROP, expand2markers = TRUE)
  peaks_lmm_20 <- find_peaks(out_lmm, map, threshold = thresholds_20_lmm, drop = LOD_DROP, expand2markers = TRUE)
  write.csv(peaks_lmm_05, file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_alpha_0.05_selected_herbivore_traits.csv"), row.names = FALSE, na = "")
  write.csv(peaks_lmm_20, file.path(DIR_PEAKS, "QTL_peaks_LMM_LOCO_suggestive_alpha_0.20_selected_herbivore_traits.csv"), row.names = FALSE, na = "")

  log_msg("Writing top-LOD position per herbivore trait...")
  top_lod <- get_top_lod_table(out_lmm, map, traits = colnames(pheno_quant))
  write.csv(top_lod, file.path(DIR_PEAKS, "top_LOD_position_per_selected_herbivore_trait.csv"), row.names = FALSE, na = "")
  top_regions <- cluster_top_lod_regions(top_lod, window_cm = OVERLAP_WINDOW_CM)
  fwrite(top_regions, file.path(DIR_PEAKS, paste0("top_LOD_regions_clustered_window_", OVERLAP_WINDOW_CM, "cM.csv")))

  log_msg("Plotting genome-wide LOD heatmap...")
  pdf(file.path(DIR_PLOTS_LOD, "LOD_heatmap_selected_herbivore_traits_LMM_LOCO.pdf"), width = 14, height = max(8, 0.28 * ncol(out_lmm)))
  plot_scan1_heatmap(out_lmm, map, chr = CHR_PRESENT)
  dev.off()

  log_msg("Plotting per-trait LOD curves...")
  for (tr in colnames(out_lmm)) {
    safe_tr <- safe_filename(tr)
    pdf(file.path(DIR_PLOTS_LOD, paste0("LOD_LMM_LOCO_", safe_tr, ".pdf")), width = 12, height = 5)
    ymx <- max(out_lmm[, tr], na.rm = TRUE)
    ymax <- max(ymx, thresholds_05_lmm[tr], thresholds_20_lmm[tr], na.rm = TRUE) * 1.10
    plot(out_lmm, map, lodcolumn = tr, chr = CHR_PRESENT,
         main = paste0("LMM LOCO QTL scan: ", tr),
         ylab = "LOD score", ylim = c(0, ymax))
    abline(h = thresholds_05_lmm[tr], col = "red", lty = 2, lwd = 2)
    abline(h = thresholds_20_lmm[tr], col = "blue", lty = 3, lwd = 2)
    legend("topright", legend = c("alpha = 0.05", "suggestive alpha = 0.20"),
           col = c("red", "blue"), lty = c(2, 3), lwd = 2, bg = "white")
    dev.off()
  }
}

############################################################
# 11. Advanced QTL effects and local marker associations
############################################################

effect_targets <- data.table()
if (!is.null(out_lmm) && ncol(pheno_quant) > 0) {
  if (MAKE_TOP_LOD_EFFECTS_FOR_ALL_TRAITS) {
    top_lod <- as.data.table(read.csv(file.path(DIR_PEAKS, "top_LOD_position_per_selected_herbivore_trait.csv")))
    effect_targets <- rbind(effect_targets, top_lod, fill = TRUE)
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
  fwrite(effect_targets, file.path(DIR_EFFECT_BASE, "effect_analysis_targets_selected_herbivore_traits.csv"))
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
    safe_tr <- safe_filename(tr)
    safe_chr <- safe_filename(chr_i)
    tag <- safe_filename(paste0(src, "__", safe_tr, "__chr", safe_chr, "__pos", round(peak_pos, 3)))
    y <- pheno_quant[, tr]

    # 11a. Estimated genotype means along chromosome
    coef_mean <- tryCatch(scan1coef(probs[, chr_i], y, kinship = kinship_loco[[chr_i]]),
                          error = function(e) { log_msg("scan1coef genotype means failed for ", tag, ": ", e$message); NULL })
    if (!is.null(coef_mean)) {
      fwrite(as.data.table(as.data.frame(coef_mean), keep.rownames = "position_id"),
             file.path(DIR_EFF_MEAN, paste0("scan1coef_genotype_means_", tag, ".csv")))
      cols <- safe_coef_columns(coef_mean, preferred = c("AA", "AB", "BB"), max_cols = 3)
      try(plot_scan1coef_object(coef_mean, map[chr_i], columns = cols,
                                pdf_file = file.path(DIR_EFF_MEAN, paste0("scan1coef_genotype_means_", tag, ".pdf")),
                                main = paste0("Genotype mean effects | ", tr, " | chr ", chr_i),
                                ylab = "Estimated phenotype mean"), silent = TRUE)
    }

    # 11b. Additive and dominance effects
    coef_ad <- tryCatch(scan1coef(probs[, chr_i], y, kinship = kinship_loco[[chr_i]], contrasts = f2_contrasts),
                        error = function(e) { log_msg("scan1coef additive/dominance failed for ", tag, ": ", e$message); NULL })
    if (!is.null(coef_ad)) {
      fwrite(as.data.table(as.data.frame(coef_ad), keep.rownames = "position_id"),
             file.path(DIR_EFF_AD, paste0("scan1coef_additive_dominance_", tag, ".csv")))
      cols_ad <- safe_coef_columns(coef_ad, preferred = c("additive", "dominance"), max_cols = 2)
      try(plot_scan1coef_object(coef_ad, map[chr_i], columns = cols_ad,
                                pdf_file = file.path(DIR_EFF_AD, paste0("scan1coef_additive_dominance_", tag, ".pdf")),
                                main = paste0("Additive/dominance effects | ", tr, " | chr ", chr_i),
                                ylab = "Estimated effect"), silent = TRUE)
    }

    # 11c. BLUP effects
    blup_obj <- tryCatch(scan1blup(probs[, chr_i], y, kinship = kinship_loco[[chr_i]]),
                         error = function(e) { log_msg("scan1blup failed for ", tag, ": ", e$message); NULL })
    if (!is.null(blup_obj)) {
      fwrite(as.data.table(as.data.frame(blup_obj), keep.rownames = "position_id"),
             file.path(DIR_EFF_BLUP, paste0("scan1blup_", tag, ".csv")))
      cols_blup <- safe_coef_columns(blup_obj, max_cols = 3)
      try(plot_scan1coef_object(blup_obj, map[chr_i], columns = cols_blup,
                                pdf_file = file.path(DIR_EFF_BLUP, paste0("scan1blup_", tag, ".pdf")),
                                main = paste0("BLUP QTL effects | ", tr, " | chr ", chr_i),
                                ylab = "BLUP effect"), silent = TRUE)
    }

    # 11d. Fixed-position QTL effects
    fit_fixed <- tryCatch({
      qtl_pr <- pull_genoprobpos(probs, map, chr = chr_i, pos = peak_pos)
      fit1(qtl_pr, y, kinship = kinship_loco[[chr_i]], se = TRUE)
    }, error = function(e) { log_msg("fit1 fixed-position failed for ", tag, ": ", e$message); NULL })
    if (!is.null(fit_fixed)) {
      coef_vec <- fit_fixed$coef
      se_vec <- fit_fixed$SE
      fit_dt <- data.table(term = names(coef_vec), estimate = as.numeric(coef_vec), SE = as.numeric(se_vec),
                           chr = chr_i, pos = peak_pos, trait = tr, lod = peak_lod, source = src)
      fwrite(fit_dt, file.path(DIR_EFF_FIT1, paste0("fit1_fixed_position_CI_", tag, ".csv")))
      fixed_effect_summary <- rbind(fixed_effect_summary, fit_dt, fill = TRUE)
      n_plot <- min(3, length(coef_vec), length(se_vec))
      if (n_plot >= 2) {
        pdf(file.path(DIR_EFF_FIT1, paste0("fit1_fixed_position_CI_", tag, ".pdf")), width = 7, height = 5)
        par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
        plot_ci(coef_vec[seq_len(n_plot)], se_vec[seq_len(n_plot)],
                xlab = "Genotype/effect term", ylab = "Estimate ± 2 SE",
                main = paste0("Fixed-position QTL effect | ", tr, "\nchr ", chr_i, " @ ", round(peak_pos, 2), " cM"))
        dev.off()
      }
    }

    # 11e. Raw phenotype vs inferred genotype at peak
    geno_call <- tryCatch(maxmarg(probs, map, chr = chr_i, pos = peak_pos, return_char = TRUE, minprob = PXG_MINPROB),
                          error = function(e) { log_msg("maxmarg failed for ", tag, ": ", e$message); NULL })
    if (!is.null(geno_call)) {
      pxg_dt <- data.table(genotypes_ids = rownames(pheno_quant), trait = tr, phenotype = as.numeric(y),
                           inferred_genotype = as.character(geno_call), chr = chr_i, pos = peak_pos,
                           lod = peak_lod, source = src)
      fwrite(pxg_dt, file.path(DIR_EFF_PXG, paste0("raw_pheno_vs_inferred_genotype_", tag, ".csv")))
      genotype_pxg_summary <- rbind(genotype_pxg_summary,
                                    pxg_dt[, .(n = sum(!is.na(phenotype)),
                                               mean = mean(phenotype, na.rm = TRUE),
                                               sd = sd(phenotype, na.rm = TRUE),
                                               se = sd(phenotype, na.rm = TRUE) / sqrt(sum(!is.na(phenotype)))),
                                           by = .(trait, chr, pos, lod, source, inferred_genotype)], fill = TRUE)
      pdf(file.path(DIR_EFF_PXG, paste0("raw_pheno_vs_inferred_genotype_", tag, ".pdf")), width = 7, height = 5)
      par(mar = c(4.1, 4.1, 2.1, 1.1), las = 1)
      plot_pxg(geno_call, y, ylab = tr, SEmult = 2,
               main = paste0("Raw phenotype vs genotype | ", tr, "\nchr ", chr_i, " @ ", round(peak_pos, 2), " cM"))
      dev.off()
    }

    # 11f. Local marker/SNP-like associations around peak or QTL interval
    lo <- ci_lo
    hi <- ci_hi
    if (!is.finite(lo) || !is.finite(hi)) {
      lo <- peak_pos - LOCAL_ASSOC_WINDOW_CM
      hi <- peak_pos + LOCAL_ASSOC_WINDOW_CM
    }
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
      plot(local_dt$pos, local_dt$lod, type = "h",
           xlab = paste0("Chr ", chr_i, " position (cM)"), ylab = "LOD score",
           main = paste0("Local marker associations | ", tr, "\nchr ", chr_i, " interval ", round(lo, 2), "-", round(hi, 2), " cM"))
      points(local_dt$pos, local_dt$lod, pch = 16, cex = 0.6)
      abline(v = peak_pos, col = "red", lty = 2, lwd = 2)
      dev.off()
    }
  }

  if (nrow(fixed_effect_summary) > 0) {
    fwrite(fixed_effect_summary, file.path(DIR_EFF_FIT1, "ALL_fit1_fixed_position_effects_summary.csv"))
  }
  if (nrow(genotype_pxg_summary) > 0) {
    fwrite(genotype_pxg_summary, file.path(DIR_EFF_PXG, "ALL_raw_pheno_vs_genotype_group_summary.csv"))
  }
}

############################################################
# 12. Compare herbivore top-LOD peaks with previous top-LOD table
############################################################

log_msg("Checking for previous top-LOD table to compare with herbivore peaks...")
previous_top_file <- find_previous_toplod_file()
if (!is.na(previous_top_file) && file.exists(previous_top_file)) {
  log_msg("Previous top-LOD file found: ", previous_top_file)
  herb_top <- as.data.table(read.csv(file.path(DIR_PEAKS, "top_LOD_position_per_selected_herbivore_trait.csv")))
  prev_top <- as.data.table(read.csv(previous_top_file))

  # Standardize expected columns
  if (!"lodcolumn" %in% names(prev_top) && "trait" %in% names(prev_top)) setnames(prev_top, "trait", "lodcolumn")
  needed_prev <- c("lodcolumn", "chr", "pos", "lod")
  if (all(needed_prev %in% names(prev_top))) {
    herb_top[, chr := as.character(chr)]
    prev_top[, chr := as.character(chr)]
    herb_top[, pos := as.numeric(pos)]
    prev_top[, pos := as.numeric(pos)]
    herb_top[, lod := as.numeric(lod)]
    prev_top[, lod := as.numeric(lod)]

    overlap_dt <- rbindlist(lapply(seq_len(nrow(herb_top)), function(i) {
      h <- herb_top[i]
      hits <- prev_top[chr == h$chr & is.finite(pos) & abs(pos - h$pos) <= OVERLAP_WINDOW_CM]
      if (nrow(hits) == 0) return(NULL)
      data.table(
        herbivore_trait = h$lodcolumn,
        herbivore_chr = h$chr,
        herbivore_pos = h$pos,
        herbivore_lod = h$lod,
        previous_trait = hits$lodcolumn,
        previous_chr = hits$chr,
        previous_pos = hits$pos,
        previous_lod = hits$lod,
        distance_cm = abs(h$pos - hits$pos),
        overlap_window_cm = OVERLAP_WINDOW_CM
      )
    }), fill = TRUE)

    if (nrow(overlap_dt) > 0) {
      setorder(overlap_dt, herbivore_chr, herbivore_pos, distance_cm)
      fwrite(overlap_dt, file.path(DIR_OVERLAPS, paste0("HERBIVORE_topLOD_vs_previous_topLOD_overlaps_window_", OVERLAP_WINDOW_CM, "cM.csv")))

      overlap_summary <- overlap_dt[, .(
        n_previous_traits_overlapping = uniqueN(previous_trait),
        previous_traits = paste(unique(previous_trait), collapse = ";"),
        min_distance_cm = min(distance_cm, na.rm = TRUE)
      ), by = .(herbivore_trait, herbivore_chr, herbivore_pos, herbivore_lod)]
      fwrite(overlap_summary, file.path(DIR_OVERLAPS, paste0("HERBIVORE_topLOD_overlap_summary_window_", OVERLAP_WINDOW_CM, "cM.csv")))
      log_msg("Overlap table written with ", nrow(overlap_dt), " herbivore-vs-previous top-LOD overlaps.")
    } else {
      fwrite(data.table(note = paste0("No overlaps within ", OVERLAP_WINDOW_CM, " cM.")),
             file.path(DIR_OVERLAPS, paste0("NO_HERBIVORE_topLOD_overlaps_window_", OVERLAP_WINDOW_CM, "cM.csv")))
      log_msg("No overlaps found within ", OVERLAP_WINDOW_CM, " cM.")
    }
  } else {
    log_msg("Previous top-LOD file found, but it does not contain expected columns: ", paste(needed_prev, collapse = ", "))
  }
} else {
  log_msg("No previous top-LOD table found. Skipping overlap comparison.")
}

############################################################
# 13. Session information
############################################################

capture.output(sessionInfo(), file = file.path(DIR_LOGS, "sessionInfo.txt"))
log_msg("")
log_msg("############################################################")
log_msg("Selected herbivore-pressure QTL pipeline completed successfully.")
log_msg("Finished: ", as.character(Sys.time()))
log_msg("Main output folder: ", OUTDIR)
log_msg("############################################################")
