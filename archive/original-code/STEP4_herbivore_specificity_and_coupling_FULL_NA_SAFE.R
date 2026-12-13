############################################################
# STEP 4: HERBIVORE SPECIFICITY AND ECOLOGICAL COUPLING — NA-SAFE VERSION
# Datura stramonium F2 QTL study
#
# This script does NOT rerun QTL scans.
# It integrates:
#   1. Shared TOPREGION / cluster-member information
#   2. Standardized BB-AA effects from the previous module pipeline
#
# Main biological questions
# -------------------------
# 1. Which QTL regions are associated with general herbivore pressure?
# 2. Which QTL regions are specific to EP, LD, or TS?
# 3. Which QTL regions are adult-, larva-, or cluster-specific?
# 4. Which regions affect colonization without detected damage QTL?
# 5. Which regions affect damage/resistance without herbivore-abundance QTL?
# 6. When colonization and damage/resistance colocalize, do their
#    allelic effects agree or become decoupled?
#
# Key focal comparison
# --------------------
# TOPREGION_5 versus TOPREGION_23
#
# Expected working directory
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
#
# Required inputs
# ---------------
# Sharedtoppeaks/
#   TEO_topLOD_combined_cluster_members_window10cM.csv
#
# Module_effect_analysis_STEP4_effect_sizes/
#   STEP4_module_trait_effect_size_summary.csv
#
# Optional input
# --------------
# Module_effect_analysis_STEP4_effect_sizes/
#   STEP4_genotype_group_means_LONG.csv
############################################################

############################
# 0. Packages
############################

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "ragg",
  "scales",
  "patchwork",
  "svglite"
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(data.table)
library(ggplot2)
library(scales)
library(patchwork)

############################
# 1. Paths
############################

ROOT_DIR <- getwd()
SHARED_DIR <- file.path(ROOT_DIR, "Sharedtoppeaks")
STEP4_EFFECT_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP4_effect_sizes"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "Herbivore_specificity_STEP4"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

MEMBER_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_cluster_members_window10cM.csv"
)

EFFECT_FILE <- file.path(
  STEP4_EFFECT_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

GROUP_MEANS_FILE <- file.path(
  STEP4_EFFECT_DIR,
  "STEP4_genotype_group_means_LONG.csv"
)

############################
# 2. User settings
############################

# Focal regions used for the direct comparison figure and table.
FOCAL_REGIONS <- c(
  "TOPREGION_5",
  "TOPREGION_23"
)

# Effects smaller than this absolute standardized value are classified
# as weak when assigning ecological-coupling categories.
EFFECT_DIRECTION_THRESHOLD <- 0.10

# Allele interpretation used in captions and tables.
A_ALLELE_ORIGIN <- paste(
  "A = Teotihuacan allele, low tropane-alkaloid parent"
)

B_ALLELE_ORIGIN <- paste(
  "B = Ticuman allele, high tropane-alkaloid parent"
)

# Output formats.
EXPORT_PDF <- TRUE
EXPORT_SVG <- TRUE

# Biological ordering of herbivore channels.
CHANNEL_LEVELS <- c(
  "General pressure",
  "EP adult",
  "LD adult",
  "LD larva",
  "LD cluster",
  "TS adult",
  "Other herbivore"
)

TAXON_LEVELS <- c(
  "General",
  "EP",
  "LD",
  "TS",
  "Unknown"
)

STAGE_LEVELS <- c(
  "General",
  "Adult",
  "Larva",
  "Cluster",
  "Unknown"
)

DOMAIN_LEVELS <- c(
  "Herbivore colonization",
  "Damage",
  "Resistance"
)

# Colorblind-friendly palettes.
TAXON_COLORS <- c(
  "General" = "#6C6C6C",
  "EP"      = "#0072B2",
  "LD"      = "#D55E00",
  "TS"      = "#009E73",
  "Unknown" = "#999999"
)

DOMAIN_COLORS <- c(
  "Herbivore colonization" = "#6A51A3",
  "Damage"                 = "#D7308F",
  "Resistance"             = "#1B9E77"
)

STAGE_SHAPES <- c(
  "General" = 23,
  "Adult"   = 21,
  "Larva"   = 24,
  "Cluster" = 22,
  "Unknown" = 25
)

COUPLING_COLORS <- c(
  "More colonization + more susceptibility" = "#D55E00",
  "More colonization + less susceptibility" = "#009E73",
  "Less colonization + less susceptibility" = "#0072B2",
  "Less colonization + more susceptibility" = "#CC79A7",
  "Colonization only"                       = "#6A51A3",
  "Damage/resistance only"                  = "#E69F00",
  "Weak or mixed effects"                   = "#777777"
)

SPECIFICITY_COLORS <- c(
  "General pressure only"          = "#6C6C6C",
  "General + taxon-specific"       = "#9467BD",
  "Shared across taxa"             = "#1F77B4",
  "Single taxon, multiple stages"  = "#2CA02C",
  "Taxon- and stage-specific"      = "#FF7F0E",
  "No herbivore QTL"               = "#BDBDBD"
)

############################
# 3. Helper functions
############################

trim_char <- function(x) {
  trimws(as.character(x))
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

safe_paste <- function(x, sep = "; ") {
  x <- unique(as.character(x[!is.na(x) & x != ""]))
  if (length(x) == 0L) return("")
  paste(sort(x), collapse = sep)
}

safe_median <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  median(x)
}

safe_mean <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_min <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x)
}

extract_numeric_component <- function(x) {
  suppressWarnings(
    as.numeric(gsub("[^0-9.-]", "", as.character(x)))
  )
}

extract_first_existing <- function(candidates, available_names) {
  hit <- candidates[candidates %in% available_names]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

sign_consistency <- function(x) {
  x <- x[is.finite(x) & x != 0]
  if (length(x) == 0L) return(NA_real_)
  max(sum(x > 0), sum(x < 0)) / length(x)
}

format_effect <- function(x, digits = 2) {
  ifelse(
    is.na(x),
    "NA",
    sprintf(paste0("%+.", digits, "f"), x)
  )
}

# -----------------------------------------------------------------
# Graphics export.
# PDF and SVG are rendered first in R's temporary directory and then
# copied into the output folder. This reduces macOS write failures in
# long or cloud-synchronised paths.
# -----------------------------------------------------------------

save_plot_multi <- function(
    plot_object,
    filename_stem,
    width,
    height,
    dpi = 600
) {
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

  tiff_file <- file.path(OUTDIR, paste0(filename_stem, ".tiff"))
  png_file  <- file.path(OUTDIR, paste0(filename_stem, ".png"))
  pdf_file  <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))
  svg_file  <- file.path(OUTDIR, paste0(filename_stem, ".svg"))

  for (f in c(tiff_file, png_file, pdf_file, svg_file)) {
    if (file.exists(f)) unlink(f)
  }

  ragg::agg_tiff(
    filename = tiff_file,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw",
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = 300,
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  if (isTRUE(EXPORT_SVG)) {
    tmp_svg <- tempfile(fileext = ".svg")
    svg_ok <- tryCatch(
      {
        svglite::svglite(
          file = tmp_svg,
          width = width,
          height = height,
          bg = "white"
        )
        print(plot_object)
        grDevices::dev.off()
        file.exists(tmp_svg) && file.info(tmp_svg)$size > 0
      },
      error = function(e) {
        if (grDevices::dev.cur() > 1L) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        warning(
          "SVG export failed for ", filename_stem,
          ": ", conditionMessage(e)
        )
        FALSE
      }
    )

    if (isTRUE(svg_ok)) {
      file.copy(tmp_svg, svg_file, overwrite = TRUE)
    }
    if (file.exists(tmp_svg)) unlink(tmp_svg)
  }

  if (isTRUE(EXPORT_PDF)) {
    tmp_pdf <- tempfile(fileext = ".pdf")
    pdf_ok <- tryCatch(
      {
        grDevices::pdf(
          file = tmp_pdf,
          width = width,
          height = height,
          onefile = TRUE,
          family = "Helvetica",
          paper = "special",
          useDingbats = FALSE,
          bg = "white"
        )
        print(plot_object)
        grDevices::dev.off()
        file.exists(tmp_pdf) && file.info(tmp_pdf)$size > 0
      },
      error = function(e) {
        if (grDevices::dev.cur() > 1L) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        warning(
          "PDF export failed for ", filename_stem,
          ": ", conditionMessage(e),
          ". TIFF, PNG and SVG outputs remain available."
        )
        FALSE
      }
    )

    if (isTRUE(pdf_ok)) {
      file.copy(tmp_pdf, pdf_file, overwrite = TRUE)
    }
    if (file.exists(tmp_pdf)) unlink(tmp_pdf)
  }
}

############################
# 4. Trait annotation functions
############################

classify_domain <- function(dataset, trait_class, trait) {
  # Convert missing scalar values to empty strings before comparisons.
  ds <- if (length(dataset) == 0L || is.na(dataset[1])) "" else tolower(trim_char(dataset[1]))
  tc <- if (length(trait_class) == 0L || is.na(trait_class[1])) "" else tolower(trim_char(trait_class[1]))
  x  <- if (length(trait) == 0L || is.na(trait[1])) "" else tolower(trim_char(trait[1]))

  if (
    identical(ds, "herbivore") ||
    grepl("herbivore", tc, fixed = TRUE) ||
    grepl("herbivore_pressure|adult|larva|cluster", x)
  ) {
    return("Herbivore colonization")
  }

  if (
    identical(tc, "damage") ||
    grepl("damage|^dam[0-9]+", x)
  ) {
    return("Damage")
  }

  if (
    identical(tc, "resistance") ||
    grepl("resistance|^r[0-9]+", x)
  ) {
    return("Resistance")
  }

  return("Other")
}

parse_herbivore_taxon <- function(trait) {
  if (length(trait) == 0L || is.na(trait[1])) return("Unknown")
  x <- tolower(trim_char(trait[1]))
  if (!nzchar(x)) return("Unknown")

  if (grepl("herbivore_pressure.*zmean|zmean.*herbivore_pressure", x)) {
    return("General")
  }
  if (grepl("(^|_)ep(_|$)", x)) return("EP")
  if (grepl("(^|_)ld(_|$)", x)) return("LD")
  if (grepl("(^|_)ts(_|$)", x)) return("TS")

  return("Unknown")
}

parse_herbivore_stage <- function(trait) {
  if (length(trait) == 0L || is.na(trait[1])) return("Unknown")
  x <- tolower(trim_char(trait[1]))
  if (!nzchar(x)) return("Unknown")

  if (grepl("herbivore_pressure.*zmean|zmean.*herbivore_pressure", x)) {
    return("General")
  }
  if (grepl("adult", x)) return("Adult")
  if (grepl("larva", x)) return("Larva")
  if (grepl("cluster", x)) return("Cluster")

  return("Unknown")
}

parse_time <- function(trait) {
  if (length(trait) == 0L || is.na(trait[1])) return("Not encoded")
  x <- tolower(trim_char(trait[1]))
  if (!nzchar(x)) return("Not encoded")

  if (grepl("(^|_)15(_|$)", x)) return("Day 15")
  if (grepl("(^|_)30(_|$)", x)) return("Day 30")
  if (grepl("(^|_)45(_|$)", x)) return("Day 45")
  if (grepl("fruit", x)) return("Fruits")
  if (grepl("auc", x)) return("AUC")

  if (grepl("dam1|r1", x)) return("Assessment 1")
  if (grepl("dam2|r2", x)) return("Assessment 2")
  if (grepl("dam3|r3", x)) return("Assessment 3")
  if (grepl("dam4|r4", x)) return("Assessment 4")
  if (grepl("dam5|r5", x)) return("Assessment 5")

  return("Not encoded")
}

make_herbivore_channel <- function(taxon, stage) {
  # mapply() is evaluated for every row, including non-herbivore rows.
  # Therefore missing taxon/stage values must be handled explicitly.
  taxon <- if (length(taxon) == 0L || is.na(taxon[1])) "Unknown" else trim_char(taxon[1])
  stage <- if (length(stage) == 0L || is.na(stage[1])) "Unknown" else trim_char(stage[1])

  if (identical(taxon, "General")) return("General pressure")
  if (identical(taxon, "EP") && identical(stage, "Adult")) return("EP adult")
  if (identical(taxon, "LD") && identical(stage, "Adult")) return("LD adult")
  if (identical(taxon, "LD") && identical(stage, "Larva")) return("LD larva")
  if (identical(taxon, "LD") && identical(stage, "Cluster")) return("LD cluster")
  if (identical(taxon, "TS") && identical(stage, "Adult")) return("TS adult")
  return("Other herbivore")
}

pretty_trait_label <- function(trait, domain, taxon, stage, time) {
  x <- if (length(trait) == 0L || is.na(trait[1])) "Unnamed trait" else trim_char(trait[1])
  domain <- if (length(domain) == 0L || is.na(domain[1])) "Other" else trim_char(domain[1])
  taxon <- if (length(taxon) == 0L || is.na(taxon[1]) || !nzchar(trim_char(taxon[1]))) "Unknown" else trim_char(taxon[1])
  stage <- if (length(stage) == 0L || is.na(stage[1]) || !nzchar(trim_char(stage[1]))) "Unknown" else trim_char(stage[1])
  time <- if (length(time) == 0L || is.na(time[1]) || !nzchar(trim_char(time[1]))) "Not encoded" else trim_char(time[1])

  if (identical(domain, "Herbivore colonization")) {
    if (identical(taxon, "General")) {
      return(paste("General pressure", time, sep = " — "))
    }
    return(paste(taxon, stage, time, sep = " — "))
  }

  x_low <- tolower(x)

  if (identical(domain, "Damage")) {
    if (grepl("auc", x_low)) return("Damage AUC")
    number <- gsub("[^0-9]", "", x_low)
    if (nzchar(number)) return(paste("Damage assessment", number))
    return(gsub("_", " ", x))
  }

  if (identical(domain, "Resistance")) {
    if (grepl("auc", x_low)) return("Resistance AUC")
    number <- gsub("[^0-9]", "", x_low)
    if (nzchar(number)) return(paste("Resistance assessment", number))
    return(gsub("_", " ", x))
  }

  gsub("_", " ", x)
}

############################
# 5. Input checks
############################

input_check <- data.table(
  file_key = c(
    "cluster_members",
    "effect_sizes",
    "genotype_group_means_optional"
  ),
  path = c(
    MEMBER_FILE,
    EFFECT_FILE,
    GROUP_MEANS_FILE
  ),
  required = c(TRUE, TRUE, FALSE)
)

input_check[, exists := file.exists(path)]
input_check[, size_bytes := fifelse(
  exists,
  file.info(path)$size,
  NA_real_
)]
input_check[, status := fifelse(
  exists & size_bytes > 0,
  "OK",
  fifelse(required, "MISSING_REQUIRED", "OPTIONAL_NOT_FOUND")
)]

fwrite(
  input_check,
  file.path(OUTDIR, "STEP4_input_file_check.csv")
)

if (any(input_check$status == "MISSING_REQUIRED")) {
  print(input_check)
  stop(
    "Required input files are missing or empty. ",
    "Check STEP4_input_file_check.csv."
  )
}

############################
# 6. Read and standardize inputs
############################

members <- fread(MEMBER_FILE)
effects <- fread(EFFECT_FILE)

group_means_available <- (
  file.exists(GROUP_MEANS_FILE) &&
  file.info(GROUP_MEANS_FILE)$size > 0
)

if (group_means_available) {
  group_means <- fread(GROUP_MEANS_FILE)
} else {
  group_means <- data.table()
}

# Detect columns in the cluster-member table.
member_cluster_col <- extract_first_existing(
  c("cluster_id", "top_region_id", "region_id"),
  names(members)
)
member_chr_col <- extract_first_existing(
  c("chr", "chromosome"),
  names(members)
)
member_trait_col <- extract_first_existing(
  c("trait", "raw_trait", "lodcolumn", "trait_name"),
  names(members)
)
member_class_col <- extract_first_existing(
  c("trait_class", "class", "phenotype_class"),
  names(members)
)
member_dataset_col <- extract_first_existing(
  c("dataset", "source", "data_source"),
  names(members)
)
member_pos_col <- extract_first_existing(
  c("pos_cm", "peak_pos_cm", "pos", "position", "position_cm"),
  names(members)
)
member_lod_col <- extract_first_existing(
  c("lod", "LOD", "peak_lod", "lod_score"),
  names(members)
)

member_detected <- data.table(
  field = c(
    "cluster",
    "chromosome",
    "trait",
    "trait_class",
    "dataset",
    "position",
    "LOD"
  ),
  detected_column = c(
    member_cluster_col,
    member_chr_col,
    member_trait_col,
    member_class_col,
    member_dataset_col,
    member_pos_col,
    member_lod_col
  )
)

fwrite(
  member_detected,
  file.path(OUTDIR, "STEP4_detected_member_columns.csv")
)

essential_member_fields <- c(
  member_cluster_col,
  member_chr_col,
  member_trait_col,
  member_class_col,
  member_dataset_col
)

if (any(is.na(essential_member_fields))) {
  stop(
    "Could not detect essential columns in the cluster-member file. ",
    "Check STEP4_detected_member_columns.csv."
  )
}

members[, cluster_id := trim_char(get(member_cluster_col))]
members[, chr := trim_char(get(member_chr_col))]
members[, trait := trim_char(get(member_trait_col))]
members[, trait_class := trim_char(get(member_class_col))]
members[, dataset := trim_char(get(member_dataset_col))]

if (!is.na(member_pos_col)) {
  members[, pos_cm := suppressWarnings(as.numeric(get(member_pos_col)))]
} else {
  members[, pos_cm := NA_real_]
}

if (!is.na(member_lod_col)) {
  members[, lod := suppressWarnings(as.numeric(get(member_lod_col)))]
} else {
  members[, lod := NA_real_]
}

# Detect columns in effect-size table.
effect_cluster_col <- extract_first_existing(
  c("cluster_id", "top_region_id", "region_id"),
  names(effects)
)
effect_trait_col <- extract_first_existing(
  c("raw_trait", "trait", "trait_name", "lodcolumn"),
  names(effects)
)
effect_value_col <- extract_first_existing(
  c(
    "BB_minus_AA_z",
    "BB_minus_AA_standardized",
    "effect_BB_minus_AA_z",
    "standardized_effect"
  ),
  names(effects)
)

effect_detected <- data.table(
  field = c("cluster", "trait", "BB_minus_AA_effect"),
  detected_column = c(
    effect_cluster_col,
    effect_trait_col,
    effect_value_col
  )
)

fwrite(
  effect_detected,
  file.path(OUTDIR, "STEP4_detected_effect_columns.csv")
)

if (any(is.na(effect_detected$detected_column))) {
  stop(
    "Could not detect cluster, trait, or BB-minus-AA effect columns ",
    "in STEP4_module_trait_effect_size_summary.csv. ",
    "Check STEP4_detected_effect_columns.csv."
  )
}

effects[, cluster_id := trim_char(get(effect_cluster_col))]
effects[, trait := trim_char(get(effect_trait_col))]
effects[, BB_minus_AA_z := suppressWarnings(
  as.numeric(get(effect_value_col))
)]

# Retain one effect record per region-trait combination.
effects_key <- unique(
  effects[, .(
    cluster_id,
    trait,
    BB_minus_AA_z,
    direction_BB_vs_AA = if (
      "direction_BB_vs_AA" %in% names(effects)
    ) {
      trim_char(direction_BB_vs_AA)
    } else {
      fifelse(
        BB_minus_AA_z > 0,
        "BB_higher",
        fifelse(BB_minus_AA_z < 0, "BB_lower", "No_difference")
      )
    },
    genotype_pattern_z = if (
      "genotype_pattern_z" %in% names(effects)
    ) {
      trim_char(genotype_pattern_z)
    } else {
      NA_character_
    }
  )],
  by = c("cluster_id", "trait")
)

############################
# 7. Annotate traits
############################

trait_annotation <- unique(
  members[, .(
    trait,
    dataset,
    trait_class
  )]
)

trait_annotation[, domain := mapply(
  classify_domain,
  dataset,
  trait_class,
  trait,
  USE.NAMES = FALSE
)]

trait_annotation[, taxon := fifelse(
  domain == "Herbivore colonization",
  vapply(trait, parse_herbivore_taxon, character(1)),
  NA_character_
)]

trait_annotation[, stage := fifelse(
  domain == "Herbivore colonization",
  vapply(trait, parse_herbivore_stage, character(1)),
  NA_character_
)]

trait_annotation[, time := vapply(
  trait,
  parse_time,
  character(1)
)]

trait_annotation[, herbivore_channel := fifelse(
  domain == "Herbivore colonization",
  mapply(
    make_herbivore_channel,
    taxon,
    stage,
    USE.NAMES = FALSE
  ),
  NA_character_
)]

trait_annotation[, trait_label := mapply(
  pretty_trait_label,
  trait,
  domain,
  fifelse(is.na(taxon), "", taxon),
  fifelse(is.na(stage), "", stage),
  time,
  USE.NAMES = FALSE
)]

fwrite(
  trait_annotation,
  file.path(OUTDIR, "TableS1_trait_annotation.csv")
)

members_annot <- merge(
  members,
  trait_annotation,
  by = c("trait", "dataset", "trait_class"),
  all.x = TRUE,
  sort = FALSE
)

# Keep the ecological domains relevant to this step.
relevant_members <- members_annot[
  domain %in% DOMAIN_LEVELS
]

if (nrow(relevant_members) == 0L) {
  stop(
    "No herbivore, damage, or resistance traits were detected. ",
    "Inspect TableS1_trait_annotation.csv."
  )
}

############################
# 8. Trait-level effect table
############################

trait_effects <- merge(
  relevant_members,
  effects_key,
  by = c("cluster_id", "trait"),
  all.x = TRUE,
  sort = FALSE
)

trait_effects[, effect_sign := fifelse(
  is.na(BB_minus_AA_z),
  "Effect unavailable",
  fifelse(
    BB_minus_AA_z > EFFECT_DIRECTION_THRESHOLD,
    "BB higher",
    fifelse(
      BB_minus_AA_z < -EFFECT_DIRECTION_THRESHOLD,
      "BB lower",
      "Weak effect"
    )
  )
)]

setorder(
  trait_effects,
  chr,
  cluster_id,
  domain,
  taxon,
  stage,
  time,
  trait
)

fwrite(
  trait_effects,
  file.path(OUTDIR, "TableS2_trait_level_QTL_effects_annotated.csv")
)

merge_check <- trait_effects[, .(
  n_region_traits = .N,
  n_with_effect = sum(is.finite(BB_minus_AA_z)),
  n_without_effect = sum(!is.finite(BB_minus_AA_z)),
  proportion_with_effect = mean(is.finite(BB_minus_AA_z))
)]

fwrite(
  merge_check,
  file.path(OUTDIR, "STEP4_effect_merge_summary.csv")
)

############################
# 9. Region x herbivore-channel table
############################

herbivore_members <- relevant_members[
  domain == "Herbivore colonization"
]

region_channel <- herbivore_members[
  ,
  .(
    n_hits = .N,
    n_unique_traits = uniqueN(trait),
    traits = safe_paste(trait),
    times = safe_paste(time),
    max_lod = safe_max(lod),
    mean_lod = safe_mean(lod),
    min_position_cm = safe_min(pos_cm),
    max_position_cm = safe_max(pos_cm)
  ),
  by = .(
    cluster_id,
    chr,
    herbivore_channel,
    taxon,
    stage
  )
]

setorder(
  region_channel,
  chr,
  cluster_id,
  herbivore_channel
)

fwrite(
  region_channel,
  file.path(OUTDIR, "TableS3_region_by_herbivore_channel_LONG.csv")
)

region_channel_wide <- dcast(
  region_channel,
  cluster_id + chr ~ herbivore_channel,
  value.var = "n_hits",
  fill = 0
)

fwrite(
  region_channel_wide,
  file.path(OUTDIR, "TableS4_region_by_herbivore_channel_WIDE.csv")
)

############################
# 10. Region specificity summaries
############################

all_relevant_regions <- unique(
  relevant_members[, .(cluster_id, chr)]
)

herbivore_region_summary <- herbivore_members[
  ,
  {
    named_taxa <- sort(unique(
      taxon[
        !is.na(taxon) &
        !taxon %in% c("General", "Unknown", "")
      ]
    ))

    named_stages <- sort(unique(
      stage[
        !is.na(stage) &
        !stage %in% c("General", "Unknown", "")
      ]
    ))

    has_general <- any(taxon == "General", na.rm = TRUE)
    n_named_taxa <- length(named_taxa)
    n_named_stages <- length(named_stages)

    taxonomic_specificity <- if (
      has_general && n_named_taxa == 0L
    ) {
      "General pressure only"
    } else if (
      has_general && n_named_taxa >= 1L
    ) {
      "General + taxon-specific"
    } else if (
      n_named_taxa >= 2L
    ) {
      "Shared across taxa"
    } else if (
      n_named_taxa == 1L
    ) {
      "Single taxon"
    } else {
      "Unresolved"
    }

    life_stage_specificity <- if (
      n_named_stages == 0L && has_general
    ) {
      "General pressure"
    } else if (
      n_named_stages == 1L
    ) {
      paste0(named_stages[1], " only")
    } else if (
      all(c("Adult", "Larva") %in% named_stages)
    ) {
      "Adult + larva"
    } else if (
      n_named_stages >= 2L
    ) {
      "Multiple stages"
    } else {
      "Unresolved"
    }

    overall_specificity <- if (
      has_general && n_named_taxa == 0L
    ) {
      "General pressure only"
    } else if (
      has_general && n_named_taxa >= 1L
    ) {
      "General + taxon-specific"
    } else if (
      n_named_taxa >= 2L
    ) {
      "Shared across taxa"
    } else if (
      n_named_taxa == 1L && n_named_stages >= 2L
    ) {
      "Single taxon, multiple stages"
    } else if (
      n_named_taxa == 1L && n_named_stages <= 1L
    ) {
      "Taxon- and stage-specific"
    } else {
      "No herbivore QTL"
    }

    .(
      n_herbivore_traits = uniqueN(trait),
      n_herbivore_hits = .N,
      n_named_taxa = n_named_taxa,
      named_taxa = paste(named_taxa, collapse = "; "),
      n_named_stages = n_named_stages,
      named_stages = paste(named_stages, collapse = "; "),
      herbivore_channels = safe_paste(herbivore_channel),
      herbivore_times = safe_paste(time),
      has_general_pressure = has_general,
      has_adult = any(stage == "Adult", na.rm = TRUE),
      has_larva = any(stage == "Larva", na.rm = TRUE),
      has_cluster = any(stage == "Cluster", na.rm = TRUE),
      taxonomic_specificity = taxonomic_specificity,
      life_stage_specificity = life_stage_specificity,
      overall_specificity = overall_specificity,
      max_herbivore_lod = safe_max(lod)
    )
  },
  by = .(cluster_id, chr)
]

region_specificity <- merge(
  all_relevant_regions,
  herbivore_region_summary,
  by = c("cluster_id", "chr"),
  all.x = TRUE
)

region_specificity[is.na(n_herbivore_traits), `:=`(
  n_herbivore_traits = 0L,
  n_herbivore_hits = 0L,
  n_named_taxa = 0L,
  named_taxa = "",
  n_named_stages = 0L,
  named_stages = "",
  herbivore_channels = "",
  herbivore_times = "",
  has_general_pressure = FALSE,
  has_adult = FALSE,
  has_larva = FALSE,
  has_cluster = FALSE,
  taxonomic_specificity = "No herbivore QTL",
  life_stage_specificity = "No herbivore QTL",
  overall_specificity = "No herbivore QTL"
)]

fwrite(
  region_specificity,
  file.path(OUTDIR, "TableS5_region_herbivore_specificity_summary.csv")
)

############################
# 11. Functional overlap among colonization, damage, resistance
############################

functional_overlap <- relevant_members[
  ,
  .(
    has_herbivore = any(domain == "Herbivore colonization"),
    has_damage = any(domain == "Damage"),
    has_resistance = any(domain == "Resistance"),
    n_herbivore_traits = uniqueN(
      trait[domain == "Herbivore colonization"]
    ),
    n_damage_traits = uniqueN(trait[domain == "Damage"]),
    n_resistance_traits = uniqueN(trait[domain == "Resistance"]),
    herbivore_traits = safe_paste(
      trait[domain == "Herbivore colonization"]
    ),
    damage_traits = safe_paste(trait[domain == "Damage"]),
    resistance_traits = safe_paste(trait[domain == "Resistance"])
  ),
  by = .(cluster_id, chr)
]

functional_overlap[, functional_scope := fcase(
  has_herbivore & has_damage & has_resistance,
  "Colonization + damage + resistance",

  has_herbivore & has_damage & !has_resistance,
  "Colonization + damage",

  has_herbivore & !has_damage & has_resistance,
  "Colonization + resistance",

  has_herbivore & !has_damage & !has_resistance,
  "Colonization only",

  !has_herbivore & has_damage & has_resistance,
  "Damage + resistance only",

  !has_herbivore & has_damage & !has_resistance,
  "Damage only",

  !has_herbivore & !has_damage & has_resistance,
  "Resistance only",

  default = "Other"
)]

fwrite(
  functional_overlap,
  file.path(OUTDIR, "TableS6_functional_QTL_overlap_summary.csv")
)

############################
# 12. Region-level allelic effects and coupling
############################

region_effect_summary <- trait_effects[
  ,
  {
    herb_eff <- BB_minus_AA_z[domain == "Herbivore colonization"]
    dam_eff  <- BB_minus_AA_z[domain == "Damage"]
    res_eff  <- BB_minus_AA_z[domain == "Resistance"]

    herb_median <- safe_median(herb_eff)
    damage_median <- safe_median(dam_eff)
    resistance_median <- safe_median(res_eff)

    susceptibility_components <- c(
      damage_median,
      if (is.finite(resistance_median)) -resistance_median else NA_real_
    )

    susceptibility_index <- safe_mean(
      susceptibility_components
    )

    .(
      n_herbivore_effects = sum(is.finite(herb_eff)),
      n_damage_effects = sum(is.finite(dam_eff)),
      n_resistance_effects = sum(is.finite(res_eff)),

      herbivore_effect_median = herb_median,
      herbivore_effect_mean = safe_mean(herb_eff),
      herbivore_effect_min = safe_min(herb_eff),
      herbivore_effect_max = safe_max(herb_eff),
      herbivore_sign_consistency = sign_consistency(herb_eff),

      damage_effect_median = damage_median,
      resistance_effect_median = resistance_median,
      susceptibility_index = susceptibility_index,

      outcome_effect_sign_consistency = sign_consistency(
        c(dam_eff, -res_eff)
      ),

      total_effect_traits = sum(is.finite(BB_minus_AA_z))
    )
  },
  by = .(cluster_id, chr)
]

classify_coupling <- function(
    herbivore_effect,
    susceptibility_effect,
    n_herbivore,
    n_outcome,
    threshold = EFFECT_DIRECTION_THRESHOLD
) {
  n_herbivore <- if (length(n_herbivore) == 0L || is.na(n_herbivore[1])) 0L else as.integer(n_herbivore[1])
  n_outcome <- if (length(n_outcome) == 0L || is.na(n_outcome[1])) 0L else as.integer(n_outcome[1])

  if (n_herbivore > 0L && n_outcome == 0L) {
    return("Colonization only")
  }

  if (n_herbivore == 0L && n_outcome > 0L) {
    return("Damage/resistance only")
  }

  if (
    !is.finite(herbivore_effect) ||
    !is.finite(susceptibility_effect)
  ) {
    return("Weak or mixed effects")
  }

  h <- ifelse(
    abs(herbivore_effect) < threshold,
    0,
    sign(herbivore_effect)
  )

  s <- ifelse(
    abs(susceptibility_effect) < threshold,
    0,
    sign(susceptibility_effect)
  )

  if (h > 0 && s > 0) {
    return("More colonization + more susceptibility")
  }
  if (h > 0 && s < 0) {
    return("More colonization + less susceptibility")
  }
  if (h < 0 && s < 0) {
    return("Less colonization + less susceptibility")
  }
  if (h < 0 && s > 0) {
    return("Less colonization + more susceptibility")
  }

  "Weak or mixed effects"
}

region_effect_summary[, n_outcome_effects := (
  n_damage_effects + n_resistance_effects
)]

region_effect_summary[, coupling_class := mapply(
  classify_coupling,
  herbivore_effect_median,
  susceptibility_index,
  n_herbivore_effects,
  n_outcome_effects,
  MoreArgs = list(
    threshold = EFFECT_DIRECTION_THRESHOLD
  ),
  USE.NAMES = FALSE
)]

fwrite(
  region_effect_summary,
  file.path(OUTDIR, "TableS7_region_effect_and_coupling_summary.csv")
)

############################
# 13. Integrated region table
############################

region_master <- Reduce(
  function(x, y) merge(
    x,
    y,
    by = c("cluster_id", "chr"),
    all = TRUE
  ),
  list(
    region_specificity,
    functional_overlap,
    region_effect_summary
  )
)

# Recalculate the coupling class using QTL-domain presence rather than
# only the number of successfully merged effect records. This prevents
# a region with a real herbivore QTL but a missing effect estimate from
# being mislabeled as an outcome-only region.
region_master[, coupling_class := mapply(
  classify_coupling,
  herbivore_effect_median,
  susceptibility_index,
  as.integer(has_herbivore),
  as.integer(has_damage | has_resistance),
  MoreArgs = list(
    threshold = EFFECT_DIRECTION_THRESHOLD
  ),
  USE.NAMES = FALSE
)]

region_master[, chr_num := extract_numeric_component(chr)]
region_master[, region_num := extract_numeric_component(cluster_id)]
region_master[, region_label := paste0(
  cluster_id,
  " (LG",
  chr,
  ")"
)]

setorder(
  region_master,
  chr_num,
  region_num,
  cluster_id
)

fwrite(
  region_master,
  file.path(OUTDIR, "Table1_integrated_herbivore_specificity_and_coupling.csv")
)

############################
# 14. Focal-region tables
############################

focal_trait_table <- trait_effects[
  cluster_id %in% FOCAL_REGIONS,
  .(
    cluster_id,
    chr,
    pos_cm,
    lod,
    trait,
    trait_label,
    domain,
    taxon,
    stage,
    time,
    BB_minus_AA_z,
    effect_sign,
    direction_BB_vs_AA,
    genotype_pattern_z
  )
]

focal_trait_table[, focal_order := match(
  cluster_id,
  FOCAL_REGIONS
)]

setorder(
  focal_trait_table,
  focal_order,
  domain,
  taxon,
  stage,
  time,
  trait
)

focal_trait_table[, focal_order := NULL]

fwrite(
  focal_trait_table,
  file.path(OUTDIR, "Table2_TOPREGION5_vs_TOPREGION23_trait_effects.csv")
)

focal_region_summary <- region_master[
  cluster_id %in% FOCAL_REGIONS
]

fwrite(
  focal_region_summary,
  file.path(OUTDIR, "Table3_TOPREGION5_vs_TOPREGION23_region_summary.csv")
)

############################
# 15. Figure 4A: herbivore-specificity dot matrix
############################

plot_specificity_regions <- region_master[
  has_herbivore == TRUE
]

plot_specificity_regions[, overall_specificity := factor(
  overall_specificity,
  levels = c(
    "General pressure only",
    "General + taxon-specific",
    "Shared across taxa",
    "Single taxon, multiple stages",
    "Taxon- and stage-specific",
    "No herbivore QTL"
  )
)]

setorder(
  plot_specificity_regions,
  overall_specificity,
  chr_num,
  region_num,
  cluster_id
)

specificity_region_levels <- rev(unique(
  plot_specificity_regions$region_label
))

present_channels <- CHANNEL_LEVELS[
  CHANNEL_LEVELS %in% region_channel$herbivore_channel
]

if (length(present_channels) == 0L) {
  stop("No recognized herbivore channels were available for plotting.")
}

background_grid <- CJ(
  region_label = specificity_region_levels,
  herbivore_channel = present_channels,
  unique = TRUE
)

background_grid[, region_label := factor(
  region_label,
  levels = specificity_region_levels
)]
background_grid[, herbivore_channel := factor(
  herbivore_channel,
  levels = present_channels
)]

specificity_plot_dt <- merge(
  region_channel,
  region_master[, .(
    cluster_id,
    chr,
    region_label,
    overall_specificity
  )],
  by = c("cluster_id", "chr"),
  all.x = TRUE
)

specificity_plot_dt[, region_label := factor(
  region_label,
  levels = specificity_region_levels
)]
specificity_plot_dt[, herbivore_channel := factor(
  herbivore_channel,
  levels = present_channels
)]
specificity_plot_dt[, taxon := factor(
  taxon,
  levels = TAXON_LEVELS
)]
specificity_plot_dt[, stage := factor(
  stage,
  levels = STAGE_LEVELS
)]

p_specificity <- ggplot(
  background_grid,
  aes(
    x = herbivore_channel,
    y = region_label
  )
) +
  geom_point(
    shape = 21,
    size = 2.5,
    fill = "white",
    color = "grey84",
    stroke = 0.35
  ) +
  geom_point(
    data = specificity_plot_dt,
    aes(
      size = max_lod,
      fill = taxon,
      shape = stage
    ),
    color = "black",
    stroke = 0.35,
    alpha = 0.92
  ) +
  geom_text(
    data = specificity_plot_dt[n_hits > 1],
    aes(label = n_hits),
    size = 2.4,
    fontface = "bold",
    color = "black",
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = TAXON_COLORS,
    drop = FALSE,
    name = "Herbivore\ntaxon"
  ) +
  scale_shape_manual(
    values = STAGE_SHAPES,
    drop = FALSE,
    name = "Life stage"
  ) +
  scale_size_continuous(
    range = c(3.5, 9.5),
    breaks = pretty_breaks(n = 4),
    name = "Maximum\nLOD"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Taxonomic and life-stage specificity of herbivore-associated QTL regions",
    subtitle = paste(
      "Filled symbols indicate detected QTL associations;",
      "symbol size represents maximum LOD and internal numbers indicate repeated trait/time hits"
    )
  ) +
  theme_minimal(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    panel.grid.major = element_line(
      linewidth = 0.25,
      color = "grey92"
    ),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8,
      color = "black"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "grey28",
      margin = margin(b = 8)
    ),
    legend.position = "right"
  )

specificity_height <- max(
  7,
  3.2 + 0.32 * length(specificity_region_levels)
)

save_plot_multi(
  p_specificity,
  "Figure4A_herbivore_specificity_dot_matrix",
  width = 10.5,
  height = specificity_height
)

############################
# 16. Figure 4B: region-to-herbivore-channel network
############################

network_regions <- plot_specificity_regions[
  order(chr_num, region_num)
]

network_channels <- data.table(
  herbivore_channel = present_channels,
  channel_y = seq(
    from = nrow(network_regions),
    to = 1,
    length.out = length(present_channels)
  )
)

network_regions[, region_y := rev(seq_len(.N))]

network_edges <- merge(
  region_channel,
  network_regions[, .(
    cluster_id,
    chr,
    region_label,
    region_y
  )],
  by = c("cluster_id", "chr"),
  all.x = TRUE
)

network_edges <- merge(
  network_edges,
  network_channels,
  by = "herbivore_channel",
  all.x = TRUE
)

network_edges[, taxon := factor(
  taxon,
  levels = TAXON_LEVELS
)]

p_network <- ggplot() +
  geom_curve(
    data = network_edges,
    aes(
      x = 0,
      y = region_y,
      xend = 1,
      yend = channel_y,
      color = taxon,
      linewidth = n_hits
    ),
    curvature = 0.08,
    alpha = 0.48
  ) +
  geom_point(
    data = network_regions,
    aes(x = 0, y = region_y),
    shape = 21,
    size = 4.4,
    fill = "white",
    color = "black",
    stroke = 0.45
  ) +
  geom_text(
    data = network_regions,
    aes(
      x = -0.035,
      y = region_y,
      label = region_label
    ),
    hjust = 1,
    size = 3.0,
    color = "black"
  ) +
  geom_point(
    data = network_channels,
    aes(x = 1, y = channel_y),
    shape = 21,
    size = 5.0,
    fill = "grey95",
    color = "black",
    stroke = 0.45
  ) +
  geom_text(
    data = network_channels,
    aes(
      x = 1.035,
      y = channel_y,
      label = herbivore_channel
    ),
    hjust = 0,
    size = 3.2,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = TAXON_COLORS,
    drop = FALSE,
    name = "Taxon"
  ) +
  scale_linewidth_continuous(
    range = c(0.45, 2.0),
    breaks = pretty_breaks(n = 4),
    name = "No. trait/time\nhits"
  ) +
  scale_x_continuous(
    limits = c(-0.55, 1.55),
    expand = expansion(mult = 0)
  ) +
  labs(
    title = "Connectivity between QTL regions and herbivore channels",
    subtitle = "Links identify taxon- or stage-specific QTL associations; thicker links indicate repeated detections"
  ) +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "grey28",
      margin = margin(b = 8)
    ),
    legend.position = "right",
    plot.margin = margin(10, 20, 10, 20)
  )

network_height <- max(
  7,
  2.5 + 0.42 * nrow(network_regions)
)

save_plot_multi(
  p_network,
  "Figure4B_QTL_region_herbivore_channel_network",
  width = 11.0,
  height = network_height
)

############################
# 17. Figure 4C: focal standardized-effect profiles
############################

focal_plot_dt <- trait_effects[
  cluster_id %in% FOCAL_REGIONS &
  domain %in% DOMAIN_LEVELS &
  is.finite(BB_minus_AA_z)
]

if (nrow(focal_plot_dt) > 0L) {
  focal_plot_dt[, cluster_id := factor(
    cluster_id,
    levels = FOCAL_REGIONS
  )]

  focal_plot_dt[, domain := factor(
    domain,
    levels = DOMAIN_LEVELS
  )]

  # Unique internal plot key avoids duplicated factor levels when the
  # same trait label occurs in more than one focal region.
  focal_plot_dt[, trait_plot_key := paste(
    cluster_id,
    trait_label,
    sep = "___"
  )]

  focal_order_dt <- unique(
    focal_plot_dt[, .(
      cluster_id,
      domain,
      trait_label,
      trait_plot_key
    )]
  )

  setorder(
    focal_order_dt,
    cluster_id,
    domain,
    trait_label
  )

  focal_levels <- rev(unique(
    focal_order_dt$trait_plot_key
  ))

  focal_plot_dt[, trait_plot_key := factor(
    trait_plot_key,
    levels = focal_levels
  )]

  focal_label_lookup <- setNames(
    focal_order_dt$trait_label,
    focal_order_dt$trait_plot_key
  )

  focal_plot_dt[, effect_label := format_effect(
    BB_minus_AA_z,
    digits = 2
  )]

  max_abs_effect <- max(
    abs(focal_plot_dt$BB_minus_AA_z),
    na.rm = TRUE
  )
  effect_limit <- max(0.5, max_abs_effect * 1.28)

  p_focal <- ggplot(
    focal_plot_dt,
    aes(
      x = BB_minus_AA_z,
      y = trait_plot_key,
      color = domain
    )
  ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.45,
      linetype = "dashed",
      color = "grey35"
    ) +
    geom_segment(
      aes(
        x = 0,
        xend = BB_minus_AA_z,
        yend = trait_plot_key
      ),
      linewidth = 0.85,
      alpha = 0.72
    ) +
    geom_point(
      size = 4.0,
      alpha = 0.96
    ) +
    geom_text(
      aes(
        label = effect_label,
        hjust = ifelse(BB_minus_AA_z >= 0, -0.18, 1.18)
      ),
      size = 3.0,
      color = "black",
      show.legend = FALSE
    ) +
    facet_grid(
      rows = vars(cluster_id),
      scales = "free_y",
      space = "free_y",
      switch = "y"
    ) +
    scale_color_manual(
      values = DOMAIN_COLORS,
      drop = FALSE,
      name = "Phenotype\ndomain"
    ) +
    scale_y_discrete(
      labels = focal_label_lookup
    ) +
    scale_x_continuous(
      limits = c(-effect_limit, effect_limit),
      breaks = pretty_breaks(n = 7),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    labs(
      x = "Standardized allelic effect (BB − AA, phenotype SD)",
      y = NULL,
      title = "Contrasting ecological effect profiles of focal QTL regions",
      subtitle = paste0(
        "Positive effects indicate higher values in BB than AA. ",
        A_ALLELE_ORIGIN,
        "; ",
        B_ALLELE_ORIGIN,
        "."
      )
    ) +
    theme_minimal(
      base_size = 10.5,
      base_family = "sans"
    ) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.text.y.left = element_text(
        angle = 0,
        hjust = 1,
        face = "bold",
        size = 10.5
      ),
      axis.text.y = element_text(
        size = 8,
        color = "black"
      ),
      axis.text.x = element_text(
        size = 9,
        color = "black"
      ),
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      plot.subtitle = element_text(
        size = 9.2,
        color = "grey28",
        margin = margin(b = 8)
      ),
      legend.position = "bottom"
    )

  focal_height <- max(
    7,
    3.3 + 0.42 * nrow(focal_order_dt)
  )

  save_plot_multi(
    p_focal,
    "Figure4C_TOPREGION5_vs_TOPREGION23_effect_profiles",
    width = 10.5,
    height = focal_height
  )
} else {
  p_focal <- NULL
  warning(
    "No finite effect-size records were found for the focal regions."
  )
}

############################
# 18. Figure 4D: colonization-susceptibility quadrant
############################

quadrant_dt <- region_master[
  is.finite(herbivore_effect_median) &
  is.finite(susceptibility_index)
]

if (nrow(quadrant_dt) > 0L) {
  quadrant_dt[, coupling_class := factor(
    coupling_class,
    levels = names(COUPLING_COLORS)
  )]

  max_x <- max(abs(quadrant_dt$herbivore_effect_median), na.rm = TRUE)
  max_y <- max(abs(quadrant_dt$susceptibility_index), na.rm = TRUE)

  x_lim <- max(0.5, max_x * 1.30)
  y_lim <- max(0.5, max_y * 1.35)

  p_quadrant <- ggplot(
    quadrant_dt,
    aes(
      x = herbivore_effect_median,
      y = susceptibility_index,
      color = coupling_class,
      size = total_effect_traits
    )
  ) +
    annotate(
      "rect",
      xmin = 0,
      xmax = Inf,
      ymin = 0,
      ymax = Inf,
      fill = "#D55E00",
      alpha = 0.045
    ) +
    annotate(
      "rect",
      xmin = 0,
      xmax = Inf,
      ymin = -Inf,
      ymax = 0,
      fill = "#009E73",
      alpha = 0.045
    ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = 0,
      ymin = -Inf,
      ymax = 0,
      fill = "#0072B2",
      alpha = 0.045
    ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = 0,
      ymin = 0,
      ymax = Inf,
      fill = "#CC79A7",
      alpha = 0.045
    ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_point(
      alpha = 0.92,
      stroke = 0.35
    ) +
    geom_text(
      aes(label = cluster_id),
      vjust = -0.9,
      size = 3.1,
      color = "black",
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    annotate(
      "text",
      x = x_lim * 0.92,
      y = y_lim * 0.92,
      label = "More herbivores\nMore susceptibility",
      hjust = 1,
      vjust = 1,
      size = 3.0,
      color = "grey25"
    ) +
    annotate(
      "text",
      x = x_lim * 0.92,
      y = -y_lim * 0.92,
      label = "More herbivores\nLess susceptibility",
      hjust = 1,
      vjust = 0,
      size = 3.0,
      color = "grey25"
    ) +
    scale_color_manual(
      values = COUPLING_COLORS,
      drop = FALSE,
      name = "Ecological\ncoupling"
    ) +
    scale_size_continuous(
      range = c(4, 9),
      breaks = pretty_breaks(n = 4),
      name = "No. traits with\neffect estimates"
    ) +
    scale_x_continuous(
      limits = c(-x_lim, x_lim),
      breaks = pretty_breaks(n = 6)
    ) +
    scale_y_continuous(
      limits = c(-y_lim, y_lim),
      breaks = pretty_breaks(n = 6)
    ) +
    labs(
      x = "Median BB − AA effect on herbivore colonization (SD)",
      y = paste(
        "Susceptibility index:",
        "higher damage and/or lower resistance in BB"
      ),
      title = "Coupling and decoupling between herbivore colonization and plant susceptibility",
      subtitle = paste0(
        "The susceptibility index combines damage effects with the inverse of resistance effects. ",
        "Effects with |BB−AA| < ",
        EFFECT_DIRECTION_THRESHOLD,
        " SD are classified as weak."
      )
    ) +
    theme_classic(
      base_size = 10.5,
      base_family = "sans"
    ) +
    theme(
      axis.text = element_text(
        size = 9,
        color = "black"
      ),
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      plot.subtitle = element_text(
        size = 9.2,
        color = "grey28",
        margin = margin(b = 8)
      ),
      legend.position = "right"
    )

  save_plot_multi(
    p_quadrant,
    "Figure4D_colonization_susceptibility_quadrant",
    width = 10.0,
    height = 7.3
  )
} else {
  p_quadrant <- NULL
  warning(
    "No regions contained finite effects for both colonization and ",
    "damage/resistance; the coupling quadrant was not produced."
  )
}

############################
# 19. Figure 4E: specificity and functional-scope summaries
############################

specificity_counts <- region_master[
  ,
  .N,
  by = overall_specificity
]

specificity_counts[, overall_specificity := factor(
  overall_specificity,
  levels = rev(c(
    "General pressure only",
    "General + taxon-specific",
    "Shared across taxa",
    "Single taxon, multiple stages",
    "Taxon- and stage-specific",
    "No herbivore QTL"
  ))
)]

p_specificity_bar <- ggplot(
  specificity_counts,
  aes(
    x = N,
    y = overall_specificity,
    fill = overall_specificity
  )
) +
  geom_col(
    width = 0.70,
    color = "white",
    linewidth = 0.30
  ) +
  geom_text(
    aes(label = N),
    hjust = -0.20,
    size = 3.4,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = SPECIFICITY_COLORS,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.14))
  ) +
  labs(
    x = "Number of QTL regions",
    y = NULL,
    title = "Herbivore specificity classes"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    axis.text = element_text(color = "black"),
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    legend.position = "none"
  )

functional_counts <- region_master[
  ,
  .N,
  by = functional_scope
][order(N)]

functional_counts[, functional_scope := factor(
  functional_scope,
  levels = functional_scope
)]

p_functional_bar <- ggplot(
  functional_counts,
  aes(
    x = N,
    y = functional_scope
  )
) +
  geom_col(
    width = 0.70,
    fill = "#4C78A8",
    color = "white",
    linewidth = 0.30
  ) +
  geom_text(
    aes(label = N),
    hjust = -0.20,
    size = 3.4,
    fontface = "bold"
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.14))
  ) +
  labs(
    x = "Number of QTL regions",
    y = NULL,
    title = "Functional overlap among phenotype domains"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    axis.text = element_text(color = "black"),
    plot.title = element_text(
      face = "bold",
      size = 13
    )
  )

p_summary <- (
  p_specificity_bar |
  p_functional_bar
) +
  plot_annotation(
    title = "Summary of herbivore specificity and ecological overlap",
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 15
      )
    )
  )

save_plot_multi(
  p_summary,
  "Figure4E_specificity_and_functional_scope_summary",
  width = 12.5,
  height = 6.2
)

############################
# 20. Combined main figure
############################

if (!is.null(p_focal)) {
  main_figure <- (
    p_specificity /
    p_focal
  ) +
    plot_layout(heights = c(1.10, 1.0)) +
    plot_annotation(
      tag_levels = "A",
      title = "Herbivore-specific QTL architecture and contrasting ecological effects",
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 16
        ),
        plot.tag = element_text(
          face = "bold",
          size = 14
        )
      )
    )

  combined_height <- specificity_height + max(
    7,
    3.3 + 0.42 * nrow(focal_order_dt)
  )

  save_plot_multi(
    main_figure,
    "Figure4_MAIN_herbivore_specificity_and_focal_effects",
    width = 12.0,
    height = combined_height
  )
}

############################
# 21. Optional genotype-mean table for focal regions
############################

if (group_means_available) {
  group_cluster_col <- extract_first_existing(
    c("cluster_id", "top_region_id", "region_id"),
    names(group_means)
  )
  group_trait_col <- extract_first_existing(
    c("raw_trait", "trait", "trait_name"),
    names(group_means)
  )

  if (
    !is.na(group_cluster_col) &&
    !is.na(group_trait_col)
  ) {
    group_means[, cluster_id := trim_char(
      get(group_cluster_col)
    )]
    group_means[, trait := trim_char(get(group_trait_col))]

    focal_group_means <- group_means[
      cluster_id %in% FOCAL_REGIONS
    ]

    fwrite(
      focal_group_means,
      file.path(
        OUTDIR,
        "TableS8_TOPREGION5_vs_TOPREGION23_genotype_group_means.csv"
      )
    )
  }
}

############################
# 22. Manuscript-oriented interpretation flags
############################

interpretation_table <- copy(region_master)

interpretation_table[, ecological_interpretation := fcase(
  coupling_class == "More colonization + less susceptibility",
  paste(
    "Colonization-damage decoupling:",
    "BB is associated with more herbivores but lower inferred susceptibility"
  ),

  coupling_class == "More colonization + more susceptibility",
  paste(
    "Concordant susceptibility:",
    "BB is associated with more herbivores and higher inferred susceptibility"
  ),

  functional_scope == "Colonization only",
  paste(
    "Colonization-specific region:",
    "herbivore abundance QTL without colocalized damage/resistance QTL"
  ),

  functional_scope %in% c(
    "Damage + resistance only",
    "Damage only",
    "Resistance only"
  ),
  paste(
    "Outcome-specific region:",
    "damage/resistance QTL without a colocalized herbivore-abundance QTL"
  ),

  default = paste(
    "Complex or weakly resolved relationship among colonization,",
    "damage, and resistance"
  )
)]

fwrite(
  interpretation_table,
  file.path(OUTDIR, "TableS9_region_interpretation_flags.csv")
)

############################
# 23. Output manifest and session information
############################

output_files <- list.files(
  OUTDIR,
  full.names = TRUE
)

output_manifest <- data.table(
  file = basename(output_files),
  path = output_files,
  size_bytes = file.info(output_files)$size
)

fwrite(
  output_manifest,
  file.path(OUTDIR, "STEP4_output_manifest.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTDIR, "STEP4_sessionInfo.txt")
)

cat("\n############################################################\n")
cat("STEP 4 HERBIVORE SPECIFICITY FINISHED — NA-SAFE VERSION\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("First table to inspect:\n")
cat("  TableS1_trait_annotation.csv\n\n")
cat("Main manuscript tables:\n")
cat("  Table1_integrated_herbivore_specificity_and_coupling.csv\n")
cat("  Table2_TOPREGION5_vs_TOPREGION23_trait_effects.csv\n")
cat("  Table3_TOPREGION5_vs_TOPREGION23_region_summary.csv\n\n")
cat("Main figures:\n")
cat("  Figure4A_herbivore_specificity_dot_matrix.*\n")
cat("  Figure4C_TOPREGION5_vs_TOPREGION23_effect_profiles.*\n")
cat("  Figure4D_colonization_susceptibility_quadrant.*\n")
cat("  Figure4_MAIN_herbivore_specificity_and_focal_effects.*\n\n")
cat("Interpretation caution:\n")
cat("  Colocalization indicates shared genomic neighborhoods, not proof\n")
cat("  of pleiotropy. Coupling categories describe allelic-effect\n")
cat("  patterns and do not establish causal mediation.\n")
cat("############################################################\n")
