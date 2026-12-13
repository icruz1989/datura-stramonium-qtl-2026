############################################################
# STEP 10: RIGOROUS PERMUTATION TEST OF QTL HOTSPOTS
# VERSION 2: vector-safe linkage-group boundary validation
# Datura stramonium F2 QTL study
#
# PURPOSE
# -------
# Test whether the observed concentration of QTL peaks into
# TOPREGIONs is greater than expected by chance.
#
# The null model preserves:
#   1. the number of QTL peaks;
#   2. the identity of every trait;
#   3. the linkage group assigned to every QTL;
#   4. trait class, dataset, and LOD metadata;
# and randomizes only the position within the same linkage group.
#
# After randomization, clusters are reconstructed using the same
# single-linkage rule used by the observed 10-cM TOPREGION analysis:
# consecutive QTL peaks on the same LG belong to the same region
# when their positional gap is <= CLUSTER_WINDOW_CM.
#
# IMPORTANT SENSITIVITY ANALYSIS
# ------------------------------
# Damage and resistance variables can be mathematical complements
# or closely derived representations of the same observation.
# Randomizing them independently can create an anti-conservative null.
#
# Therefore, this script runs:
#   A. independent-peak permutations;
#   B. dependency-aware permutations in which explicit
#      damage/resistance counterparts move together.
#
# It also compares two positional nulls:
#   1. uniform positions across the observed genetic-map range;
#   2. random marker anchors from the same LG.
#
# The recommended primary result is the conservative:
#   uniform_cM + derived_trait_blocks
#
# INTERPRETATION
# --------------
# Significant clustering supports a QTL hotspot or region of
# colocalization that is unlikely under random peak placement.
# It remains "consistent with pleiotropy or tight linkage";
# it does not demonstrate that one gene controls all traits.
#
# EXPECTED WORKING DIRECTORY
# --------------------------
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
#
# REQUIRED INPUT
# --------------
# Sharedtoppeaks/
#   TEO_topLOD_combined_cluster_members_window10cM.csv
#
# GENETIC MAP
# -----------
# The script automatically searches for:
#   gen_map_markerNames_SAFE_for_Rqtl2.csv
#   gen_map.csv
#
# The map must contain columns equivalent to:
#   marker, chr, pos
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
    install.packages(
      pkg,
      repos = "https://cloud.r-project.org"
    )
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

SHARED_DIR <- file.path(
  ROOT_DIR,
  "Sharedtoppeaks"
)

MEMBER_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_cluster_members_window10cM.csv"
)

OBSERVED_SUMMARY_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_trait_herbivore_clusters_window10cM.csv"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "QTL_hotspot_permutation_STEP10"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

############################
# 2. User-editable settings
############################

# Set an explicit path here only when automatic detection fails.
GENETIC_MAP_FILE <- NA_character_

GENETIC_MAP_BASENAMES <- c(
  "gen_map_markerNames_SAFE_for_Rqtl2.csv",
  "gen_map.csv"
)

# Same clustering rule used to create the observed TOPREGIONs.
CLUSTER_WINDOW_CM <- 10

# Final manuscript analysis: 10,000 or more.
# For a quick test of the script, temporarily use 500 or 1,000.
N_PERM <- 10000L

RANDOM_SEED <- 260804L

# The script runs all combinations below.
POSITION_NULL_MODELS <- c(
  "uniform_cM",
  "marker_anchors"
)

DEPENDENCY_SCHEMES <- c(
  "independent_peaks",
  "derived_trait_blocks"
)

# Recommended conservative model for the principal tables/figures.
PRIMARY_POSITION_MODEL <- "uniform_cM"
PRIMARY_DEPENDENCY_SCHEME <- "derived_trait_blocks"

# Number of cores. On macOS/Linux, parallel::mclapply is used.
N_CORES <- max(
  1L,
  min(
    4L,
    parallel::detectCores(logical = TRUE) - 1L
  )
)

# Regions highlighted in focal output tables.
FOCAL_REGIONS <- c(
  "TOPREGION_5",
  "TOPREGION_23",
  "TOPREGION_4",
  "TOPREGION_12"
)

# Significance threshold.
ALPHA <- 0.05

# Figure export.
EXPORT_PDF <- TRUE
EXPORT_SVG <- TRUE

############################
# 3. Helper functions
############################

trim_char <- function(x) {
  trimws(as.character(x))
}

standardize_chr <- function(x) {
  x <- trim_char(x)
  x <- sub(
    "^LG",
    "",
    x,
    ignore.case = TRUE
  )
  x
}

safe_numeric <- function(x) {
  suppressWarnings(
    as.numeric(as.character(x))
  )
}

chr_numeric <- function(x) {
  suppressWarnings(
    as.numeric(
      gsub(
        "[^0-9.-]",
        "",
        as.character(x)
      )
    )
  )
}

first_present <- function(candidates, available) {
  hit <- candidates[
    candidates %in% available
  ][1]

  if (
    length(hit) == 0L ||
    is.na(hit)
  ) {
    return(NA_character_)
  }

  hit
}

empirical_upper_p <- function(
  observed,
  null_values
) {
  null_values <- null_values[
    is.finite(null_values)
  ]

  if (
    length(null_values) == 0L ||
    !is.finite(observed)
  ) {
    return(NA_real_)
  }

  (
    1 +
    sum(null_values >= observed)
  ) /
  (
    length(null_values) + 1
  )
}

safe_z_score <- function(
  observed,
  null_values
) {
  null_values <- null_values[
    is.finite(null_values)
  ]

  if (
    length(null_values) < 2L ||
    !is.finite(observed)
  ) {
    return(NA_real_)
  }

  s <- stats::sd(null_values)

  if (
    !is.finite(s) ||
    s == 0
  ) {
    return(NA_real_)
  }

  (
    observed -
    mean(null_values)
  ) / s
}

pretty_metric <- function(x) {
  labels <- c(
    "max_n_peaks" =
      "Maximum QTL peaks per region",
    "max_n_traits" =
      "Maximum named traits per region",
    "max_n_trait_units" =
      "Maximum independent trait units per region",
    "max_n_classes_raw" =
      "Maximum raw trait classes per region",
    "max_n_modules" =
      "Maximum phenotype modules per region",
    "max_n_datasets" =
      "Maximum datasets per region",
    "n_regions_ge2_units" =
      "Regions with ≥2 independent trait units",
    "n_multimodule_regions" =
      "Multimodule regions",
    "n_mixed_dataset_regions" =
      "Plant–herbivore mixed regions"
  )

  out <- unname(labels[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

class_to_module <- function(x) {
  y <- tolower(trim_char(x))

  fifelse(
    grepl("growth|height", y),
    "Growth",
    fifelse(
      grepl("chem", y),
      "Chemistry",
      fifelse(
        grepl("herbivore", y),
        "Herbivores",
        fifelse(
          grepl("damage|resistance", y),
          "Damage/resistance",
          fifelse(
            grepl("fitness|seed|surviv", y),
            "Fitness",
            "Other"
          )
        )
      )
    )
  )
}

# Identify explicit derived or complementary trait groups.
# Only these named relationships are preserved as blocks.
derived_dependency_key <- function(trait) {
  x <- tolower(trim_char(trait))

  x <- sub(
    "__.*$",
    "",
    x
  )

  # Repeated direct damage and resistance observations.
  direct_damage <- grepl(
    "^dam[0-9]+(_|$)",
    x
  )

  direct_resistance <- grepl(
    "^r[0-9]+(_|$)",
    x
  )

  if (direct_damage) {
    number <- sub(
      "^dam([0-9]+).*$",
      "\\1",
      x
    )
    return(
      paste0(
        "damage_resistance_time_",
        number
      )
    )
  }

  if (direct_resistance) {
    number <- sub(
      "^r([0-9]+).*$",
      "\\1",
      x
    )
    return(
      paste0(
        "damage_resistance_time_",
        number
      )
    )
  }

  if (
    grepl(
      "damage.*auc|auc.*damage",
      x
    ) ||
    grepl(
      "resistance.*auc|auc.*resistance",
      x
    )
  ) {
    return(
      "damage_resistance_auc"
    )
  }

  if (
    grepl(
      "damage.*slope|slope.*damage",
      x
    ) ||
    grepl(
      "resistance.*slope|slope.*resistance",
      x
    )
  ) {
    return(
      "damage_resistance_slope"
    )
  }

  NA_character_
}

safe_collapse <- function(x) {
  x <- sort(
    unique(
      trim_char(
        x[
          !is.na(x) &
          nzchar(trim_char(x))
        ]
      )
    )
  )

  if (length(x) == 0L) {
    return("")
  }

  paste(
    x,
    collapse = "; "
  )
}

save_plot_multi <- function(
  plot_object,
  filename_stem,
  width,
  height,
  dpi = 600
) {
  tiff_file <- file.path(
    OUTDIR,
    paste0(
      filename_stem,
      ".tiff"
    )
  )

  png_file <- file.path(
    OUTDIR,
    paste0(
      filename_stem,
      ".png"
    )
  )

  pdf_file <- file.path(
    OUTDIR,
    paste0(
      filename_stem,
      ".pdf"
    )
  )

  svg_file <- file.path(
    OUTDIR,
    paste0(
      filename_stem,
      ".svg"
    )
  )

  for (f in c(
    tiff_file,
    png_file,
    pdf_file,
    svg_file
  )) {
    if (file.exists(f)) {
      unlink(f)
    }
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

  if (EXPORT_SVG) {
    svglite::svglite(
      file = svg_file,
      width = width,
      height = height,
      bg = "white"
    )
    print(plot_object)
    grDevices::dev.off()
  }

  if (EXPORT_PDF) {
    tmp_pdf <- tempfile(
      pattern = "hotspot_",
      fileext = ".pdf"
    )

    pdf_ok <- FALSE

    try({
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

      pdf_ok <- file.exists(tmp_pdf) &&
        file.info(tmp_pdf)$size > 0
    }, silent = TRUE)

    if (pdf_ok) {
      file.copy(
        tmp_pdf,
        pdf_file,
        overwrite = TRUE
      )
    } else {
      warning(
        "PDF export failed for ",
        filename_stem,
        ". TIFF, PNG, and SVG remain available."
      )
    }

    if (file.exists(tmp_pdf)) {
      unlink(tmp_pdf)
    }
  }
}

############################
# 4. Locate and validate inputs
############################

if (!file.exists(MEMBER_FILE)) {
  stop(
    "Required TOPREGION member file not found:\n",
    MEMBER_FILE
  )
}

detect_genetic_map <- function() {
  if (
    !is.na(GENETIC_MAP_FILE) &&
    file.exists(GENETIC_MAP_FILE)
  ) {
    return(
      normalizePath(
        GENETIC_MAP_FILE,
        mustWork = TRUE
      )
    )
  }

  direct_candidates <- file.path(
    ROOT_DIR,
    GENETIC_MAP_BASENAMES
  )

  direct_hits <- direct_candidates[
    file.exists(direct_candidates)
  ]

  if (length(direct_hits) > 0L) {
    return(
      normalizePath(
        direct_hits[1],
        mustWork = TRUE
      )
    )
  }

  recursive_files <- list.files(
    ROOT_DIR,
    recursive = TRUE,
    full.names = TRUE,
    pattern = "\\.(csv|tsv|txt)$",
    ignore.case = TRUE
  )

  recursive_hits <- recursive_files[
    basename(recursive_files) %in%
      GENETIC_MAP_BASENAMES
  ]

  # Exclude output copies only if a root-level file is unavailable.
  recursive_hits <- recursive_hits[
    !grepl(
      "QTL_hotspot_permutation_STEP10",
      recursive_hits,
      fixed = TRUE
    )
  ]

  if (length(recursive_hits) > 0L) {
    return(
      normalizePath(
        recursive_hits[1],
        mustWork = TRUE
      )
    )
  }

  NA_character_
}

MAP_FILE <- detect_genetic_map()

if (is.na(MAP_FILE)) {
  stop(
    "The genetic map could not be found automatically.\n",
    "Edit GENETIC_MAP_FILE near the beginning of this script.\n",
    "Expected examples:\n",
    "  gen_map_markerNames_SAFE_for_Rqtl2.csv\n",
    "  gen_map.csv"
  )
}

input_manifest <- data.table(
  input = c(
    "TOPREGION member table",
    "Observed TOPREGION summary",
    "Genetic map"
  ),
  path = c(
    MEMBER_FILE,
    OBSERVED_SUMMARY_FILE,
    MAP_FILE
  ),
  exists = c(
    file.exists(MEMBER_FILE),
    file.exists(OBSERVED_SUMMARY_FILE),
    file.exists(MAP_FILE)
  )
)

fwrite(
  input_manifest,
  file.path(
    OUTDIR,
    "STEP10_input_manifest.csv"
  )
)

############################
# 5. Read and standardize QTL peaks
############################

peaks_raw <- fread(
  MEMBER_FILE,
  check.names = FALSE
)

required_peak_columns <- c(
  "cluster_id",
  "dataset",
  "trait",
  "trait_class",
  "chr",
  "pos_cm",
  "lod"
)

missing_peak_columns <- setdiff(
  required_peak_columns,
  names(peaks_raw)
)

if (length(missing_peak_columns) > 0L) {
  stop(
    "The TOPREGION member table is missing: ",
    paste(
      missing_peak_columns,
      collapse = ", "
    )
  )
}

peaks <- peaks_raw[
  ,
  .(
    original_cluster_id =
      trim_char(cluster_id),
    dataset =
      trim_char(dataset),
    trait =
      trim_char(trait),
    trait_class =
      trim_char(trait_class),
    chr =
      standardize_chr(chr),
    pos_cm =
      safe_numeric(pos_cm),
    lod =
      safe_numeric(lod)
  )
]

peaks <- peaks[
  nzchar(original_cluster_id) &
  nzchar(trait) &
  nzchar(chr) &
  is.finite(pos_cm)
]

peaks[
  ,
  peak_id := sprintf(
    "PEAK_%03d",
    seq_len(.N)
  )
]

peaks[
  ,
  phenotype_module :=
    class_to_module(trait_class)
]

peaks[
  ,
  derived_key :=
    vapply(
      trait,
      derived_dependency_key,
      character(1)
    )
]

peaks[
  ,
  trait_unit := fifelse(
    !is.na(derived_key) &
    nzchar(derived_key),
    derived_key,
    paste0(
      "trait__",
      trait
    )
  )
]

peaks[
  ,
  chr_num := chr_numeric(chr)
]

setorder(
  peaks,
  chr_num,
  pos_cm,
  trait
)

fwrite(
  peaks,
  file.path(
    OUTDIR,
    "TableS1_observed_QTL_peaks_annotated.csv"
  )
)

############################
# 6. Read and standardize genetic map
############################

map_raw <- fread(
  MAP_FILE,
  check.names = FALSE
)

map_names <- names(map_raw)
map_names_lower <- tolower(map_names)

marker_col <- map_names[
  map_names_lower %in%
    c(
      "marker",
      "markers",
      "snp",
      "id",
      "marker_id"
    )
][1]

map_chr_col <- map_names[
  map_names_lower %in%
    c(
      "chr",
      "chromosome",
      "chrom",
      "lg",
      "linkage_group"
    )
][1]

map_pos_col <- map_names[
  map_names_lower %in%
    c(
      "pos",
      "position",
      "cm",
      "gpos",
      "map",
      "position_cm",
      "genetic_position_cm"
    )
][1]

if (
  length(map_chr_col) == 0L ||
  is.na(map_chr_col) ||
  length(map_pos_col) == 0L ||
  is.na(map_pos_col)
) {
  stop(
    "Could not identify linkage-group and cM columns ",
    "in the genetic map.\nAvailable columns:\n",
    paste(
      names(map_raw),
      collapse = ", "
    )
  )
}

genetic_map <- data.table(
  marker = if (
    length(marker_col) > 0L &&
    !is.na(marker_col)
  ) {
    trim_char(
      map_raw[[marker_col]]
    )
  } else {
    paste0(
      "marker_",
      seq_len(nrow(map_raw))
    )
  },
  chr = standardize_chr(
    map_raw[[map_chr_col]]
  ),
  pos_cm = safe_numeric(
    map_raw[[map_pos_col]]
  )
)

genetic_map <- genetic_map[
  nzchar(chr) &
  is.finite(pos_cm)
]

genetic_map <- unique(
  genetic_map,
  by = c(
    "marker",
    "chr",
    "pos_cm"
  )
)

map_limits <- genetic_map[
  ,
  .(
    map_min_cm =
      min(pos_cm),
    map_max_cm =
      max(pos_cm),
    map_length_cm =
      max(pos_cm) -
      min(pos_cm),
    n_markers = .N,
    n_unique_positions =
      uniqueN(pos_cm)
  ),
  by = chr
]

peak_limits <- peaks[
  ,
  .(
    peak_min_cm =
      min(pos_cm),
    peak_max_cm =
      max(pos_cm),
    n_QTL_peaks = .N
  ),
  by = chr
]

map_limits <- merge(
  map_limits,
  peak_limits,
  by = "chr",
  all = TRUE
)

missing_map_lg <- map_limits[
  is.na(map_min_cm) &
  !is.na(peak_min_cm),
  chr
]

if (length(missing_map_lg) > 0L) {
  stop(
    "QTL peaks occur on linkage groups absent from the map: ",
    paste(
      missing_map_lg,
      collapse = ", "
    )
  )
}

# Vectorized boundary check across all linkage groups.
# Use | rather than || because map_limits contains one row per LG.
# LGs without observed QTL peaks are explicitly assigned FALSE.
map_limits[
  ,
  peak_outside_map :=
    (
      !is.na(peak_min_cm) &
      !is.na(map_min_cm) &
      peak_min_cm < map_min_cm - 1e-8
    ) |
    (
      !is.na(peak_max_cm) &
      !is.na(map_max_cm) &
      peak_max_cm > map_max_cm + 1e-8
    )
]

map_limits[
  is.na(peak_outside_map),
  peak_outside_map := FALSE
]

if (
  any(
    map_limits$peak_outside_map,
    na.rm = TRUE
  )
) {
  warning(
    "Some observed QTL peaks occur slightly outside the ",
    "detected map boundaries. Boundaries were expanded to ",
    "include all observed scan positions. Inspect ",
    "TableS2_genetic_map_limits.csv."
  )

  map_limits[
    !is.na(peak_min_cm),
    map_min_cm := pmin(
      map_min_cm,
      peak_min_cm,
      na.rm = TRUE
    )
  ]

  map_limits[
    !is.na(peak_max_cm),
    map_max_cm := pmax(
      map_max_cm,
      peak_max_cm,
      na.rm = TRUE
    )
  ]

  map_limits[
    ,
    map_length_cm :=
      map_max_cm -
      map_min_cm
  ]
}

if (
  any(
    !is.finite(
      map_limits$map_length_cm
    ) |
    map_limits$map_length_cm <= 0,
    na.rm = TRUE
  )
) {
  stop(
    "At least one linkage group has zero or invalid genetic length."
  )
}

map_limits[
  ,
  chr_sort := chr_numeric(chr)
]

map_limits[
  is.na(chr_sort),
  chr_sort := Inf
]

setorder(
  map_limits,
  chr_sort,
  chr
)

map_limits[, chr_sort := NULL]

fwrite(
  map_limits,
  file.path(
    OUTDIR,
    "TableS2_genetic_map_limits.csv"
  )
)

# Named map-boundary vectors.
map_min_by_chr <- setNames(
  map_limits$map_min_cm,
  map_limits$chr
)

map_max_by_chr <- setNames(
  map_limits$map_max_cm,
  map_limits$chr
)

marker_positions_by_chr <- split(
  genetic_map$pos_cm,
  genetic_map$chr
)

marker_positions_by_chr <- lapply(
  marker_positions_by_chr,
  function(x) {
    sort(
      unique(
        x[
          is.finite(x)
        ]
      )
    )
  }
)

############################
# 7. Cluster reconstruction functions
############################

cluster_peaks <- function(
  peak_dt,
  window_cm =
    CLUSTER_WINDOW_CM
) {
  x <- copy(peak_dt)

  x[
    ,
    chr_num_internal :=
      chr_numeric(chr)
  ]

  setorder(
    x,
    chr_num_internal,
    chr,
    pos_cm,
    peak_id
  )

  x[
    ,
    previous_pos :=
      shift(pos_cm),
    by = chr
  ]

  x[
    ,
    positional_gap :=
      pos_cm -
      previous_pos
  ]

  x[
    ,
    new_cluster :=
      is.na(previous_pos) |
      positional_gap >
      window_cm
  ]

  x[
    ,
    reconstructed_cluster_number :=
      cumsum(new_cluster),
    by = chr
  ]

  x[
    ,
    reconstructed_cluster_id :=
      paste0(
        "LG",
        chr,
        "_C",
        reconstructed_cluster_number
      )
  ]

  x[
    ,
    c(
      "chr_num_internal",
      "previous_pos",
      "positional_gap",
      "new_cluster"
    ) := NULL
  ]

  x
}

summarize_clusters <- function(
  clustered_dt,
  cluster_column =
    "reconstructed_cluster_id"
) {
  stopifnot(
    cluster_column %in%
      names(clustered_dt)
  )

  clustered_dt[
    ,
    .(
      region_start_cm =
        min(pos_cm),
      region_end_cm =
        max(pos_cm),
      region_width_cm =
        max(pos_cm) -
        min(pos_cm),
      region_center_cm =
        (
          min(pos_cm) +
          max(pos_cm)
        ) / 2,
      n_peaks = .N,
      n_traits =
        uniqueN(trait),
      n_trait_units =
        uniqueN(trait_unit),
      n_classes_raw =
        uniqueN(trait_class),
      n_modules =
        uniqueN(
          phenotype_module[
            phenotype_module !=
              "Other"
          ]
        ),
      n_datasets =
        uniqueN(dataset),
      max_lod = if (
        any(is.finite(lod))
      ) {
        max(
          lod,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },
      traits =
        safe_collapse(trait),
      trait_units =
        safe_collapse(trait_unit),
      trait_classes =
        safe_collapse(trait_class),
      phenotype_modules =
        safe_collapse(
          phenotype_module[
            phenotype_module !=
              "Other"
          ]
        ),
      datasets =
        safe_collapse(dataset)
    ),
    by = c(
      "chr",
      cluster_column
    )
  ]
}

############################
# 8. Verify observed 10-cM clustering
############################

reconstructed_observed <- cluster_peaks(
  peaks,
  CLUSTER_WINDOW_CM
)

cluster_mapping <- unique(
  reconstructed_observed[
    ,
    .(
      original_cluster_id,
      reconstructed_cluster_id,
      chr
    )
  ]
)

original_to_reconstructed <- cluster_mapping[
  ,
  .(
    n_reconstructed_clusters =
      uniqueN(
        reconstructed_cluster_id
      ),
    reconstructed_clusters =
      safe_collapse(
        reconstructed_cluster_id
      )
  ),
  by = .(
    original_cluster_id,
    chr
  )
]

reconstructed_to_original <- cluster_mapping[
  ,
  .(
    n_original_clusters =
      uniqueN(
        original_cluster_id
      ),
    original_clusters =
      safe_collapse(
        original_cluster_id
      )
  ),
  by = .(
    reconstructed_cluster_id,
    chr
  )
]

partition_exact_match <-
  all(
    original_to_reconstructed$
      n_reconstructed_clusters == 1L
  ) &&
  all(
    reconstructed_to_original$
      n_original_clusters == 1L
  )

verification_summary <- data.table(
  cluster_window_cm =
    CLUSTER_WINDOW_CM,
  n_observed_TOPREGIONs =
    uniqueN(
      peaks$original_cluster_id
    ),
  n_reconstructed_regions =
    uniqueN(
      reconstructed_observed$
        reconstructed_cluster_id
    ),
  exact_partition_match =
    partition_exact_match
)

fwrite(
  original_to_reconstructed,
  file.path(
    OUTDIR,
    "TableS3_original_to_reconstructed_cluster_mapping.csv"
  )
)

fwrite(
  reconstructed_to_original,
  file.path(
    OUTDIR,
    "TableS4_reconstructed_to_original_cluster_mapping.csv"
  )
)

fwrite(
  verification_summary,
  file.path(
    OUTDIR,
    "STEP10_cluster_reconstruction_check.csv"
  )
)

if (!partition_exact_match) {
  stop(
    "The reconstructed ",
    CLUSTER_WINDOW_CM,
    "-cM partition does not exactly match the supplied ",
    "TOPREGION membership. Inspect STEP10_cluster_reconstruction_check.csv ",
    "and the mapping tables before running permutations."
  )
}

############################
# 9. Observed regional statistics
############################

observed_for_summary <- copy(peaks)

setnames(
  observed_for_summary,
  "original_cluster_id",
  "observed_region"
)

observed_regions <- observed_for_summary[
  ,
  .(
    region_start_cm =
      min(pos_cm),
    region_end_cm =
      max(pos_cm),
    region_width_cm =
      max(pos_cm) -
      min(pos_cm),
    region_center_cm =
      (
        min(pos_cm) +
        max(pos_cm)
      ) / 2,
    n_peaks = .N,
    n_traits =
      uniqueN(trait),
    n_trait_units =
      uniqueN(trait_unit),
    n_classes_raw =
      uniqueN(trait_class),
    n_modules =
      uniqueN(
        phenotype_module[
          phenotype_module !=
            "Other"
        ]
      ),
    n_datasets =
      uniqueN(dataset),
    max_lod = if (
      any(is.finite(lod))
    ) {
      max(
        lod,
        na.rm = TRUE
      )
    } else {
      NA_real_
    },
    traits =
      safe_collapse(trait),
    trait_units =
      safe_collapse(trait_unit),
    trait_classes =
      safe_collapse(trait_class),
    phenotype_modules =
      safe_collapse(
        phenotype_module[
          phenotype_module !=
            "Other"
        ]
      ),
    datasets =
      safe_collapse(dataset)
  ),
  by = .(
    observed_region,
    chr
  )
]

observed_regions[
  ,
  mixed_plant_herbivore :=
    grepl(
      "plant_trait",
      datasets,
      fixed = TRUE
    ) &
    grepl(
      "herbivore",
      datasets,
      fixed = TRUE
    )
]

observed_regions[
  ,
  chr_num :=
    chr_numeric(chr)
]

observed_regions[
  ,
  region_num :=
    safe_numeric(
      gsub(
        "[^0-9.-]",
        "",
        observed_region
      )
    )
]

setorder(
  observed_regions,
  chr_num,
  region_start_cm,
  region_num
)

fwrite(
  observed_regions,
  file.path(
    OUTDIR,
    "TableS5_observed_TOPREGION_summary.csv"
  )
)

observed_global <- data.table(
  metric = c(
    "max_n_peaks",
    "max_n_traits",
    "max_n_trait_units",
    "max_n_classes_raw",
    "max_n_modules",
    "max_n_datasets",
    "n_regions_ge2_units",
    "n_multimodule_regions",
    "n_mixed_dataset_regions"
  ),
  observed_value = c(
    max(
      observed_regions$n_peaks
    ),
    max(
      observed_regions$n_traits
    ),
    max(
      observed_regions$n_trait_units
    ),
    max(
      observed_regions$n_classes_raw
    ),
    max(
      observed_regions$n_modules
    ),
    max(
      observed_regions$n_datasets
    ),
    sum(
      observed_regions$n_trait_units >=
        2L
    ),
    sum(
      observed_regions$n_modules >=
        2L
    ),
    sum(
      observed_regions$n_datasets >=
        2L
    )
  )
)

observed_global[
  ,
  metric_label :=
    pretty_metric(metric)
]

fwrite(
  observed_global,
  file.path(
    OUTDIR,
    "TableS6_observed_global_hotspot_statistics.csv"
  )
)

############################
# 10. Construct permutation blocks
############################

make_permutation_blocks <- function(
  peak_dt,
  dependency_scheme
) {
  x <- copy(peak_dt)

  if (
    dependency_scheme ==
      "independent_peaks"
  ) {
    x[
      ,
      permutation_block_id :=
        paste0(
          "independent__",
          peak_id
        )
    ]
  } else if (
    dependency_scheme ==
      "derived_trait_blocks"
  ) {
    x[
      ,
      permutation_block_id :=
        fifelse(
          !is.na(derived_key) &
          nzchar(derived_key),
          paste(
            chr,
            derived_key,
            sep = "__"
          ),
          paste0(
            "independent__",
            peak_id
          )
        )
    ]
  } else {
    stop(
      "Unknown dependency scheme: ",
      dependency_scheme
    )
  }

  block_summary <- x[
    ,
    .(
      block_min_observed_cm =
        min(pos_cm),
      block_max_observed_cm =
        max(pos_cm),
      block_span_cm =
        max(pos_cm) -
        min(pos_cm),
      n_peaks_in_block = .N,
      traits_in_block =
        safe_collapse(trait),
      trait_units_in_block =
        safe_collapse(trait_unit)
    ),
    by = .(
      permutation_block_id,
      chr
    )
  ]

  x <- merge(
    x,
    block_summary[
      ,
      .(
        permutation_block_id,
        chr,
        block_min_observed_cm,
        block_span_cm
      )
    ],
    by = c(
      "permutation_block_id",
      "chr"
    ),
    all.x = TRUE,
    sort = FALSE
  )

  x[
    ,
    within_block_offset_cm :=
      pos_cm -
      block_min_observed_cm
  ]

  list(
    peaks = x,
    blocks = block_summary
  )
}

all_block_definitions <- rbindlist(
  lapply(
    DEPENDENCY_SCHEMES,
    function(scheme) {
      tmp <- make_permutation_blocks(
        peaks,
        scheme
      )$blocks

      tmp[
        ,
        dependency_scheme :=
          scheme
      ]

      tmp
    }
  ),
  fill = TRUE
)

fwrite(
  all_block_definitions,
  file.path(
    OUTDIR,
    "TableS7_permutation_block_definitions.csv"
  )
)

############################
# 11. Randomize positions
############################

randomize_peak_positions <- function(
  block_object,
  position_model
) {
  x <- copy(
    block_object$peaks
  )

  blocks <- copy(
    block_object$blocks
  )

  blocks[
    ,
    random_block_start_cm :=
      NA_real_
  ]

  for (
    b in seq_len(
      nrow(blocks)
    )
  ) {
    lg <- blocks$chr[b]
    span <- blocks$block_span_cm[b]

    lower <- unname(
      map_min_by_chr[lg]
    )

    upper <- unname(
      map_max_by_chr[lg]
    ) -
      span

    if (
      !is.finite(lower) ||
      !is.finite(upper) ||
      upper < lower
    ) {
      stop(
        "No valid randomization interval for block ",
        blocks$permutation_block_id[b],
        " on LG",
        lg,
        ". Block span = ",
        span
      )
    }

    if (
      position_model ==
        "uniform_cM"
    ) {
      start <- if (
        upper == lower
      ) {
        lower
      } else {
        stats::runif(
          1L,
          min = lower,
          max = upper
        )
      }
    } else if (
      position_model ==
        "marker_anchors"
    ) {
      candidates <-
        marker_positions_by_chr[[lg]]

      candidates <- candidates[
        candidates >= lower &
        candidates <= upper
      ]

      if (
        length(candidates) == 0L
      ) {
        start <- if (
          upper == lower
        ) {
          lower
        } else {
          stats::runif(
            1L,
            min = lower,
            max = upper
          )
        }
      } else {
        start <- sample(
          candidates,
          size = 1L
        )
      }
    } else {
      stop(
        "Unknown position model: ",
        position_model
      )
    }

    blocks$
      random_block_start_cm[b] <-
      start
  }

  x <- merge(
    x,
    blocks[
      ,
      .(
        permutation_block_id,
        chr,
        random_block_start_cm
      )
    ],
    by = c(
      "permutation_block_id",
      "chr"
    ),
    all.x = TRUE,
    sort = FALSE
  )

  x[
    ,
    pos_cm :=
      random_block_start_cm +
      within_block_offset_cm
  ]

  x[
    ,
    c(
      "random_block_start_cm",
      "block_min_observed_cm",
      "block_span_cm",
      "within_block_offset_cm"
    ) := NULL
  ]

  x
}

############################
# 12. One permutation
############################

MAX_OBSERVED_UNIT_RICHNESS <- max(
  observed_regions$n_trait_units
)

RICHNESS_THRESHOLDS <- seq.int(
  2L,
  max(
    2L,
    MAX_OBSERVED_UNIT_RICHNESS
  )
)

simulate_one_permutation <- function(
  iteration,
  block_object,
  position_model,
  dependency_scheme,
  seed_offset
) {
  set.seed(
    seed_offset +
      iteration
  )

  randomized <- randomize_peak_positions(
    block_object,
    position_model
  )

  clustered <- cluster_peaks(
    randomized,
    CLUSTER_WINDOW_CM
  )

  regions <- summarize_clusters(
    clustered,
    "reconstructed_cluster_id"
  )

  global <- data.table(
    iteration = iteration,
    max_n_peaks =
      max(regions$n_peaks),
    max_n_traits =
      max(regions$n_traits),
    max_n_trait_units =
      max(regions$n_trait_units),
    max_n_classes_raw =
      max(regions$n_classes_raw),
    max_n_modules =
      max(regions$n_modules),
    max_n_datasets =
      max(regions$n_datasets),
    n_regions_ge2_units =
      sum(
        regions$n_trait_units >=
          2L
      ),
    n_multimodule_regions =
      sum(
        regions$n_modules >=
          2L
      ),
    n_mixed_dataset_regions =
      sum(
        regions$n_datasets >=
          2L
      )
  )

  threshold <- data.table(
    iteration = iteration,
    richness_threshold =
      RICHNESS_THRESHOLDS,
    n_regions = vapply(
      RICHNESS_THRESHOLDS,
      function(k) {
        sum(
          regions$n_trait_units >=
            k
        )
      },
      integer(1)
    )
  )

  list(
    global = global,
    threshold = threshold
  )
}

############################
# 13. Run permutation combinations
############################

run_permutation_combination <- function(
  position_model,
  dependency_scheme,
  combination_index
) {
  cat(
    "\nRunning null model:\n",
    "  position model: ",
    position_model,
    "\n",
    "  dependency scheme: ",
    dependency_scheme,
    "\n",
    "  permutations: ",
    N_PERM,
    "\n",
    "  cores: ",
    N_CORES,
    "\n",
    sep = ""
  )

  block_object <- make_permutation_blocks(
    peaks,
    dependency_scheme
  )

  seed_offset <-
    RANDOM_SEED +
    combination_index *
      1000000L

  index <- seq_len(N_PERM)

  worker <- function(i) {
    simulate_one_permutation(
      iteration = i,
      block_object =
        block_object,
      position_model =
        position_model,
      dependency_scheme =
        dependency_scheme,
      seed_offset =
        seed_offset
    )
  }

  if (
    .Platform$OS.type != "windows" &&
    N_CORES > 1L
  ) {
    result_list <- parallel::mclapply(
      index,
      worker,
      mc.cores = N_CORES,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  } else {
    result_list <- lapply(
      index,
      worker
    )
  }

  global <- rbindlist(
    lapply(
      result_list,
      `[[`,
      "global"
    )
  )

  threshold <- rbindlist(
    lapply(
      result_list,
      `[[`,
      "threshold"
    )
  )

  global[
    ,
    position_model :=
      position_model
  ]

  global[
    ,
    dependency_scheme :=
      dependency_scheme
  ]

  threshold[
    ,
    position_model :=
      position_model
  ]

  threshold[
    ,
    dependency_scheme :=
      dependency_scheme
  ]

  list(
    global = global,
    threshold = threshold
  )
}

combination_grid <- CJ(
  position_model =
    POSITION_NULL_MODELS,
  dependency_scheme =
    DEPENDENCY_SCHEMES,
  unique = TRUE
)

combination_results <- vector(
  "list",
  nrow(combination_grid)
)

for (
  combo_i in seq_len(
    nrow(combination_grid)
  )
) {
  combination_results[[combo_i]] <-
    run_permutation_combination(
      position_model =
        combination_grid$
          position_model[combo_i],
      dependency_scheme =
        combination_grid$
          dependency_scheme[combo_i],
      combination_index =
        combo_i
    )
}

permutation_global <- rbindlist(
  lapply(
    combination_results,
    `[[`,
    "global"
  ),
  fill = TRUE
)

permutation_thresholds <- rbindlist(
  lapply(
    combination_results,
    `[[`,
    "threshold"
  ),
  fill = TRUE
)

setcolorder(
  permutation_global,
  c(
    "position_model",
    "dependency_scheme",
    "iteration",
    setdiff(
      names(permutation_global),
      c(
        "position_model",
        "dependency_scheme",
        "iteration"
      )
    )
  )
)

setcolorder(
  permutation_thresholds,
  c(
    "position_model",
    "dependency_scheme",
    "iteration",
    "richness_threshold",
    "n_regions"
  )
)

fwrite(
  permutation_global,
  file.path(
    OUTDIR,
    "TableS8_permutation_global_statistics.csv"
  )
)

fwrite(
  permutation_thresholds,
  file.path(
    OUTDIR,
    "TableS9_permutation_richness_threshold_counts.csv"
  )
)

############################
# 14. Global empirical tests
############################

metrics_to_test <- observed_global$metric

global_tests <- rbindlist(
  lapply(
    seq_len(
      nrow(combination_grid)
    ),
    function(i) {
      position_i <-
        combination_grid$
          position_model[i]

      dependency_i <-
        combination_grid$
          dependency_scheme[i]

      null_i <- permutation_global[
        position_model ==
          position_i &
        dependency_scheme ==
          dependency_i
      ]

      rbindlist(
        lapply(
          metrics_to_test,
          function(metric_i) {
            observed_i <-
              observed_global[
                metric ==
                  metric_i,
                observed_value
              ][1]

            null_values <-
              null_i[[metric_i]]

            data.table(
              position_model =
                position_i,
              dependency_scheme =
                dependency_i,
              metric =
                metric_i,
              metric_label =
                pretty_metric(
                  metric_i
                ),
              observed_value =
                observed_i,
              null_mean =
                mean(
                  null_values,
                  na.rm = TRUE
                ),
              null_sd =
                stats::sd(
                  null_values,
                  na.rm = TRUE
                ),
              null_median =
                stats::median(
                  null_values,
                  na.rm = TRUE
                ),
              null_q90 =
                unname(
                  stats::quantile(
                    null_values,
                    probs = 0.90,
                    na.rm = TRUE,
                    type = 8
                  )
                ),
              null_q95 =
                unname(
                  stats::quantile(
                    null_values,
                    probs = 0.95,
                    na.rm = TRUE,
                    type = 8
                  )
                ),
              null_q99 =
                unname(
                  stats::quantile(
                    null_values,
                    probs = 0.99,
                    na.rm = TRUE,
                    type = 8
                  )
                ),
              empirical_p =
                empirical_upper_p(
                  observed_i,
                  null_values
                ),
              standardized_excess_z =
                safe_z_score(
                  observed_i,
                  null_values
                )
            )
          }
        )
      )
    }
  )
)

global_tests[
  ,
  significant :=
    empirical_p < ALPHA
]

global_tests[
  ,
  primary_model :=
    position_model ==
      PRIMARY_POSITION_MODEL &
    dependency_scheme ==
      PRIMARY_DEPENDENCY_SCHEME
]

fwrite(
  global_tests,
  file.path(
    OUTDIR,
    "Table1_global_hotspot_permutation_tests.csv"
  )
)

############################
# 15. Region-wise max-statistic tests
############################

region_pvalues <- rbindlist(
  lapply(
    seq_len(
      nrow(combination_grid)
    ),
    function(i) {
      position_i <-
        combination_grid$
          position_model[i]

      dependency_i <-
        combination_grid$
          dependency_scheme[i]

      null_i <- permutation_global[
        position_model ==
          position_i &
        dependency_scheme ==
          dependency_i
      ]

      out <- copy(
        observed_regions
      )

      out[
        ,
        position_model :=
          position_i
      ]

      out[
        ,
        dependency_scheme :=
          dependency_i
      ]

      out[
        ,
        p_FWER_n_peaks :=
          vapply(
            n_peaks,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_peaks
          )
      ]

      out[
        ,
        p_FWER_n_traits :=
          vapply(
            n_traits,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_traits
          )
      ]

      out[
        ,
        p_FWER_n_trait_units :=
          vapply(
            n_trait_units,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_trait_units
          )
      ]

      out[
        ,
        p_FWER_n_classes_raw :=
          vapply(
            n_classes_raw,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_classes_raw
          )
      ]

      out[
        ,
        p_FWER_n_modules :=
          vapply(
            n_modules,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_modules
          )
      ]

      out[
        ,
        p_FWER_n_datasets :=
          vapply(
            n_datasets,
            empirical_upper_p,
            numeric(1),
            null_values =
              null_i$
                max_n_datasets
          )
      ]

      out[
        ,
        hotspot_significant_units :=
          p_FWER_n_trait_units <
          ALPHA
      ]

      out[
        ,
        multimodule_significant :=
          p_FWER_n_modules <
          ALPHA
      ]

      out
    }
  ),
  fill = TRUE
)

region_pvalues[
  ,
  primary_model :=
    position_model ==
      PRIMARY_POSITION_MODEL &
    dependency_scheme ==
      PRIMARY_DEPENDENCY_SCHEME
]

fwrite(
  region_pvalues,
  file.path(
    OUTDIR,
    "TableS10_all_null_models_region_FWER_pvalues.csv"
  )
)

primary_region_results <- region_pvalues[
  primary_model == TRUE
]

primary_region_results[
  ,
  hotspot_evidence :=
    fifelse(
      p_FWER_n_trait_units <
        0.01,
      "Strong genome-wide hotspot evidence",
      fifelse(
        p_FWER_n_trait_units <
          0.05,
        "Genome-wide hotspot evidence",
        fifelse(
          p_FWER_n_trait_units <
            0.10,
          "Suggestive hotspot evidence",
          "Descriptive colocalization"
        )
      )
    )
]

primary_region_results[
  ,
  interpretation :=
    fifelse(
      p_FWER_n_trait_units <
        ALPHA,
      paste0(
        "More independent trait units than expected under ",
        "genome-wide random placement; consistent with ",
        "pleiotropy or tight linkage."
      ),
      paste0(
        "Observed colocalization did not exceed the ",
        "genome-wide max-statistic threshold; retain ",
        "descriptive hotspot/colocalization terminology."
      )
    )
]

fwrite(
  primary_region_results,
  file.path(
    OUTDIR,
    "Table2_observed_TOPREGIONs_with_primary_permutation_pvalues.csv"
  )
)

focal_results <- primary_region_results[
  observed_region %in%
    FOCAL_REGIONS
]

fwrite(
  focal_results,
  file.path(
    OUTDIR,
    "Table3_focal_TOPREGION_hotspot_evidence.csv"
  )
)

############################
# 16. Richness-threshold tests
############################

observed_thresholds <- data.table(
  richness_threshold =
    RICHNESS_THRESHOLDS,
  observed_n_regions =
    vapply(
      RICHNESS_THRESHOLDS,
      function(k) {
        sum(
          observed_regions$
            n_trait_units >=
            k
        )
      },
      integer(1)
    )
)

threshold_summary <- permutation_thresholds[
  ,
  .(
    null_mean =
      mean(n_regions),
    null_median =
      stats::median(n_regions),
    null_q025 =
      unname(
        stats::quantile(
          n_regions,
          0.025,
          type = 8
        )
      ),
    null_q95 =
      unname(
        stats::quantile(
          n_regions,
          0.95,
          type = 8
        )
      ),
    null_q975 =
      unname(
        stats::quantile(
          n_regions,
          0.975,
          type = 8
        )
      )
  ),
  by = .(
    position_model,
    dependency_scheme,
    richness_threshold
  )
]

threshold_summary <- merge(
  threshold_summary,
  observed_thresholds,
  by = "richness_threshold",
  all.x = TRUE
)

permutation_thresholds_with_observed <- merge(
  permutation_thresholds,
  observed_thresholds,
  by = "richness_threshold",
  all.x = TRUE
)

threshold_pvalues <- permutation_thresholds_with_observed[
  ,
  .(
    empirical_p =
      empirical_upper_p(
        observed_n_regions[1],
        n_regions
      )
  ),
  by = .(
    position_model,
    dependency_scheme,
    richness_threshold
  )
]

threshold_summary <- merge(
  threshold_summary,
  threshold_pvalues,
  by = c(
    "position_model",
    "dependency_scheme",
    "richness_threshold"
  ),
  all.x = TRUE
)

fwrite(
  threshold_summary,
  file.path(
    OUTDIR,
    "Table4_hotspot_richness_threshold_tests.csv"
  )
)

############################
# 17. Manuscript-ready headline table
############################

headline_global <- global_tests[
  primary_model == TRUE &
  metric %in% c(
    "max_n_trait_units",
    "max_n_modules",
    "n_regions_ge2_units",
    "n_multimodule_regions"
  ),
  .(
    analysis =
      "Global hotspot architecture",
    statistic =
      metric_label,
    observed =
      observed_value,
    null_mean,
    null_q95,
    empirical_p,
    conclusion =
      fifelse(
        empirical_p < ALPHA,
        "Greater concentration than expected by chance",
        "Not greater than the genome-wide null expectation"
      )
  )
]

headline_regions <- primary_region_results[
  n_trait_units >= 2L,
  .(
    analysis =
      "Individual TOPREGION",
    statistic =
      paste0(
        observed_region,
        ": independent trait units"
      ),
    observed =
      n_trait_units,
    null_mean =
      global_tests[
        primary_model == TRUE &
        metric ==
          "max_n_trait_units",
        null_mean
      ][1],
    null_q95 =
      global_tests[
        primary_model == TRUE &
        metric ==
          "max_n_trait_units",
        null_q95
      ][1],
    empirical_p =
      p_FWER_n_trait_units,
    conclusion =
      hotspot_evidence
  )
]

manuscript_headline <- rbindlist(
  list(
    headline_global,
    headline_regions
  ),
  fill = TRUE
)

fwrite(
  manuscript_headline,
  file.path(
    OUTDIR,
    "Table5_hotspot_results_for_manuscript.csv"
  )
)

############################
# 18. Figure 10A:
# Null distributions of principal global statistics
############################

primary_null <- permutation_global[
  position_model ==
    PRIMARY_POSITION_MODEL &
  dependency_scheme ==
    PRIMARY_DEPENDENCY_SCHEME
]

figure_metrics <- c(
  "max_n_trait_units",
  "max_n_modules",
  "n_regions_ge2_units"
)

null_long <- melt(
  primary_null[
    ,
    c(
      "iteration",
      figure_metrics
    ),
    with = FALSE
  ],
  id.vars = "iteration",
  variable.name = "metric",
  value.name = "null_value"
)

null_long[
  ,
  metric_label :=
    factor(
      pretty_metric(metric),
      levels =
        pretty_metric(
          figure_metrics
        )
    )
]

observed_figure_metrics <- observed_global[
  metric %in%
    figure_metrics,
  .(
    metric,
    observed_value
  )
]

observed_figure_metrics[
  ,
  metric_label :=
    factor(
      pretty_metric(metric),
      levels =
        pretty_metric(
          figure_metrics
        )
    )
]

p_null <- ggplot(
  null_long,
  aes(
    x = null_value
  )
) +
  geom_histogram(
    binwidth = 1,
    boundary = 0.5,
    fill = "#8DA0CB",
    color = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    data =
      observed_figure_metrics,
    aes(
      xintercept =
        observed_value
    ),
    color = "#D7301F",
    linewidth = 1.0
  ) +
  facet_wrap(
    ~ metric_label,
    scales = "free",
    ncol = 1
  ) +
  labs(
    x = "Permutation statistic",
    y = "Number of permutations",
    title =
      "Observed QTL clustering relative to the genome-wide null distribution",
    subtitle = paste0(
      "Red lines show observed values; null = ",
      PRIMARY_POSITION_MODEL,
      " + ",
      PRIMARY_DEPENDENCY_SCHEME,
      "; ",
      format(
        N_PERM,
        big.mark = ","
      ),
      " permutations"
    )
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    strip.background =
      element_rect(
        fill = "grey94",
        color = "grey75"
      ),
    strip.text =
      element_text(
        face = "bold",
        size = 9.5
      ),
    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),
    plot.subtitle =
      element_text(
        size = 9,
        color = "grey30"
      )
  )

save_plot_multi(
  p_null,
  "Figure10A_hotspot_null_distributions",
  width = 8.5,
  height = 9.0
)

############################
# 19. Figure 10B:
# Region richness and FWER p-values
############################

region_plot_dt <- copy(
  primary_region_results
)

region_plot_dt[
  ,
  region_label := paste0(
    observed_region,
    " (LG",
    chr,
    ")"
  )
]

region_plot_dt[
  ,
  significance_label :=
    fifelse(
      p_FWER_n_trait_units <
        0.001,
      "p < 0.001",
      paste0(
        "p = ",
        formatC(
          p_FWER_n_trait_units,
          format = "f",
          digits = 3
        )
      )
    )
]

region_order <- region_plot_dt[
  order(
    n_trait_units,
    n_modules,
    max_lod
  ),
  region_label
]

region_plot_dt[
  ,
  region_factor :=
    factor(
      region_label,
      levels =
        region_order
    )
]

region_plot_dt[
  ,
  log10_p :=
    -log10(
      pmax(
        p_FWER_n_trait_units,
        1 /
          (
            N_PERM + 1
          )
      )
    )
]

p_region <- ggplot(
  region_plot_dt,
  aes(
    x = n_trait_units,
    y = region_factor
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend =
        n_trait_units,
      y = region_factor,
      yend =
        region_factor
    ),
    color = "grey80",
    linewidth = 0.55
  ) +
  geom_point(
    aes(
      size = n_modules,
      fill = log10_p,
      shape =
        hotspot_significant_units
    ),
    color = "black",
    stroke = 0.35
  ) +
  geom_text(
    aes(
      label =
        significance_label
    ),
    hjust = -0.15,
    size = 2.7
  ) +
  scale_shape_manual(
    values = c(
      "FALSE" = 21,
      "TRUE" = 23
    ),
    labels = c(
      "FALSE" =
        "Descriptive",
      "TRUE" =
        "Genome-wide significant"
    ),
    name =
      "Hotspot test"
  ) +
  scale_fill_gradient(
    low = "grey90",
    high = "#D7301F",
    name =
      expression(
        -log[10](p[FWER])
      )
  ) +
  scale_size_continuous(
    range = c(2.8, 7.5),
    breaks =
      sort(
        unique(
          region_plot_dt$
            n_modules
        )
      ),
    name =
      "Phenotype\nmodules"
  ) +
  scale_x_continuous(
    breaks =
      seq.int(
        0,
        max(
          region_plot_dt$
            n_trait_units
        ) + 1
      ),
    expand =
      expansion(
        mult = c(
          0,
          0.25
        )
      )
  ) +
  labs(
    x =
      "Independent trait units in the observed region",
    y = NULL,
    title =
      "Genome-wide max-statistic evidence for individual TOPREGIONs",
    subtitle =
      "Diamond symbols indicate regions exceeding the conservative permutation threshold"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),
    plot.subtitle =
      element_text(
        size = 9,
        color = "grey30"
      ),
    axis.text.y =
      element_text(
        size = 7.7,
        color = "black"
      ),
    legend.position =
      "right"
  ) +
  coord_cartesian(
    clip = "off"
  )

region_height <- max(
  7.0,
  2.5 +
    0.34 *
    nrow(region_plot_dt)
)

save_plot_multi(
  p_region,
  "Figure10B_TOPREGION_genomewide_hotspot_tests",
  width = 10.5,
  height = region_height
)

############################
# 20. Figure 10C:
# Observed hotspot landscape
############################

landscape_dt <- copy(
  observed_regions
)

landscape_dt[
  ,
  lg_label :=
    factor(
      paste0(
        "LG",
        chr
      ),
      levels = rev(
        paste0(
          "LG",
          map_limits[
            !is.na(
              n_QTL_peaks
            ),
            chr
          ]
        )
      )
    )
]

landscape_dt[
  ,
  significance :=
    primary_region_results[
      match(
        observed_region,
        primary_region_results$
          observed_region
      ),
      hotspot_evidence
    ]
]

p_landscape <- ggplot(
  landscape_dt,
  aes(
    y = lg_label
  )
) +
  geom_segment(
    data =
      map_limits[
        !is.na(
          n_QTL_peaks
        )
      ],
    aes(
      x = map_min_cm,
      xend = map_max_cm,
      y = factor(
        paste0(
          "LG",
          chr
        ),
        levels =
          levels(
            landscape_dt$
              lg_label
          )
      ),
      yend = factor(
        paste0(
          "LG",
          chr
        ),
        levels =
          levels(
            landscape_dt$
              lg_label
          )
      )
    ),
    inherit.aes = FALSE,
    linewidth = 1.0,
    color = "grey78"
  ) +
  geom_segment(
    aes(
      x = region_start_cm,
      xend = region_end_cm,
      y = lg_label,
      yend = lg_label,
      linewidth =
        n_trait_units,
      color =
        n_modules
    ),
    lineend = "round",
    alpha = 0.90
  ) +
  geom_point(
    aes(
      x = region_center_cm,
      size =
        n_trait_units,
      fill =
        n_modules
    ),
    shape = 21,
    color = "black",
    stroke = 0.30
  ) +
  geom_text(
    aes(
      x = region_center_cm,
      label =
        observed_region
    ),
    nudge_y = 0.22,
    size = 2.4,
    check_overlap = TRUE
  ) +
  scale_color_viridis_c(
    option = "C",
    direction = -1,
    name =
      "Phenotype\nmodules"
  ) +
  scale_fill_viridis_c(
    option = "C",
    direction = -1,
    guide = "none"
  ) +
  scale_size_continuous(
    range = c(2.5, 8),
    name =
      "Independent\ntrait units"
  ) +
  scale_linewidth_continuous(
    range = c(1.0, 5.5),
    guide = "none"
  ) +
  labs(
    x = "Genetic position (cM)",
    y = NULL,
    title =
      "Observed distribution and multivariate richness of QTL regions",
    subtitle =
      "Region size and line width represent independent trait-unit richness"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),
    plot.subtitle =
      element_text(
        size = 9,
        color = "grey30"
      ),
    axis.text.y =
      element_text(
        color = "black"
      )
  )

save_plot_multi(
  p_landscape,
  "Figure10C_observed_hotspot_landscape",
  width = 12.0,
  height = 7.5
)

############################
# 21. Figure 10D:
# Sensitivity across null models
############################

sensitivity_dt <- region_pvalues[
  n_trait_units >= 2L
]

sensitivity_dt[
  ,
  null_model := paste0(
    position_model,
    "\n",
    dependency_scheme
  )
]

sensitivity_dt[
  ,
  p_label :=
    fifelse(
      p_FWER_n_trait_units <
        0.001,
      "<0.001",
      formatC(
        p_FWER_n_trait_units,
        format = "f",
        digits = 3
      )
    )
]

sensitivity_dt[
  ,
  log10_p :=
    -log10(
      pmax(
        p_FWER_n_trait_units,
        1 /
          (
            N_PERM + 1
          )
      )
    )
]

sensitivity_region_order <-
  primary_region_results[
    n_trait_units >= 2L
  ][
    order(
      n_trait_units,
      p_FWER_n_trait_units
    ),
    observed_region
  ]

sensitivity_dt[
  ,
  region_factor :=
    factor(
      observed_region,
      levels =
        sensitivity_region_order
    )
]

p_sensitivity <- ggplot(
  sensitivity_dt,
  aes(
    x = null_model,
    y = region_factor,
    fill = log10_p
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = p_label
    ),
    size = 3.0
  ) +
  scale_fill_gradient(
    low = "grey95",
    high = "#B2182B",
    name =
      expression(
        -log[10](p[FWER])
      )
  ) +
  labs(
    x = NULL,
    y = NULL,
    title =
      "Sensitivity of hotspot evidence to the positional null model",
    subtitle =
      "Cells report genome-wide max-statistic p-values for independent trait-unit richness"
  ) +
  theme_minimal(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    panel.grid =
      element_blank(),
    axis.text.x =
      element_text(
        size = 8.5,
        color = "black"
      ),
    axis.text.y =
      element_text(
        size = 8.5,
        color = "black"
      ),
    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),
    plot.subtitle =
      element_text(
        size = 9,
        color = "grey30"
      )
  )

save_plot_multi(
  p_sensitivity,
  "Figure10D_hotspot_null_model_sensitivity",
  width = 9.5,
  height = max(
    5.5,
    2.5 +
      0.48 *
      length(
        sensitivity_region_order
      )
  )
)

############################
# 22. Figure 10E:
# Number of regions above richness thresholds
############################

threshold_primary <- threshold_summary[
  position_model ==
    PRIMARY_POSITION_MODEL &
  dependency_scheme ==
    PRIMARY_DEPENDENCY_SCHEME
]

p_threshold <- ggplot(
  threshold_primary,
  aes(
    x = richness_threshold
  )
) +
  geom_ribbon(
    aes(
      ymin = null_q025,
      ymax = null_q975
    ),
    fill = "#B3CDE3",
    alpha = 0.55
  ) +
  geom_line(
    aes(
      y = null_median
    ),
    color = "#377EB8",
    linewidth = 0.9
  ) +
  geom_point(
    aes(
      y = null_median
    ),
    color = "#377EB8",
    size = 2.5
  ) +
  geom_line(
    aes(
      y =
        observed_n_regions
    ),
    color = "#E41A1C",
    linewidth = 1.0
  ) +
  geom_point(
    aes(
      y =
        observed_n_regions
    ),
    color = "#E41A1C",
    size = 3.0
  ) +
  scale_x_continuous(
    breaks =
      RICHNESS_THRESHOLDS
  ) +
  scale_y_continuous(
    breaks =
      scales::pretty_breaks()
  ) +
  labs(
    x =
      "Minimum independent trait units per region",
    y =
      "Number of regions",
    title =
      "Observed abundance of increasingly rich QTL regions",
    subtitle =
      "Red = observed; blue = null median; ribbon = central 95% null interval"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    plot.title =
      element_text(
        face = "bold",
        size = 14
      ),
    plot.subtitle =
      element_text(
        size = 9,
        color = "grey30"
      )
  )

save_plot_multi(
  p_threshold,
  "Figure10E_hotspot_richness_threshold_curve",
  width = 8.5,
  height = 6.2
)

############################
# 23. Combined principal figure
############################

p_main <- (
  p_null |
  p_region
) +
  plot_layout(
    widths = c(
      1.0,
      1.45
    )
  ) +
  plot_annotation(
    tag_levels = "A",
    title =
      "Permutation-based evaluation of QTL hotspot architecture",
    subtitle = paste0(
      "Linkage groups and QTL counts were preserved while peak positions were randomized; ",
      "regional p-values use a genome-wide maximum statistic"
    ),
    theme = theme(
      plot.title =
        element_text(
          face = "bold",
          size = 16
        ),
      plot.subtitle =
        element_text(
          size = 10,
          color = "grey25"
        ),
      plot.tag =
        element_text(
          face = "bold",
          size = 13
        )
    )
  )

save_plot_multi(
  p_main,
  "Figure10_MAIN_QTL_hotspot_permutation_test",
  width = 17.0,
  height = max(
    9.5,
    region_height
  )
)

############################
# 24. Method and interpretation notes
############################

method_notes <- data.table(
  item = c(
    "Clustering algorithm",
    "Primary positional null",
    "Primary dependency scheme",
    "Preserved quantities",
    "Primary regional statistic",
    "Regional multiplicity control",
    "Pleiotropy interpretation",
    "Dependent traits",
    "Marker-anchor sensitivity",
    "Recommended terminology when p >= 0.05"
  ),
  description = c(
    paste0(
      "Single-linkage clustering within LG; a new region begins when the gap between consecutive peaks exceeds ",
      CLUSTER_WINDOW_CM,
      " cM."
    ),
    paste0(
      "Uniform random position within the observed genetic-map range of the same LG."
    ),
    paste0(
      "Explicit damage/resistance counterparts are translated as one block while preserving their observed internal spacing."
    ),
    paste0(
      "Number of peaks, trait identities, trait classes, datasets, LOD values, and original LG assignments."
    ),
    paste0(
      "Number of independent trait units in each observed TOPREGION."
    ),
    paste0(
      "Each region is compared with the maximum regional richness from every permutation, yielding a genome-wide FWER-controlled empirical p-value."
    ),
    paste0(
      "Significant clustering is consistent with pleiotropy or tight linkage, not proof of a single causal gene."
    ),
    paste0(
      "damN/rN, damage_AUC/resistance_AUC, and damage_slope/resistance_slope are treated as potential derived counterparts in the conservative null."
    ),
    paste0(
      "Random block anchors are sampled from observed marker positions on the same LG."
    ),
    paste0(
      "Region of QTL colocalization or descriptive hotspot."
    )
  )
)

fwrite(
  method_notes,
  file.path(
    OUTDIR,
    "STEP10_method_and_interpretation_notes.csv"
  )
)

############################
# 25. Session information and output manifest
############################

capture.output(
  sessionInfo(),
  file = file.path(
    OUTDIR,
    "STEP10_sessionInfo.txt"
  )
)

output_files <- list.files(
  OUTDIR,
  full.names = TRUE
)

output_manifest <- data.table(
  file = basename(
    output_files
  ),
  path = output_files,
  size_bytes =
    file.info(
      output_files
    )$size
)

fwrite(
  output_manifest,
  file.path(
    OUTDIR,
    "STEP10_output_manifest.csv"
  )
)

cat(
  "\n############################################################\n"
)
cat(
  "STEP 10 FINISHED: QTL HOTSPOT PERMUTATION TEST\n"
)
cat(
  "############################################################\n"
)
cat(
  "Output directory:\n",
  OUTDIR,
  "\n\n"
)
cat(
  "Genetic map used:\n",
  MAP_FILE,
  "\n\n"
)
cat(
  "Observed QTL peaks: ",
  nrow(peaks),
  "\n",
  sep = ""
)
cat(
  "Observed TOPREGIONs: ",
  nrow(observed_regions),
  "\n",
  sep = ""
)
cat(
  "Cluster reconstruction exact match: ",
  partition_exact_match,
  "\n",
  sep = ""
)
cat(
  "Permutations per null model: ",
  N_PERM,
  "\n",
  sep = ""
)
cat(
  "Null-model combinations: ",
  nrow(combination_grid),
  "\n",
  sep = ""
)
cat(
  "Primary null model: ",
  PRIMARY_POSITION_MODEL,
  " + ",
  PRIMARY_DEPENDENCY_SCHEME,
  "\n\n",
  sep = ""
)
cat(
  "Principal tables:\n"
)
cat(
  "  Table1_global_hotspot_permutation_tests.csv\n"
)
cat(
  "  Table2_observed_TOPREGIONs_with_primary_permutation_pvalues.csv\n"
)
cat(
  "  Table3_focal_TOPREGION_hotspot_evidence.csv\n"
)
cat(
  "  Table4_hotspot_richness_threshold_tests.csv\n"
)
cat(
  "  Table5_hotspot_results_for_manuscript.csv\n\n"
)
cat(
  "Principal figures:\n"
)
cat(
  "  Figure10A_hotspot_null_distributions.*\n"
)
cat(
  "  Figure10B_TOPREGION_genomewide_hotspot_tests.*\n"
)
cat(
  "  Figure10C_observed_hotspot_landscape.*\n"
)
cat(
  "  Figure10D_hotspot_null_model_sensitivity.*\n"
)
cat(
  "  Figure10E_hotspot_richness_threshold_curve.*\n"
)
cat(
  "  Figure10_MAIN_QTL_hotspot_permutation_test.*\n"
)
cat(
  "############################################################\n"
)
