############################################################
# STEP 3: TEMPORAL DYNAMICS OF THE QTL ARCHITECTURE
# Refined full version
# Datura stramonium F2 QTL study
#
# This script does NOT rerun QTL scans. It uses the previously
# generated shared QTL-region / cluster-member tables.
#
# Main objectives
# 1. Identify temporal herbivore, damage, and resistance traits.
# 2. Summarize QTL-region occurrence through time.
# 3. Classify QTL regions as:
#      Early, Persistent, Late, Transient, Accumulative,
#      or Mixed / other.
# 4. Generate clearer publication-quality figures:
#      Figure 3A: count-labelled temporal matrix
#      Figure 3B: temporal trajectory / bubble plot
#      Figure 3C: grouped temporal-class bar plot
#      Figure 3D: exact temporal detection-pattern plot
#      Figure 3 main: combined multi-panel figure
#
# Expected working directory
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
#
# Expected input files in Sharedtoppeaks/
#   TEO_topLOD_combined_cluster_members_window10cM.csv
#   TEO_topLOD_combined_trait_herbivore_clusters_window10cM.csv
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
OUTDIR <- file.path(ROOT_DIR, "Temporal_QTL_dynamics_STEP3_REFINED")

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

MEMBER_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_cluster_members_window10cM.csv"
)

SUMMARY_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_trait_herbivore_clusters_window10cM.csv"
)

############################
# 2. User-editable settings
############################

# Export formats.
EXPORT_PDF <- TRUE
EXPORT_SVG <- TRUE

# Biological category order.
CATEGORY_LEVELS <- c(
  "Herbivores",
  "Damage",
  "Resistance"
)

# Temporal class order.
TEMPORAL_LEVELS <- c(
  "Early",
  "Persistent",
  "Late",
  "Transient",
  "Accumulative",
  "Mixed / other"
)

# Colorblind-friendly palette. No category is white.
TEMPORAL_CLASS_COLORS <- c(
  "Early"         = "#0072B2",  # blue
  "Persistent"    = "#009E73",  # green
  "Late"          = "#D55E00",  # vermillion
  "Transient"     = "#E69F00",  # orange
  "Accumulative"  = "#CC79A7",  # reddish purple
  "Mixed / other" = "#4D4D4D"   # dark grey
)

CATEGORY_COLORS <- c(
  "Herbivores" = "#6A51A3",
  "Damage"     = "#D7308F",
  "Resistance" = "#1B9E77"
)

# -----------------------------------------------------------------
# Mapping for repeated damage and resistance variables.
#
# The script automatically recognizes explicit Day 15, Day 30,
# Day 45, and AUC names. The map below is used only for traits named
# dam1-dam5 or r1-r5.
#
# Replace "Assessment 1", etc. with the exact biological sampling
# labels if these variables correspond to known dates.
# -----------------------------------------------------------------

REPEATED_MEASURE_MAP <- data.table(
  trait_pattern = c(
    "^dam1$", "^dam2$", "^dam3$", "^dam4$", "^dam5$",
    "^r1$",   "^r2$",   "^r3$",   "^r4$",   "^r5$"
  ),
  time_label = c(
    "Assessment 1", "Assessment 2", "Assessment 3",
    "Assessment 4", "Assessment 5",
    "Assessment 1", "Assessment 2", "Assessment 3",
    "Assessment 4", "Assessment 5"
  ),
  time_order = c(
    1, 2, 3, 4, 5,
    1, 2, 3, 4, 5
  )
)

############################
# 3. Helper functions
############################

trim_char <- function(x) {
  trimws(as.character(x))
}

extract_first_existing <- function(candidates, available_names) {
  detected <- candidates[candidates %in% available_names]
  if (length(detected) == 0L) return(NA_character_)
  detected[1]
}

extract_numeric_component <- function(x) {
  suppressWarnings(as.numeric(gsub("[^0-9.-]", "", as.character(x))))
}

classify_trait_category <- function(trait) {
  x <- tolower(trim_char(trait))

  # Resistance is evaluated before generic damage terms.
  if (
    grepl("resistance|resist|res_auc|resistance_auc", x) ||
    grepl("^r[0-9]+$", x)
  ) {
    return("Resistance")
  }

  if (
    grepl("damage|dam_auc|damage_auc", x) ||
    grepl("^dam[0-9]+$", x)
  ) {
    return("Damage")
  }

  if (
    grepl("herbivore|pressure|larv|adult|zmean", x) ||
    grepl("(^|[_.])ld([_.0-9]|$)", x) ||
    grepl("(^|[_.])ep([_.0-9]|$)", x) ||
    grepl("(^|[_.])ts([_.0-9]|$)", x)
  ) {
    return("Herbivores")
  }

  "Other"
}

parse_trait_time <- function(trait) {
  x <- tolower(trim_char(trait))

  # AUC is treated as an integrated/cumulative measure and placed last.
  if (grepl("auc", x)) {
    return(list(
      time_label = "AUC",
      time_order = 10000,
      time_type = "AUC"
    ))
  }

  # Explicit day labels.
  if (grepl("(^|[^0-9])15([^0-9]|$)", x)) {
    return(list(
      time_label = "Day 15",
      time_order = 15,
      time_type = "Direct"
    ))
  }

  if (grepl("(^|[^0-9])30([^0-9]|$)", x)) {
    return(list(
      time_label = "Day 30",
      time_order = 30,
      time_type = "Direct"
    ))
  }

  if (grepl("(^|[^0-9])45([^0-9]|$)", x)) {
    return(list(
      time_label = "Day 45",
      time_order = 45,
      time_type = "Direct"
    ))
  }

  # User-editable repeated-measure mapping.
  for (i in seq_len(nrow(REPEATED_MEASURE_MAP))) {
    if (grepl(REPEATED_MEASURE_MAP$trait_pattern[i], x)) {
      return(list(
        time_label = REPEATED_MEASURE_MAP$time_label[i],
        time_order = REPEATED_MEASURE_MAP$time_order[i],
        time_type = "Direct"
      ))
    }
  }

  list(
    time_label = NA_character_,
    time_order = NA_real_,
    time_type = "Unknown"
  )
}

classify_temporal_pattern <- function(
  direct_orders,
  direct_labels,
  has_auc,
  earliest_order,
  latest_order
) {
  direct_orders <- sort(unique(direct_orders[is.finite(direct_orders)]))
  direct_labels <- unique(direct_labels[!is.na(direct_labels)])
  n_direct <- length(direct_orders)

  if (n_direct == 0L && has_auc) {
    return(list(
      main_class = "Accumulative",
      detail = "AUC only"
    ))
  }

  if (n_direct >= 2L) {
    detail <- paste(direct_labels, collapse = " + ")
    if (has_auc) detail <- paste0(detail, " + AUC")

    return(list(
      main_class = "Persistent",
      detail = detail
    ))
  }

  if (n_direct == 1L) {
    one_order <- direct_orders[1]
    one_label <- direct_labels[1]
    detail <- one_label

    if (has_auc) detail <- paste0(detail, " + AUC")

    if (isTRUE(all.equal(one_order, earliest_order))) {
      return(list(
        main_class = "Early",
        detail = detail
      ))
    }

    if (isTRUE(all.equal(one_order, latest_order))) {
      return(list(
        main_class = "Late",
        detail = detail
      ))
    }

    return(list(
      main_class = "Transient",
      detail = detail
    ))
  }

  list(
    main_class = "Mixed / other",
    detail = "Unclassified pattern"
  )
}

# Safe multi-format graphics writer.
# PDF is generated in a short temporary path and copied only after
# successful closure of the graphics device.
save_plot_multi <- function(
  plot_object,
  filename_stem,
  width,
  height,
  dpi = 600
) {
  tiff_file <- file.path(OUTDIR, paste0(filename_stem, ".tiff"))
  png_file  <- file.path(OUTDIR, paste0(filename_stem, ".png"))
  svg_file  <- file.path(OUTDIR, paste0(filename_stem, ".svg"))
  pdf_file  <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))

  for (f in c(tiff_file, png_file, svg_file, pdf_file)) {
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
    svglite::svglite(
      file = svg_file,
      width = width,
      height = height,
      bg = "white"
    )
    print(plot_object)
    grDevices::dev.off()
  }

  if (isTRUE(EXPORT_PDF)) {
    temp_pdf <- tempfile(
      pattern = paste0(filename_stem, "_"),
      fileext = ".pdf"
    )

    device_number <- NA_integer_
    pdf_ok <- FALSE

    tryCatch(
      {
        grDevices::pdf(
          file = temp_pdf,
          width = width,
          height = height,
          onefile = TRUE,
          family = "Helvetica",
          paper = "special",
          useDingbats = FALSE,
          bg = "white"
        )

        device_number <- grDevices::dev.cur()
        print(plot_object)
        grDevices::dev.off(which = device_number)
        device_number <- NA_integer_

        pdf_ok <- file.exists(temp_pdf) &&
          is.finite(file.info(temp_pdf)$size) &&
          file.info(temp_pdf)$size > 0
      },
      error = function(e) {
        warning(
          "PDF export failed for ",
          filename_stem,
          ": ",
          conditionMessage(e),
          ". TIFF, PNG, and SVG remain available."
        )
      },
      finally = {
        open_devices <- grDevices::dev.list()
        if (
          !is.na(device_number) &&
          !is.null(open_devices) &&
          device_number %in% open_devices
        ) {
          try(
            grDevices::dev.off(which = device_number),
            silent = TRUE
          )
        }
      }
    )

    if (pdf_ok) {
      file.copy(temp_pdf, pdf_file, overwrite = TRUE)
    }

    if (file.exists(temp_pdf)) unlink(temp_pdf)
  }
}

############################
# 4. Input checks
############################

input_check <- data.table(
  file_key = c("cluster_members", "cluster_summary"),
  path = c(MEMBER_FILE, SUMMARY_FILE),
  exists = file.exists(c(MEMBER_FILE, SUMMARY_FILE))
)

input_check[, size_bytes := fifelse(
  exists,
  file.info(path)$size,
  NA_real_
)]

fwrite(
  input_check,
  file.path(OUTDIR, "STEP3_input_file_check.csv")
)

if (any(!input_check$exists) || any(input_check$size_bytes <= 0)) {
  print(input_check)
  stop(
    "One or more required input files are missing or empty. ",
    "Check Sharedtoppeaks/ and STEP3_input_file_check.csv."
  )
}

############################
# 5. Read input files
############################

members <- fread(MEMBER_FILE)
modules <- fread(SUMMARY_FILE)

############################
# 6. Detect required columns
############################

cluster_col <- extract_first_existing(
  c("cluster_id", "top_region_id", "region_id"),
  names(members)
)

chr_col <- extract_first_existing(
  c("chr", "chromosome"),
  names(members)
)

trait_col <- extract_first_existing(
  c("trait", "raw_trait", "lodcolumn", "trait_name"),
  names(members)
)

pos_col <- extract_first_existing(
  c("pos_cm", "peak_pos_cm", "pos", "position", "position_cm"),
  names(members)
)

column_check <- data.table(
  required_field = c(
    "QTL region",
    "linkage group",
    "trait",
    "peak position"
  ),
  detected_column = c(
    cluster_col,
    chr_col,
    trait_col,
    pos_col
  )
)

fwrite(
  column_check,
  file.path(OUTDIR, "STEP3_detected_columns.csv")
)

if (any(is.na(column_check$detected_column))) {
  print(column_check)
  stop(
    "At least one required column could not be detected. ",
    "Check STEP3_detected_columns.csv."
  )
}

members[, cluster_id := trim_char(get(cluster_col))]
members[, chr := trim_char(get(chr_col))]
members[, trait := trim_char(get(trait_col))]
members[, pos_cm := suppressWarnings(as.numeric(get(pos_col)))]

############################
# 7. Annotate traits by category and time
############################

trait_annotation <- unique(members[, .(trait)])

trait_annotation[, category := vapply(
  trait,
  classify_trait_category,
  character(1)
)]

parsed_time <- lapply(
  trait_annotation$trait,
  parse_trait_time
)

trait_annotation[, time_label := vapply(
  parsed_time,
  `[[`,
  character(1),
  "time_label"
)]

trait_annotation[, time_order := vapply(
  parsed_time,
  `[[`,
  numeric(1),
  "time_order"
)]

trait_annotation[, time_type := vapply(
  parsed_time,
  `[[`,
  character(1),
  "time_type"
)]

trait_annotation[, is_temporal :=
  category %in% CATEGORY_LEVELS & !is.na(time_label)]

fwrite(
  trait_annotation,
  file.path(OUTDIR, "TableS1_temporal_trait_annotation.csv")
)

# Report temporal traits that were not recognized.
unrecognized_temporal_candidates <- trait_annotation[
  category %in% CATEGORY_LEVELS & is.na(time_label)
]

fwrite(
  unrecognized_temporal_candidates,
  file.path(
    OUTDIR,
    "STEP3_unrecognized_temporal_trait_candidates.csv"
  )
)

############################
# 8. Merge annotations and retain temporal traits
############################

members_annotated <- merge(
  members,
  trait_annotation,
  by = "trait",
  all.x = TRUE
)

temporal_members <- members_annotated[
  is_temporal == TRUE &
  category %in% CATEGORY_LEVELS
]

fwrite(
  temporal_members,
  file.path(
    OUTDIR,
    "STEP3_temporal_cluster_members_annotated.csv"
  )
)

if (nrow(temporal_members) == 0L) {
  stop(
    "No temporal herbivore, damage, or resistance traits were ",
    "detected. Inspect TableS1_temporal_trait_annotation.csv."
  )
}

############################
# 9. Region x time table
############################

region_time <- temporal_members[
  ,
  .(
    n_traits = uniqueN(trait),
    traits = paste(sort(unique(trait)), collapse = "; "),
    peak_positions_cm = paste(
      round(sort(unique(pos_cm[is.finite(pos_cm)])), 3),
      collapse = "; "
    )
  ),
  by = .(
    cluster_id,
    chr,
    category,
    time_label,
    time_order,
    time_type
  )
]

region_time[, presence := 1L]

setorder(
  region_time,
  category,
  chr,
  cluster_id,
  time_order
)

fwrite(
  region_time,
  file.path(OUTDIR, "TableS2_region_time_presence_long.csv")
)

############################
# 10. Wide presence and count tables
############################

region_time_presence_wide <- dcast(
  region_time,
  cluster_id + chr + category ~ time_label,
  value.var = "presence",
  fun.aggregate = max,
  fill = 0
)

fwrite(
  region_time_presence_wide,
  file.path(OUTDIR, "TableS3_region_time_presence_wide.csv")
)

region_time_count_wide <- dcast(
  region_time,
  cluster_id + chr + category ~ time_label,
  value.var = "n_traits",
  fun.aggregate = sum,
  fill = 0
)

fwrite(
  region_time_count_wide,
  file.path(OUTDIR, "TableS4_region_time_trait_count_wide.csv")
)

############################
# 11. Category-specific temporal bounds
############################

category_time_bounds <- region_time[
  time_type == "Direct" & is.finite(time_order),
  .(
    earliest_order = min(time_order),
    latest_order = max(time_order)
  ),
  by = category
]

fwrite(
  category_time_bounds,
  file.path(OUTDIR, "STEP3_category_temporal_bounds.csv")
)

if (nrow(category_time_bounds) == 0L) {
  stop(
    "No direct temporal measurements were detected. ",
    "Only AUC traits appear to be present."
  )
}

############################
# 12. Classify each QTL region temporally
############################

temporal_classification <- region_time[
  ,
  {
    bounds_row <- category_time_bounds[category == .BY$category]

    if (nrow(bounds_row) == 0L) {
      earliest_order <- NA_real_
      latest_order <- NA_real_
    } else {
      earliest_order <- bounds_row$earliest_order[1]
      latest_order <- bounds_row$latest_order[1]
    }

    direct_subset <- .SD[time_type == "Direct"]
    direct_subset <- direct_subset[order(time_order)]

    direct_orders <- direct_subset$time_order
    direct_labels <- direct_subset$time_label
    has_auc_local <- any(time_type == "AUC")

    temporal_result <- classify_temporal_pattern(
      direct_orders = direct_orders,
      direct_labels = direct_labels,
      has_auc = has_auc_local,
      earliest_order = earliest_order,
      latest_order = latest_order
    )

    direct_text <- paste(
      unique(direct_labels[!is.na(direct_labels)]),
      collapse = " + "
    )

    if (direct_text == "") direct_text <- NA_character_

    .(
      n_timepoints_direct = uniqueN(
        direct_labels[!is.na(direct_labels)]
      ),
      has_auc = has_auc_local,
      detected_timepoints = direct_text,
      main_temporal_class = temporal_result$main_class,
      temporal_detail = temporal_result$detail,
      total_trait_hits = sum(n_traits)
    )
  },
  by = .(cluster_id, chr, category)
]

# Remove hidden whitespace and force exact factor labels.
temporal_classification[
  ,
  main_temporal_class := trimws(
    as.character(main_temporal_class)
  )
]

temporal_classification[
  !main_temporal_class %in% TEMPORAL_LEVELS,
  main_temporal_class := "Mixed / other"
]

temporal_classification[
  ,
  main_temporal_class := factor(
    main_temporal_class,
    levels = TEMPORAL_LEVELS
  )
]

setorder(
  temporal_classification,
  category,
  chr,
  cluster_id
)

fwrite(
  temporal_classification,
  file.path(OUTDIR, "TableS5_temporal_region_classification.csv")
)

############################
# 13. Complete temporal-class summary
############################

observed_class_summary <- temporal_classification[
  ,
  .N,
  by = .(
    category,
    main_temporal_class = as.character(main_temporal_class)
  )
]

# Include explicit zero rows for all category x temporal-class
# combinations. This guarantees complete and correctly colored legends.
temporal_class_summary <- CJ(
  category = CATEGORY_LEVELS,
  main_temporal_class = TEMPORAL_LEVELS,
  unique = TRUE
)

temporal_class_summary <- merge(
  temporal_class_summary,
  observed_class_summary,
  by = c("category", "main_temporal_class"),
  all.x = TRUE
)

temporal_class_summary[is.na(N), N := 0L]

temporal_class_summary[
  ,
  category := factor(category, levels = CATEGORY_LEVELS)
]

temporal_class_summary[
  ,
  main_temporal_class := factor(
    main_temporal_class,
    levels = TEMPORAL_LEVELS
  )
]

setorder(
  temporal_class_summary,
  category,
  main_temporal_class
)

fwrite(
  temporal_class_summary,
  file.path(OUTDIR, "TableS6_temporal_class_summary.csv")
)

############################
# 14. Exact temporal detection patterns
############################

temporal_patterns <- region_time[
  ,
  {
    ordered_rows <- .SD[order(time_order)]
    labels <- unique(ordered_rows$time_label)

    .(
      temporal_pattern = paste(labels, collapse = " + "),
      n_detected_columns = length(labels)
    )
  },
  by = .(cluster_id, chr, category)
]

temporal_patterns <- merge(
  temporal_patterns,
  temporal_classification[
    ,
    .(
      cluster_id,
      chr,
      category,
      main_temporal_class
    )
  ],
  by = c("cluster_id", "chr", "category"),
  all.x = TRUE
)

pattern_summary <- temporal_patterns[
  ,
  .N,
  by = .(category, temporal_pattern)
]

pattern_summary[
  ,
  total_pattern_count := sum(N),
  by = temporal_pattern
]

setorder(
  pattern_summary,
  -total_pattern_count,
  category
)

fwrite(
  temporal_patterns,
  file.path(OUTDIR, "TableS7_region_temporal_patterns.csv")
)

fwrite(
  pattern_summary,
  file.path(OUTDIR, "TableS8_temporal_pattern_summary.csv")
)

############################
# 15. Build plotting data with unique row IDs
############################

plot_region_meta <- copy(temporal_classification)

plot_region_meta[, chr_num := extract_numeric_component(chr)]
plot_region_meta[, cluster_num := extract_numeric_component(cluster_id)]

plot_region_meta[is.na(chr_num), chr_num := Inf]
plot_region_meta[is.na(cluster_num), cluster_num := Inf]

# Unique row ID prevents duplicated factor levels when one TOPREGION
# occurs in more than one biological category.
plot_region_meta[
  ,
  row_id := paste(
    category,
    cluster_id,
    chr,
    sep = "|||"
  )
]

plot_region_meta[
  ,
  display_label := paste0(
    cluster_id,
    " (LG",
    chr,
    ")"
  )
]

plot_region_meta[
  ,
  category := factor(category, levels = CATEGORY_LEVELS)
]

plot_region_meta[
  ,
  main_temporal_class := factor(
    main_temporal_class,
    levels = TEMPORAL_LEVELS
  )
]

# Order first by phenotype category, then temporal class, then LG.
setorder(
  plot_region_meta,
  category,
  main_temporal_class,
  chr_num,
  cluster_num,
  cluster_id
)

row_levels <- rev(unique(plot_region_meta$row_id))

if (anyDuplicated(row_levels)) {
  stop("Internal error: duplicated unique row IDs remain.")
}

row_label_lookup <- setNames(
  plot_region_meta$display_label,
  plot_region_meta$row_id
)

# Time metadata and order.
time_meta <- unique(
  region_time[, .(time_label, time_order, time_type)]
)
setorder(time_meta, time_order, time_label)

time_levels <- unique(time_meta$time_label)

if (anyDuplicated(time_levels)) {
  stop("Internal error: duplicated time levels remain.")
}

# All region x time cells, including explicit absences.
all_cells <- CJ(
  row_id = plot_region_meta$row_id,
  time_label = time_levels,
  unique = TRUE
)

all_cells <- merge(
  all_cells,
  plot_region_meta[
    ,
    .(
      row_id,
      cluster_id,
      chr,
      category,
      display_label,
      main_temporal_class,
      temporal_detail
    )
  ],
  by = "row_id",
  all.x = TRUE
)

all_cells <- merge(
  all_cells,
  time_meta,
  by = "time_label",
  all.x = TRUE
)

plot_counts <- merge(
  region_time,
  plot_region_meta[
    ,
    .(
      cluster_id,
      chr,
      category,
      row_id
    )
  ],
  by = c("cluster_id", "chr", "category"),
  all.x = TRUE
)

all_cells <- merge(
  all_cells,
  plot_counts[
    ,
    .(
      row_id,
      time_label,
      n_traits,
      traits,
      peak_positions_cm
    )
  ],
  by = c("row_id", "time_label"),
  all.x = TRUE
)

all_cells[is.na(n_traits), n_traits := 0L]
all_cells[is.na(traits), traits := ""]
all_cells[is.na(peak_positions_cm), peak_positions_cm := ""]

all_cells[
  ,
  row_factor := factor(row_id, levels = row_levels)
]

all_cells[
  ,
  time_factor := factor(time_label, levels = time_levels)
]

all_cells[
  ,
  category := factor(category, levels = CATEGORY_LEVELS)
]

all_cells[
  ,
  main_temporal_class := factor(
    main_temporal_class,
    levels = TEMPORAL_LEVELS
  )
]

fwrite(
  all_cells,
  file.path(OUTDIR, "STEP3_complete_region_time_plot_table.csv")
)

############################
# 16. Shared plotting settings
############################

n_regions <- nrow(plot_region_meta)
figure_height <- max(7.5, 2.8 + 0.36 * n_regions)
max_hits <- max(all_cells$n_traits, na.rm = TRUE)
if (!is.finite(max_hits) || max_hits < 1) max_hits <- 1

auc_index <- match("AUC", time_levels)
auc_boundary <- if (
  !is.na(auc_index) && auc_index > 1
) {
  auc_index - 0.5
} else {
  NA_real_
}

base_temporal_theme <- theme_minimal(
  base_size = 10.5,
  base_family = "sans"
) +
  theme(
    panel.grid = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 0,
      hjust = 1,
      face = "bold",
      size = 10.5,
      color = "black"
    ),
    axis.text.x = element_text(
      size = 9.5,
      color = "black",
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 7.8,
      color = "black"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "grey25",
      margin = margin(b = 8)
    ),
    plot.caption = element_text(
      size = 8.5,
      color = "grey35",
      hjust = 0
    ),
    plot.margin = margin(8, 12, 8, 8)
  )

############################
# 17. Figure 3A: count-labelled temporal matrix
############################

p_matrix <- ggplot(
  all_cells,
  aes(x = time_factor, y = row_factor)
) +
  geom_tile(
    aes(fill = n_traits),
    color = "white",
    linewidth = 0.55,
    width = 0.96,
    height = 0.90
  ) +
  geom_text(
    data = all_cells[n_traits > 0],
    aes(label = n_traits),
    color = "black",
    fontface = "bold",
    size = 3.2
  ) +
  facet_grid(
    category ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradientn(
    colors = c(
      "#F2F2F2",
      "#C6DBEF",
      "#6BAED6",
      "#2171B5",
      "#08306B"
    ),
    limits = c(0, max_hits),
    breaks = sort(unique(c(0, pretty_breaks(n = 4)(c(0, max_hits))))),
    name = "Number of\ntrait hits"
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(
    labels = row_label_lookup,
    drop = TRUE
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Temporal occupancy of QTL regions",
    subtitle = paste0(
      "Each cell reports the number of temporal traits whose top QTL ",
      "peak occurred in the corresponding region"
    ),
    caption = paste0(
      "Grey cells indicate no detected trait hit. AUC represents the ",
      "integrated cumulative phenotype."
    )
  ) +
  base_temporal_theme

if (is.finite(auc_boundary)) {
  p_matrix <- p_matrix + geom_vline(
    xintercept = auc_boundary,
    color = "grey35",
    linetype = "dashed",
    linewidth = 0.45
  )
}

save_plot_multi(
  p_matrix,
  "Figure3A_temporal_QTL_count_matrix",
  width = 9.6,
  height = figure_height
)

############################
# 18. Figure 3B: temporal trajectory / bubble plot
############################

# Lines connect only direct observations, not AUC.
direct_observed <- all_cells[
  n_traits > 0 & time_type == "Direct"
]

direct_line_groups <- direct_observed[
  ,
  .N,
  by = row_id
][N >= 2, row_id]

direct_lines <- direct_observed[row_id %in% direct_line_groups]

p_trajectory <- ggplot(
  all_cells,
  aes(x = time_factor, y = row_factor)
) +
  geom_point(
    color = "grey82",
    size = 1.5,
    alpha = 0.75
  ) +
  geom_line(
    data = direct_lines,
    aes(
      group = row_id,
      color = main_temporal_class
    ),
    linewidth = 0.75,
    alpha = 0.70
  ) +
  geom_point(
    data = all_cells[n_traits > 0],
    aes(
      size = n_traits,
      fill = main_temporal_class,
      shape = time_type
    ),
    color = "black",
    stroke = 0.40,
    alpha = 0.96
  ) +
  geom_text(
    data = all_cells[n_traits > 0],
    aes(label = n_traits),
    size = 2.5,
    fontface = "bold",
    color = "white",
    show.legend = FALSE
  ) +
  facet_grid(
    category ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(
    labels = row_label_lookup,
    drop = TRUE
  ) +
  scale_fill_manual(
    values = TEMPORAL_CLASS_COLORS,
    limits = TEMPORAL_LEVELS,
    breaks = TEMPORAL_LEVELS,
    drop = FALSE,
    na.value = "#000000",
    name = "Temporal class"
  ) +
  scale_color_manual(
    values = TEMPORAL_CLASS_COLORS,
    limits = TEMPORAL_LEVELS,
    breaks = TEMPORAL_LEVELS,
    drop = FALSE,
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(
      "Direct" = 21,
      "AUC" = 23,
      "Unknown" = 22
    ),
    breaks = c("Direct", "AUC"),
    name = "Phenotype type"
  ) +
  scale_size_continuous(
    range = c(4.5, 10),
    breaks = sort(unique(pretty_breaks(n = 4)(c(1, max_hits)))),
    limits = c(1, max_hits),
    name = "Number of\ntrait hits"
  ) +
  guides(
    fill = guide_legend(
      order = 1,
      override.aes = list(
        shape = 21,
        size = 5,
        color = "black"
      )
    ),
    shape = guide_legend(order = 2),
    size = guide_legend(order = 3)
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Temporal trajectories of QTL regions",
    subtitle = paste0(
      "Colored symbols indicate detected QTL-region occurrences; ",
      "symbol size and internal number report the number of trait hits"
    ),
    caption = paste0(
      "Small grey points indicate absence. Circles represent direct ",
      "measurements; diamonds represent AUC. Lines connect repeated ",
      "direct detections within the same QTL region."
    )
  ) +
  base_temporal_theme +
  theme(
    legend.position = "right",
    legend.key = element_rect(
      fill = "grey96",
      color = "grey80"
    )
  )

if (is.finite(auc_boundary)) {
  p_trajectory <- p_trajectory + geom_vline(
    xintercept = auc_boundary,
    color = "grey35",
    linetype = "dashed",
    linewidth = 0.45
  )
}

save_plot_multi(
  p_trajectory,
  "Figure3B_temporal_QTL_trajectory",
  width = 11.2,
  height = figure_height
)

############################
# 19. Figure 3C: grouped temporal-class counts
############################

bar_dt <- copy(temporal_class_summary)

# Exact strings and complete levels prevent blank legend swatches.
bar_dt[
  ,
  main_temporal_class := factor(
    trimws(as.character(main_temporal_class)),
    levels = TEMPORAL_LEVELS
  )
]

bar_dt[
  ,
  category := factor(
    trimws(as.character(category)),
    levels = CATEGORY_LEVELS
  )
]

p_class_counts <- ggplot(
  bar_dt,
  aes(
    x = category,
    y = N,
    fill = main_temporal_class
  )
) +
  geom_col(
    position = position_dodge2(
      width = 0.88,
      preserve = "single",
      padding = 0.08
    ),
    width = 0.78,
    color = "#2B2B2B",
    linewidth = 0.35
  ) +
  geom_text(
    data = bar_dt[N > 0],
    aes(label = N),
    position = position_dodge2(
      width = 0.88,
      preserve = "single",
      padding = 0.08
    ),
    vjust = -0.35,
    size = 3.2,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = TEMPORAL_CLASS_COLORS,
    limits = TEMPORAL_LEVELS,
    breaks = TEMPORAL_LEVELS,
    labels = TEMPORAL_LEVELS,
    drop = FALSE,
    na.value = "#000000",
    name = "Temporal class"
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.13))
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        color = "#2B2B2B",
        linewidth = 0.35
      )
    )
  ) +
  labs(
    x = NULL,
    y = "Number of QTL regions",
    title = "Temporal classification of QTL regions",
    subtitle = paste0(
      "Grouped bars display the number of early, persistent, late, ",
      "transient, and accumulative regions in each phenotype class"
    )
  ) +
  theme_classic(
    base_size = 11,
    base_family = "sans"
  ) +
  theme(
    axis.text.x = element_text(
      size = 10,
      color = "black",
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    axis.title.y = element_text(size = 10),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "grey25",
      margin = margin(b = 8)
    ),
    legend.position = "right",
    legend.key = element_rect(
      fill = "grey96",
      color = "grey75"
    )
  )

save_plot_multi(
  p_class_counts,
  "Figure3C_temporal_QTL_class_counts",
  width = 10.2,
  height = 5.8
)

############################
# 20. Figure 3D: exact temporal detection patterns
############################

pattern_order <- pattern_summary[
  ,
  .(total = sum(N)),
  by = temporal_pattern
][order(total), temporal_pattern]

pattern_plot_dt <- copy(pattern_summary)

pattern_plot_dt[
  ,
  temporal_pattern := factor(
    temporal_pattern,
    levels = pattern_order
  )
]

pattern_plot_dt[
  ,
  category := factor(category, levels = CATEGORY_LEVELS)
]

p_patterns <- ggplot(
  pattern_plot_dt,
  aes(
    x = N,
    y = temporal_pattern,
    fill = category
  )
) +
  geom_col(
    width = 0.72,
    color = "#2B2B2B",
    linewidth = 0.30
  ) +
  geom_text(
    aes(label = N),
    hjust = -0.25,
    size = 3.0,
    fontface = "bold"
  ) +
  facet_grid(
    category ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_manual(
    values = CATEGORY_COLORS,
    limits = CATEGORY_LEVELS,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.16))
  ) +
  labs(
    x = "Number of QTL regions",
    y = NULL,
    title = "Observed temporal detection patterns",
    subtitle = paste0(
      "Each row represents the exact combination of direct timepoints ",
      "and AUC in which a QTL region was detected"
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
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 0,
      hjust = 1,
      face = "bold",
      size = 10.5
    ),
    axis.text.x = element_text(
      size = 9,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8.5,
      color = "black"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9.5,
      color = "grey25",
      margin = margin(b = 8)
    ),
    legend.position = "none"
  )

pattern_height <- max(
  5.5,
  2.6 + 0.48 * uniqueN(pattern_plot_dt$temporal_pattern)
)

save_plot_multi(
  p_patterns,
  "Figure3D_temporal_QTL_detection_patterns",
  width = 9.0,
  height = pattern_height
)

############################
# 21. Combined main figure
############################

# The trajectory is the detailed panel. The class-count and pattern
# figures provide concise summaries on the right.
p_main <- (
  p_trajectory | (p_class_counts / p_patterns)
) +
  plot_layout(
    widths = c(2.35, 1.35)
  ) +
  plot_annotation(
    tag_levels = "A",
    title = "Temporal dynamics of the genetic architecture",
    subtitle = paste0(
      "Repeated and integrated QTL detections for herbivore abundance, ",
      "damage, and resistance"
    ),
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 16
      ),
      plot.subtitle = element_text(
        size = 10.5,
        color = "grey25"
      ),
      plot.tag = element_text(
        face = "bold",
        size = 13
      )
    )
  )

combined_height <- max(10, figure_height)

save_plot_multi(
  p_main,
  "Figure3_MAIN_temporal_QTL_dynamics_combined",
  width = 16.0,
  height = combined_height
)

############################
# 22. Manuscript-ready temporal summary table
############################

manuscript_table <- merge(
  temporal_classification,
  region_time_count_wide,
  by = c("cluster_id", "chr", "category"),
  all.x = TRUE
)

setnames(
  manuscript_table,
  old = c(
    "cluster_id",
    "chr",
    "category",
    "main_temporal_class"
  ),
  new = c(
    "QTL_region",
    "LG",
    "phenotype_class",
    "temporal_class"
  )
)

setcolorder(
  manuscript_table,
  c(
    "QTL_region",
    "LG",
    "phenotype_class",
    setdiff(
      names(manuscript_table),
      c("QTL_region", "LG", "phenotype_class")
    )
  )
)

fwrite(
  manuscript_table,
  file.path(
    OUTDIR,
    "Table1_temporal_QTL_region_summary_for_manuscript.csv"
  )
)

############################
# 23. Output checks and session information
############################

# Explicit palette check: no temporal class may map to white or NA.
palette_check <- data.table(
  temporal_class = TEMPORAL_LEVELS,
  assigned_color = unname(
    TEMPORAL_CLASS_COLORS[TEMPORAL_LEVELS]
  )
)

palette_check[
  ,
  valid_color := !is.na(assigned_color) &
    toupper(assigned_color) != "#FFFFFF"
]

fwrite(
  palette_check,
  file.path(OUTDIR, "STEP3_temporal_palette_check.csv")
)

if (any(!palette_check$valid_color)) {
  stop(
    "One or more temporal classes have missing or white colors. ",
    "Check STEP3_temporal_palette_check.csv."
  )
}

capture.output(
  sessionInfo(),
  file = file.path(OUTDIR, "STEP3_sessionInfo.txt")
)

output_files <- list.files(OUTDIR, full.names = TRUE)

output_manifest <- data.table(
  file = basename(output_files),
  path = output_files,
  size_bytes = file.info(output_files)$size
)

fwrite(
  output_manifest,
  file.path(OUTDIR, "STEP3_output_manifest.csv")
)

cat("\n############################################################\n")
cat("STEP 3 REFINED TEMPORAL QTL ANALYSIS FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("First inspect:\n")
cat("  TableS1_temporal_trait_annotation.csv\n")
cat("  STEP3_unrecognized_temporal_trait_candidates.csv\n\n")
cat("Main tables:\n")
cat("  TableS5_temporal_region_classification.csv\n")
cat("  Table1_temporal_QTL_region_summary_for_manuscript.csv\n\n")
cat("Main figures:\n")
cat("  Figure3A_temporal_QTL_count_matrix.*\n")
cat("  Figure3B_temporal_QTL_trajectory.*\n")
cat("  Figure3C_temporal_QTL_class_counts.*\n")
cat("  Figure3D_temporal_QTL_detection_patterns.*\n")
cat("  Figure3_MAIN_temporal_QTL_dynamics_combined.*\n\n")
cat("Persistent color:", TEMPORAL_CLASS_COLORS["Persistent"], "\n")
cat("############################################################\n")
