############################################################
# STEP 5: ADDITIVE AND DOMINANCE EFFECTS + PVE
# Datura stramonium F2 QTL study
#
# Main quantities for every TOPREGION x phenotype:
#
#   Additive effect:
#       a = (BB - AA) / 2
#
#   Dominance deviation:
#       d = AB - (AA + BB) / 2
#
# A = Teotihuacan allele
# B = Ticuman allele
#
# The script calculates effects on:
#   1. the analytical phenotype scale used in QTL analyses; and
#   2. the standardized phenotype scale (z), allowing comparison
#      among traits measured in different units.
#
# PVE definition used here:
#   percentage of observed phenotypic variance explained by the
#   three-level module genotype AA/AB/BB:
#
#       PVE = SS_between_genotypes / SS_total * 100
#
# This is an observed-scale eta-squared / one-factor R-squared for
# the inferred module genotype. It is NOT a reconstruction of a
# scan-based QTL PVE from the LOD profile.
#
# Required inputs:
#   Module_effect_analysis_STEP3_module_genotypes/
#       STEP3_module_genotype_phenotype_LONG.csv
#
#   Module_effect_analysis_STEP4_effect_sizes/
#       STEP4_module_trait_effect_size_summary.csv
#       STEP4_genotype_group_means_LONG.csv  [used for validation]
#
# Optional input:
#   Sharedtoppeaks/
#       TEO_topLOD_combined_cluster_members_window10cM.csv
#
# Expected working directory:
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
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

STEP3_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP3_module_genotypes"
)

STEP4_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP4_effect_sizes"
)

SHARED_DIR <- file.path(
  ROOT_DIR,
  "Sharedtoppeaks"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "Additive_dominance_PVE_STEP5"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

EFFECT_FILE <- file.path(
  STEP4_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

GROUP_MEANS_FILE <- file.path(
  STEP4_DIR,
  "STEP4_genotype_group_means_LONG.csv"
)

MEMBER_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_cluster_members_window10cM.csv"
)

############################
# 2. User settings
############################

# Parental interpretation.
A_PARENT <- "TEO"
B_PARENT <- "TIC"

# Operational classification tolerance.
# An AB mean within 25% of the AA-BB difference around the midpoint
# is called approximately additive. Otherwise, if AB lies between
# AA and BB, it is assigned to the closest parental homozygote.
ADDITIVE_TOLERANCE_FRACTION <- 0.25

# If AA and BB differ by less than this value on the z scale,
# inheritance mode is not interpreted because the homozygote
# contrast is biologically very small.
MIN_HOMOZYGOTE_SPAN_Z <- 0.10

# Focal QTL regions to label and plot separately.
FOCAL_REGIONS <- c(
  "TOPREGION_5",
  "TOPREGION_23"
)

# Number of strongest region-trait combinations shown in the
# additive/dominance effect figure.
TOP_N_EFFECTS_TO_PLOT <- 40

# Number of highest-PVE region-trait combinations labelled in
# the additive-vs-dominance plane.
TOP_N_LABELS <- 12

EXPORT_PDF <- TRUE
EXPORT_SVG <- TRUE

TRAIT_CLASS_LEVELS <- c(
  "Growth",
  "Chemistry",
  "Herbivores",
  "Damage",
  "Resistance",
  "Fitness",
  "Other"
)

INHERITANCE_LEVELS <- c(
  "Approximately additive",
  "TEO dominance",
  "TIC dominance",
  "Overdominance",
  "Underdominance",
  "Weak homozygote contrast",
  "Unclassified"
)

INHERITANCE_COLORS <- c(
  "Approximately additive"   = "#0072B2",
  "TEO dominance"            = "#E69F00",
  "TIC dominance"            = "#009E73",
  "Overdominance"            = "#CC79A7",
  "Underdominance"           = "#D55E00",
  "Weak homozygote contrast" = "#7F7F7F",
  "Unclassified"             = "#BDBDBD"
)

GENOTYPE_COLORS <- c(
  "AA" = "#2166AC",
  "AB" = "#F4A582",
  "BB" = "#B2182B"
)

EFFECT_TYPE_COLORS <- c(
  "Additive effect (a)" = "#0072B2",
  "Dominance deviation (d)" = "#D55E00"
)

############################
# 3. Helper functions
############################

trim_char <- function(x) {
  trimws(as.character(x))
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0L, "unnamed", x)
}

safe_first <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[1]
}

safe_paste <- function(x, sep = "; ") {
  x <- unique(trim_char(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0L) return("")
  paste(sort(x), collapse = sep)
}

safe_min <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x)
}

safe_mean <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

extract_numeric_component <- function(x) {
  suppressWarnings(
    as.numeric(gsub("[^0-9.-]", "", as.character(x)))
  )
}

find_first_column <- function(candidates, available_names) {
  hit <- candidates[candidates %in% available_names]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

normalize_trait_class <- function(raw_trait, trait_class) {
  tr <- tolower(trim_char(raw_trait))
  tc <- tolower(trim_char(trait_class))

  # alt1-alt5 = altura / height, not alkaloids.
  if (grepl("^alt[1-5]$", tr)) return("Growth")

  if (grepl("growth|height|altura|size|biomass|diam|leaf|rgr", tc) ||
      grepl("growth|height|altura|size|biomass|diam|leaf|rgr", tr)) {
    return("Growth")
  }

  if (grepl("chem|alkaloid|atrop|scopol|hyoscy|tropane|metabol", tc) ||
      grepl("chem|alkaloid|atrop|scopol|hyoscy|tropane|metabol", tr)) {
    return("Chemistry")
  }

  if (grepl("herbivore", tc) ||
      grepl("herbivore|pressure|adult|larva|cluster|zmean", tr)) {
    return("Herbivores")
  }

  if (grepl("damage", tc) || grepl("damage|^dam[0-9]+$", tr)) {
    return("Damage")
  }

  if (grepl("resist", tc) || grepl("resist|^r[0-9]+$", tr)) {
    return("Resistance")
  }

  if (grepl("fitness|seed|surviv|fecund|fruit", tc) ||
      grepl("fitness|seed|surviv|fecund|fruit", tr)) {
    return("Fitness")
  }

  "Other"
}

classify_inheritance <- function(
    mean_AA_z,
    mean_AB_z,
    mean_BB_z,
    tolerance_fraction = ADDITIVE_TOLERANCE_FRACTION,
    minimum_span = MIN_HOMOZYGOTE_SPAN_Z
) {
  vals <- c(mean_AA_z, mean_AB_z, mean_BB_z)

  if (any(!is.finite(vals))) {
    return("Unclassified")
  }

  homo_span <- abs(mean_BB_z - mean_AA_z)

  if (homo_span < minimum_span) {
    return("Weak homozygote contrast")
  }

  midpoint <- (mean_AA_z + mean_BB_z) / 2
  tolerance <- tolerance_fraction * homo_span
  lower_homo <- min(mean_AA_z, mean_BB_z)
  upper_homo <- max(mean_AA_z, mean_BB_z)

  if (mean_AB_z > upper_homo + tolerance) {
    return("Overdominance")
  }

  if (mean_AB_z < lower_homo - tolerance) {
    return("Underdominance")
  }

  if (abs(mean_AB_z - midpoint) <= tolerance) {
    return("Approximately additive")
  }

  distance_to_AA <- abs(mean_AB_z - mean_AA_z)
  distance_to_BB <- abs(mean_AB_z - mean_BB_z)

  if (distance_to_AA < distance_to_BB) {
    return("TEO dominance")
  }

  if (distance_to_BB < distance_to_AA) {
    return("TIC dominance")
  }

  "Approximately additive"
}

inheritance_explanation <- function(class_name) {
  switch(
    class_name,
    "Approximately additive" = "AB is close to the midpoint of AA and BB",
    "TEO dominance" = "AB is closer to AA (TEO) than to BB (TIC)",
    "TIC dominance" = "AB is closer to BB (TIC) than to AA (TEO)",
    "Overdominance" = "AB exceeds both homozygote means",
    "Underdominance" = "AB is below both homozygote means",
    "Weak homozygote contrast" = paste0(
      "Absolute BB-AA difference is < ",
      MIN_HOMOZYGOTE_SPAN_Z,
      " phenotype SD"
    ),
    "Unclassified" = "Insufficient genotype means",
    ""
  )
}

# Safe graphics export. PDFs and SVGs are produced in tempdir()
# before being copied to the long macOS working path.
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
# 4. File checks
############################
required_files <- c(
  long_individual_data = LONG_FILE,
  effect_summary = EFFECT_FILE,
  genotype_group_means = GROUP_MEANS_FILE
)

file_check <- data.table(
  file_key = names(required_files),
  path = unname(required_files),
  exists = file.exists(required_files)
)

file_check[, size_bytes := fifelse(
  exists,
  file.info(path)$size,
  NA_real_
)]

file_check[, status := fifelse(
  exists & size_bytes > 0,
  "OK",
  fifelse(exists & size_bytes == 0, "EMPTY", "MISSING")
)]

fwrite(
  file_check,
  file.path(OUTDIR, "STEP5_input_file_check.csv")
)

if (any(file_check$status != "OK")) {
  print(file_check)
  stop(
    "One or more required Step 3/Step 4 files are missing or empty. ",
    "Check STEP5_input_file_check.csv."
  )
}

############################
# 5. Read and clean inputs
############################
dt <- fread(LONG_FILE)
effects <- fread(EFFECT_FILE)
group_means_previous <- fread(GROUP_MEANS_FILE)

required_long_columns <- c(
  "cluster_id",
  "chr",
  "raw_trait",
  "trait_class",
  "module_type",
  "module_genotype",
  "phenotype",
  "phenotype_z",
  "region_start_cm",
  "region_end_cm"
)

missing_long_columns <- setdiff(
  required_long_columns,
  names(dt)
)

if (length(missing_long_columns) > 0L) {
  stop(
    "Missing required columns in STEP3_module_genotype_phenotype_LONG.csv: ",
    paste(missing_long_columns, collapse = ", ")
  )
}

# Core individual-level data.
dt[, cluster_id := trim_char(cluster_id)]
dt[, chr := trim_char(chr)]
dt[, raw_trait := trim_char(raw_trait)]
dt[, trait_class_original := trim_char(trait_class)]
dt[, trait_class := mapply(
  normalize_trait_class,
  raw_trait,
  trait_class_original,
  USE.NAMES = FALSE
)]
dt[, module_type := trim_char(module_type)]
dt[, module_genotype := trim_char(module_genotype)]
dt[, phenotype := suppressWarnings(as.numeric(phenotype))]
dt[, phenotype_z := suppressWarnings(as.numeric(phenotype_z))]
dt[, region_start_cm := suppressWarnings(as.numeric(region_start_cm))]
dt[, region_end_cm := suppressWarnings(as.numeric(region_end_cm))]

dt <- dt[
  module_genotype %in% c("AA", "AB", "BB") &
  is.finite(phenotype)
]

dt[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]

# Ensure one individual contributes at most once to each region-trait-
# genotype combination. The first available ID-like column is used
# only for diagnostics; no rows are silently deleted here.
id_col <- find_first_column(
  c("genotypes_ids", "individual_id", "individual", "id", "sample"),
  names(dt)
)

if (!is.na(id_col)) {
  duplicate_individual_rows <- dt[
    duplicated(dt, by = c(id_col, "cluster_id", "raw_trait")) |
    duplicated(dt, by = c(id_col, "cluster_id", "raw_trait"), fromLast = TRUE)
  ]
} else {
  duplicate_individual_rows <- data.table()
}

fwrite(
  duplicate_individual_rows,
  file.path(OUTDIR, "STEP5_duplicate_individual_region_trait_rows.csv")
)

############################
# 6. Genotype group means from individual data
############################
group_stats_long <- dt[
  ,
  .(
    n = sum(is.finite(phenotype)),
    mean_analysis = safe_mean(phenotype),
    sd_analysis = safe_sd(phenotype),
    se_analysis = {
      n_valid <- sum(is.finite(phenotype))
      s <- safe_sd(phenotype)
      if (n_valid > 1L && is.finite(s)) s / sqrt(n_valid) else NA_real_
    },
    mean_z = safe_mean(phenotype_z),
    sd_z = safe_sd(phenotype_z),
    se_z = {
      n_valid <- sum(is.finite(phenotype_z))
      s <- safe_sd(phenotype_z)
      if (n_valid > 1L && is.finite(s)) s / sqrt(n_valid) else NA_real_
    }
  ),
  by = .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type,
    raw_trait,
    trait_class,
    module_genotype
  )
]

# Reorder safely with explicit numeric columns.
group_stats_long[, chr_num_internal := extract_numeric_component(chr)]
group_stats_long[, region_num_internal := extract_numeric_component(cluster_id)]
setorder(
  group_stats_long,
  chr_num_internal,
  region_start_cm,
  region_num_internal,
  trait_class,
  raw_trait,
  module_genotype
)
group_stats_long[, c("chr_num_internal", "region_num_internal") := NULL]

fwrite(
  group_stats_long,
  file.path(OUTDIR, "TableS1_genotype_group_means_and_SE.csv")
)

############################
# 7. Convert group means to one row per region-trait
############################
mean_wide <- dcast(
  group_stats_long,
  cluster_id + chr + region_start_cm + region_end_cm +
    module_type + raw_trait + trait_class ~ module_genotype,
  value.var = c(
    "n",
    "mean_analysis",
    "sd_analysis",
    "se_analysis",
    "mean_z",
    "sd_z",
    "se_z"
  ),
  fill = NA
)

required_wide_columns <- c(
  "n_AA", "n_AB", "n_BB",
  "mean_analysis_AA", "mean_analysis_AB", "mean_analysis_BB",
  "mean_z_AA", "mean_z_AB", "mean_z_BB"
)

for (cc in required_wide_columns) {
  if (!cc %in% names(mean_wide)) {
    mean_wide[, (cc) := NA_real_]
  }
}

############################
# 8. Additive and dominance calculations
############################
mean_wide[, additive_effect_analysis := (
  mean_analysis_BB - mean_analysis_AA
) / 2]

mean_wide[, dominance_deviation_analysis := mean_analysis_AB - (
  mean_analysis_AA + mean_analysis_BB
) / 2]

mean_wide[, additive_effect_z := (
  mean_z_BB - mean_z_AA
) / 2]

mean_wide[, dominance_deviation_z := mean_z_AB - (
  mean_z_AA + mean_z_BB
) / 2]

mean_wide[, BB_minus_AA_analysis := (
  mean_analysis_BB - mean_analysis_AA
)]

mean_wide[, BB_minus_AA_z_recalculated := (
  mean_z_BB - mean_z_AA
)]

mean_wide[, d_over_a := fifelse(
  is.finite(additive_effect_z) & abs(additive_effect_z) > 1e-12,
  dominance_deviation_z / additive_effect_z,
  NA_real_
)]

mean_wide[, dominance_degree_abs := fifelse(
  is.finite(additive_effect_z) & abs(additive_effect_z) > 1e-12,
  abs(dominance_deviation_z) / abs(additive_effect_z),
  NA_real_
)]

mean_wide[, homozygote_span_z := abs(
  mean_z_BB - mean_z_AA
)]

mean_wide[, heterozygote_midpoint_distance_z := abs(
  dominance_deviation_z
)]

mean_wide[, inheritance_class := mapply(
  classify_inheritance,
  mean_z_AA,
  mean_z_AB,
  mean_z_BB,
  USE.NAMES = FALSE
)]

mean_wide[, inheritance_explanation := vapply(
  inheritance_class,
  inheritance_explanation,
  character(1)
)]

mean_wide[, inheritance_class := factor(
  inheritance_class,
  levels = INHERITANCE_LEVELS
)]

############################
# 9. PVE and omnibus genotype tests
############################
run_one_region_trait_model <- function(sub) {
  sub <- copy(sub[
    is.finite(phenotype) &
    !is.na(module_genotype)
  ])

  sub[, module_genotype := droplevels(factor(
    module_genotype,
    levels = c("AA", "AB", "BB")
  ))]

  y <- sub$phenotype
  g <- sub$module_genotype

  n_total <- length(y)
  n_groups <- nlevels(g)

  if (
    n_total < 3L ||
    n_groups < 2L ||
    length(unique(y)) < 2L
  ) {
    return(data.table(
      n_total_model = n_total,
      n_genotypes_model = n_groups,
      response_type = "insufficient_data",
      model_type = "not_fitted",
      omnibus_statistic = NA_real_,
      omnibus_df = NA_real_,
      omnibus_p = NA_real_,
      PVE_percent = NA_real_,
      PVE_method = "not_available",
      logistic_deviance_explained_percent = NA_real_
    ))
  }

  grand_mean <- mean(y)
  ss_total <- sum((y - grand_mean)^2)

  group_means <- tapply(y, g, mean)
  group_counts <- table(g)

  valid_group_names <- intersect(
    names(group_means),
    names(group_counts)
  )

  ss_between <- sum(
    as.numeric(group_counts[valid_group_names]) *
    (
      as.numeric(group_means[valid_group_names]) - grand_mean
    )^2
  )

  pve <- if (
    is.finite(ss_total) && ss_total > 0
  ) {
    100 * ss_between / ss_total
  } else {
    NA_real_
  }

  unique_y <- sort(unique(y))
  is_binary <- length(unique_y) == 2L && all(unique_y %in% c(0, 1))

  if (is_binary) {
    fit_full <- tryCatch(
      glm(phenotype ~ module_genotype, data = sub, family = binomial()),
      error = function(e) NULL
    )

    fit_null <- tryCatch(
      glm(phenotype ~ 1, data = sub, family = binomial()),
      error = function(e) NULL
    )

    if (is.null(fit_full) || is.null(fit_null)) {
      return(data.table(
        n_total_model = n_total,
        n_genotypes_model = n_groups,
        response_type = "binary",
        model_type = "binomial_logistic_regression_failed",
        omnibus_statistic = NA_real_,
        omnibus_df = NA_real_,
        omnibus_p = NA_real_,
        PVE_percent = pve,
        PVE_method = "observed_scale_eta_squared",
        logistic_deviance_explained_percent = NA_real_
      ))
    }

    lrt <- tryCatch(
      anova(fit_null, fit_full, test = "Chisq"),
      error = function(e) NULL
    )

    statistic <- if (!is.null(lrt)) {
      suppressWarnings(as.numeric(lrt$Deviance[2]))
    } else {
      NA_real_
    }

    df_test <- if (!is.null(lrt)) {
      suppressWarnings(as.numeric(lrt$Df[2]))
    } else {
      NA_real_
    }

    p_value <- if (!is.null(lrt)) {
      suppressWarnings(as.numeric(lrt$`Pr(>Chi)`[2]))
    } else {
      NA_real_
    }

    deviance_explained <- if (
      is.finite(fit_full$null.deviance) &&
      fit_full$null.deviance > 0
    ) {
      100 * (
        fit_full$null.deviance - fit_full$deviance
      ) / fit_full$null.deviance
    } else {
      NA_real_
    }

    return(data.table(
      n_total_model = n_total,
      n_genotypes_model = n_groups,
      response_type = "binary",
      model_type = "binomial_logistic_regression",
      omnibus_statistic = statistic,
      omnibus_df = df_test,
      omnibus_p = p_value,
      PVE_percent = pve,
      PVE_method = "observed_scale_eta_squared",
      logistic_deviance_explained_percent = deviance_explained
    ))
  }

  fit <- tryCatch(
    lm(phenotype ~ module_genotype, data = sub),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(data.table(
      n_total_model = n_total,
      n_genotypes_model = n_groups,
      response_type = "continuous",
      model_type = "one_way_ANOVA_failed",
      omnibus_statistic = NA_real_,
      omnibus_df = NA_real_,
      omnibus_p = NA_real_,
      PVE_percent = pve,
      PVE_method = "eta_squared",
      logistic_deviance_explained_percent = NA_real_
    ))
  }

  anova_table <- tryCatch(
    anova(fit),
    error = function(e) NULL
  )

  statistic <- if (!is.null(anova_table)) {
    suppressWarnings(as.numeric(anova_table$`F value`[1]))
  } else {
    NA_real_
  }

  df_test <- if (!is.null(anova_table)) {
    suppressWarnings(as.numeric(anova_table$Df[1]))
  } else {
    NA_real_
  }

  p_value <- if (!is.null(anova_table)) {
    suppressWarnings(as.numeric(anova_table$`Pr(>F)`[1]))
  } else {
    NA_real_
  }

  data.table(
    n_total_model = n_total,
    n_genotypes_model = n_groups,
    response_type = "continuous",
    model_type = "one_way_ANOVA",
    omnibus_statistic = statistic,
    omnibus_df = df_test,
    omnibus_p = p_value,
    PVE_percent = pve,
    PVE_method = "eta_squared",
    logistic_deviance_explained_percent = NA_real_
  )
}

model_results_list <- vector(
  "list",
  uniqueN(dt[, .(cluster_id, raw_trait)])
)

model_index <- 0L

for (module_id in unique(dt$cluster_id)) {
  module_traits <- unique(dt[cluster_id == module_id, raw_trait])

  for (trait_i in module_traits) {
    model_index <- model_index + 1L

    sub <- dt[
      cluster_id == module_id &
      raw_trait == trait_i
    ]

    one_result <- run_one_region_trait_model(sub)
    one_result[, cluster_id := module_id]
    one_result[, raw_trait := trait_i]

    model_results_list[[model_index]] <- one_result
  }
}

model_results <- rbindlist(
  model_results_list[seq_len(model_index)],
  fill = TRUE
)

fwrite(
  model_results,
  file.path(OUTDIR, "TableS2_genotype_model_PVE_results.csv")
)

mean_wide <- merge(
  mean_wide,
  model_results,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE,
  sort = FALSE
)

############################
# 10. Merge Step 4 effects for validation and metadata
############################
effects[, cluster_id := trim_char(cluster_id)]
effects[, raw_trait := trim_char(raw_trait)]

# Keep only one row per module-trait combination.
effect_meta_columns <- intersect(
  c(
    "cluster_id",
    "raw_trait",
    "trait_class",
    "BB_minus_AA_z",
    "direction_BB_vs_AA",
    "genotype_pattern_z",
    "chr",
    "region_start_cm",
    "region_end_cm",
    "module_type"
  ),
  names(effects)
)

effects_key <- unique(
  effects[, ..effect_meta_columns],
  by = c("cluster_id", "raw_trait")
)

if ("trait_class" %in% names(effects_key)) {
  setnames(effects_key, "trait_class", "trait_class_step4")
}
if ("chr" %in% names(effects_key)) {
  setnames(effects_key, "chr", "chr_step4")
}
if ("region_start_cm" %in% names(effects_key)) {
  setnames(effects_key, "region_start_cm", "region_start_cm_step4")
}
if ("region_end_cm" %in% names(effects_key)) {
  setnames(effects_key, "region_end_cm", "region_end_cm_step4")
}
if ("module_type" %in% names(effects_key)) {
  setnames(effects_key, "module_type", "module_type_step4")
}

mean_wide <- merge(
  mean_wide,
  effects_key,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE,
  sort = FALSE
)

if (!"BB_minus_AA_z" %in% names(mean_wide)) {
  mean_wide[, BB_minus_AA_z := NA_real_]
}

mean_wide[, BB_minus_AA_z := suppressWarnings(
  as.numeric(BB_minus_AA_z)
)]

mean_wide[, BB_minus_AA_z_difference_check := (
  BB_minus_AA_z_recalculated - BB_minus_AA_z
)]

mean_wide[, effect_match_OK := fifelse(
  is.na(BB_minus_AA_z),
  NA,
  abs(BB_minus_AA_z_difference_check) < 1e-8
)]

############################
# 11. Optional LOD and peak-position metadata
############################
if (file.exists(MEMBER_FILE) && file.info(MEMBER_FILE)$size > 0) {
  members <- fread(MEMBER_FILE)

  member_cluster_col <- find_first_column(
    c("cluster_id", "top_region_id", "region_id"),
    names(members)
  )

  member_trait_col <- find_first_column(
    c("trait", "raw_trait", "lodcolumn", "trait_name"),
    names(members)
  )

  member_pos_col <- find_first_column(
    c("pos_cm", "peak_pos_cm", "pos", "position", "position_cm"),
    names(members)
  )

  member_lod_col <- find_first_column(
    c("lod", "peak_lod", "LOD", "lod_score"),
    names(members)
  )

  if (!is.na(member_cluster_col) && !is.na(member_trait_col)) {
    members[, cluster_id_join := trim_char(get(member_cluster_col))]
    members[, raw_trait_join := trim_char(get(member_trait_col))]

    if (!is.na(member_pos_col)) {
      members[, peak_pos_cm := suppressWarnings(
        as.numeric(get(member_pos_col))
      )]
    } else {
      members[, peak_pos_cm := NA_real_]
    }

    if (!is.na(member_lod_col)) {
      members[, peak_LOD := suppressWarnings(
        as.numeric(get(member_lod_col))
      )]
    } else {
      members[, peak_LOD := NA_real_]
    }

    member_key <- members[
      ,
      .(
        peak_pos_cm = safe_first(peak_pos_cm[is.finite(peak_pos_cm)]),
        peak_LOD = safe_first(peak_LOD[is.finite(peak_LOD)])
      ),
      by = .(
        cluster_id = cluster_id_join,
        raw_trait = raw_trait_join
      )
    ]

    mean_wide <- merge(
      mean_wide,
      member_key,
      by = c("cluster_id", "raw_trait"),
      all.x = TRUE,
      sort = FALSE
    )
  }
}

if (!"peak_pos_cm" %in% names(mean_wide)) {
  mean_wide[, peak_pos_cm := NA_real_]
}
if (!"peak_LOD" %in% names(mean_wide)) {
  mean_wide[, peak_LOD := NA_real_]
}

############################
# 12. Final ordering and manuscript table
############################
mean_wide[, trait_class := factor(
  as.character(trait_class),
  levels = TRAIT_CLASS_LEVELS
)]

mean_wide[, inheritance_class := factor(
  as.character(inheritance_class),
  levels = INHERITANCE_LEVELS
)]

mean_wide[, chr_num := extract_numeric_component(chr)]
mean_wide[, region_num := extract_numeric_component(cluster_id)]
mean_wide[, region_label := paste0(
  cluster_id,
  " (LG",
  chr,
  ")"
)]

setorder(
  mean_wide,
  chr_num,
  region_start_cm,
  region_num,
  trait_class,
  raw_trait
)

full_output <- copy(mean_wide)

fwrite(
  full_output,
  file.path(OUTDIR, "TableS3_additive_dominance_PVE_FULL.csv")
)

manuscript_table <- full_output[
  ,
  .(
    Region = cluster_id,
    LG = chr,
    Peak_position_cM = peak_pos_cm,
    Peak_LOD = peak_LOD,
    Trait = raw_trait,
    Trait_class = as.character(trait_class),
    n_AA,
    n_AB,
    n_BB,
    AA_mean = mean_analysis_AA,
    AB_mean = mean_analysis_AB,
    BB_mean = mean_analysis_BB,
    AA_mean_z = mean_z_AA,
    AB_mean_z = mean_z_AB,
    BB_mean_z = mean_z_BB,
    Additive_effect_a = additive_effect_analysis,
    Dominance_deviation_d = dominance_deviation_analysis,
    Additive_effect_a_z = additive_effect_z,
    Dominance_deviation_d_z = dominance_deviation_z,
    d_over_a,
    Dominance_degree_abs = dominance_degree_abs,
    Inheritance_class = as.character(inheritance_class),
    PVE_percent,
    PVE_method,
    Model = model_type,
    Omnibus_p = omnibus_p,
    Logistic_deviance_explained_percent = logistic_deviance_explained_percent
  )
]

fwrite(
  manuscript_table,
  file.path(OUTDIR, "Table1_additive_dominance_PVE_manuscript.csv")
)

############################
# 13. Inheritance-class definition table
############################
definition_table <- data.table(
  inheritance_class = INHERITANCE_LEVELS,
  operational_definition = c(
    paste0(
      "AB lies within ±",
      100 * ADDITIVE_TOLERANCE_FRACTION,
      "% of the AA-BB difference around the homozygote midpoint"
    ),
    "AB lies between AA and BB and is closer to AA (TEO)",
    "AB lies between AA and BB and is closer to BB (TIC)",
    "AB exceeds the larger homozygote mean beyond the tolerance",
    "AB is below the smaller homozygote mean beyond the tolerance",
    paste0(
      "Absolute BB-AA difference is < ",
      MIN_HOMOZYGOTE_SPAN_Z,
      " phenotype SD"
    ),
    "One or more genotype means are unavailable"
  )
)

fwrite(
  definition_table,
  file.path(OUTDIR, "TableS4_inheritance_class_definitions.csv")
)

############################
# 14. Inheritance-mode summaries
############################
inheritance_counts <- full_output[
  ,
  .N,
  by = .(
    trait_class,
    inheritance_class
  )
]

complete_grid <- CJ(
  trait_class = factor(
    TRAIT_CLASS_LEVELS,
    levels = TRAIT_CLASS_LEVELS
  ),
  inheritance_class = factor(
    INHERITANCE_LEVELS,
    levels = INHERITANCE_LEVELS
  ),
  unique = TRUE
)

inheritance_counts <- merge(
  complete_grid,
  inheritance_counts,
  by = c("trait_class", "inheritance_class"),
  all.x = TRUE
)

inheritance_counts[is.na(N), N := 0L]

fwrite(
  inheritance_counts,
  file.path(OUTDIR, "TableS5_inheritance_mode_counts_by_trait_class.csv")
)

############################
# 15. Figure 5A: additive vs dominance plane
############################
plot_plane_dt <- full_output[
  is.finite(additive_effect_z) &
  is.finite(dominance_deviation_z) &
  !is.na(inheritance_class)
]

if (nrow(plot_plane_dt) > 0L) {
  plot_plane_dt[, inheritance_class := factor(
    as.character(inheritance_class),
    levels = INHERITANCE_LEVELS
  )]

  max_axis <- max(
    abs(c(
      plot_plane_dt$additive_effect_z,
      plot_plane_dt$dominance_deviation_z
    )),
    na.rm = TRUE
  )

  axis_lim <- max(0.5, max_axis * 1.18)

  label_dt <- unique(rbindlist(list(
    plot_plane_dt[
      order(-PVE_percent)
    ][
      1:min(.N, TOP_N_LABELS)
    ],
    plot_plane_dt[
      cluster_id %in% FOCAL_REGIONS
    ]
  ), fill = TRUE), by = c("cluster_id", "raw_trait"))

  label_dt[, point_label := paste0(
    cluster_id,
    ": ",
    raw_trait
  )]

  p_plane <- ggplot(
    plot_plane_dt,
    aes(
      x = additive_effect_z,
      y = dominance_deviation_z,
      color = inheritance_class,
      size = PVE_percent
    )
  ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = MIN_HOMOZYGOTE_SPAN_Z,
      ymax = Inf,
      fill = "#CC79A7",
      alpha = 0.025
    ) +
    annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = -Inf,
      ymax = -MIN_HOMOZYGOTE_SPAN_Z,
      fill = "#D55E00",
      alpha = 0.025
    ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.35,
      linetype = "dotted",
      color = "grey50"
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linewidth = 0.45,
      linetype = "dashed",
      color = "grey50"
    ) +
    geom_abline(
      slope = -1,
      intercept = 0,
      linewidth = 0.45,
      linetype = "dashed",
      color = "grey50"
    ) +
    geom_point(
      alpha = 0.80,
      stroke = 0.25
    ) +
    geom_text(
      data = label_dt,
      aes(label = point_label),
      size = 2.6,
      hjust = -0.05,
      vjust = -0.35,
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = INHERITANCE_COLORS,
      drop = FALSE,
      name = "Inheritance mode"
    ) +
    scale_size_continuous(
      range = c(2.2, 8.0),
      breaks = pretty_breaks(n = 4),
      name = "PVE (%)"
    ) +
    coord_cartesian(
      xlim = c(-axis_lim, axis_lim),
      ylim = c(-axis_lim, axis_lim),
      clip = "off"
    ) +
    labs(
      x = "Additive effect, a = (BB - AA) / 2 (phenotype SD)",
      y = "Dominance deviation, d = AB - (AA + BB) / 2 (phenotype SD)",
      title = "Additive and dominance components of QTL effects",
      subtitle = paste0(
        "Dashed diagonals indicate d = ±a; point size represents observed-scale PVE. ",
        "AA = TEO, BB = TIC."
      )
    ) +
    theme_classic(base_size = 11, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey28"),
      axis.text = element_text(color = "black"),
      legend.position = "right",
      plot.margin = margin(8, 55, 8, 8)
    )

  save_plot_multi(
    p_plane,
    "Figure5A_additive_vs_dominance_plane",
    width = 10.5,
    height = 8.0
  )
} else {
  p_plane <- NULL
  warning("No finite additive/dominance effects available for Figure 5A.")
}

############################
# 16. Figure 5B: strongest additive and dominance effects
############################
top_effects <- full_output[
  is.finite(PVE_percent) &
  is.finite(additive_effect_z) &
  is.finite(dominance_deviation_z)
][
  order(-PVE_percent, -abs(BB_minus_AA_z_recalculated))
][
  1:min(.N, TOP_N_EFFECTS_TO_PLOT)
]

if (nrow(top_effects) > 0L) {
  top_effects[, effect_row_label := paste0(
    cluster_id,
    " | ",
    raw_trait
  )]

  top_effects[, order_index := .I]

  effect_long <- melt(
    top_effects,
    id.vars = c(
      "cluster_id",
      "chr",
      "raw_trait",
      "trait_class",
      "PVE_percent",
      "inheritance_class",
      "effect_row_label",
      "order_index"
    ),
    measure.vars = c(
      "additive_effect_z",
      "dominance_deviation_z"
    ),
    variable.name = "effect_type",
    value.name = "effect_z"
  )

  effect_long[, effect_type := fifelse(
    effect_type == "additive_effect_z",
    "Additive effect (a)",
    "Dominance deviation (d)"
  )]

  effect_long[, effect_row_label := factor(
    effect_row_label,
    levels = rev(unique(top_effects$effect_row_label))
  )]

  effect_long[, effect_type := factor(
    effect_type,
    levels = names(EFFECT_TYPE_COLORS)
  )]

  p_effects <- ggplot(
    effect_long,
    aes(
      x = effect_z,
      y = effect_row_label,
      color = effect_type,
      shape = effect_type
    )
  ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.45,
      color = "grey40"
    ) +
    geom_segment(
      aes(
        x = 0,
        xend = effect_z,
        y = effect_row_label,
        yend = effect_row_label
      ),
      linewidth = 0.45,
      alpha = 0.65,
      position = position_dodge(width = 0.48),
      show.legend = FALSE
    ) +
    geom_point(
      size = 2.8,
      position = position_dodge(width = 0.48)
    ) +
    scale_color_manual(
      values = EFFECT_TYPE_COLORS,
      drop = FALSE
    ) +
    scale_shape_manual(
      values = c(
        "Additive effect (a)" = 16,
        "Dominance deviation (d)" = 17
      ),
      drop = FALSE
    ) +
    labs(
      x = "Effect size (phenotype SD)",
      y = NULL,
      title = "Strongest additive and dominance effects",
      subtitle = paste0(
        "The ", TOP_N_EFFECTS_TO_PLOT,
        " region-trait combinations with the largest PVE are shown"
      ),
      color = NULL,
      shape = NULL
    ) +
    theme_minimal(base_size = 10.5, base_family = "sans") +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 7.5, color = "black"),
      axis.text.x = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey28"),
      legend.position = "bottom"
    )

  effect_height <- max(8, 3 + 0.25 * nrow(top_effects))

  save_plot_multi(
    p_effects,
    "Figure5B_strongest_additive_and_dominance_effects",
    width = 10.5,
    height = effect_height
  )
} else {
  p_effects <- NULL
  warning("No finite effects available for Figure 5B.")
}

############################
# 17. Figure 5C: inheritance modes by trait class
############################
bar_dt <- copy(inheritance_counts)
bar_dt[, trait_class := factor(
  as.character(trait_class),
  levels = TRAIT_CLASS_LEVELS
)]
bar_dt[, inheritance_class := factor(
  as.character(inheritance_class),
  levels = INHERITANCE_LEVELS
)]

p_modes <- ggplot(
  bar_dt,
  aes(
    x = trait_class,
    y = N,
    fill = inheritance_class
  )
) +
  geom_col(
    position = "stack",
    width = 0.74,
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(
    values = INHERITANCE_COLORS,
    limits = INHERITANCE_LEVELS,
    drop = FALSE,
    na.value = "#BDBDBD"
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = NULL,
    y = "Number of QTL-region × trait effects",
    title = "Inheritance modes across phenotype classes",
    subtitle = paste0(
      "Operational classification based on AA, AB and BB standardized means; ",
      "AA = TEO and BB = TIC"
    ),
    fill = "Inheritance mode"
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.text.x = element_text(
      angle = 28,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28"),
    legend.position = "right"
  )

save_plot_multi(
  p_modes,
  "Figure5C_inheritance_modes_by_trait_class",
  width = 10.0,
  height = 6.5
)

############################
# 18. Figure 5D: focal genotype mean profiles
############################
focal_means <- group_stats_long[
  cluster_id %in% FOCAL_REGIONS &
  is.finite(mean_z)
]

if (nrow(focal_means) > 0L) {
  focal_labels <- unique(
    full_output[
      cluster_id %in% FOCAL_REGIONS,
      .(
        cluster_id,
        raw_trait,
        inheritance_class,
        PVE_percent
      )
    ]
  )

  focal_means <- merge(
    focal_means,
    focal_labels,
    by = c("cluster_id", "raw_trait"),
    all.x = TRUE,
    sort = FALSE
  )

  focal_means[, trait_panel := paste0(
    raw_trait,
    "\n",
    as.character(inheritance_class),
    " | PVE = ",
    ifelse(
      is.finite(PVE_percent),
      sprintf("%.1f%%", PVE_percent),
      "NA"
    )
  )]

  focal_means[, module_genotype := factor(
    module_genotype,
    levels = c("AA", "AB", "BB")
  )]

  p_focal <- ggplot(
    focal_means,
    aes(
      x = module_genotype,
      y = mean_z,
      group = raw_trait,
      color = module_genotype
    )
  ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.30,
      linetype = "dotted",
      color = "grey55"
    ) +
    geom_line(
      color = "grey45",
      linewidth = 0.65
    ) +
    geom_errorbar(
      aes(
        ymin = mean_z - se_z,
        ymax = mean_z + se_z
      ),
      width = 0.10,
      linewidth = 0.45
    ) +
    geom_point(
      size = 2.8
    ) +
    facet_grid(
      cluster_id ~ trait_panel,
      scales = "free_y",
      space = "free_x"
    ) +
    scale_color_manual(
      values = GENOTYPE_COLORS,
      drop = FALSE
    ) +
    labs(
      x = "Module genotype",
      y = "Standardized phenotype mean ± SE",
      title = "Genotype mean profiles of focal QTL regions",
      subtitle = "AA = TEO homozygote; AB = heterozygote; BB = TIC homozygote",
      color = "Genotype"
    ) +
    theme_classic(base_size = 10.5, base_family = "sans") +
    theme(
      strip.text = element_text(face = "bold", size = 8),
      axis.text.x = element_text(face = "bold", color = "black"),
      axis.text.y = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey28"),
      legend.position = "bottom",
      panel.spacing.x = unit(0.8, "lines")
    )

  n_focal_traits <- uniqueN(
    focal_means[, .(cluster_id, raw_trait)]
  )

  focal_width <- max(10, 2.3 + 2.2 * n_focal_traits)

  save_plot_multi(
    p_focal,
    "Figure5D_focal_QTL_genotype_mean_profiles",
    width = focal_width,
    height = 7.0
  )
} else {
  p_focal <- NULL
  warning("No focal-region genotype means available for Figure 5D.")
}

############################
# 19. Combined main figure
############################
if (!is.null(p_plane) && !is.null(p_modes)) {
  p_main <- (
    p_plane +
    p_modes +
    patchwork::plot_layout(
      widths = c(1.55, 1.0)
    )
  ) +
    patchwork::plot_annotation(
      title = "Additive and dominance architecture of major QTL regions",
      subtitle = paste0(
        "Effects were calculated from AA, AB and BB module-genotype means; ",
        "PVE is the observed-scale variance explained by module genotype"
      ),
      tag_levels = "A",
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 16
        ),
        plot.subtitle = element_text(
          size = 10,
          color = "grey28"
        )
      )
    )

  save_plot_multi(
    p_main,
    "Figure5_MAIN_additive_dominance_architecture",
    width = 16.5,
    height = 8.2
  )
}

############################
# 20. Focal-region and high-PVE tables
############################
focal_table <- manuscript_table[
  Region %in% FOCAL_REGIONS
]

fwrite(
  focal_table,
  file.path(OUTDIR, "Table2_focal_regions_additive_dominance_PVE.csv")
)

high_pve_table <- manuscript_table[
  is.finite(PVE_percent)
][
  order(-PVE_percent)
][
  1:min(.N, 50)
]

fwrite(
  high_pve_table,
  file.path(OUTDIR, "TableS6_top50_region_trait_effects_by_PVE.csv")
)

############################
# 21. Validation against previous Step 4 group means
############################
validation_summary <- data.table(
  validation_item = c(
    "n_rows_recalculated_group_means",
    "n_rows_previous_step4_group_means",
    "n_region_trait_effects",
    "n_effects_matching_previous_BB_minus_AA_z",
    "n_effects_not_matching_previous_BB_minus_AA_z",
    "n_effects_without_previous_BB_minus_AA_z"
  ),
  value = c(
    nrow(group_stats_long),
    nrow(group_means_previous),
    nrow(full_output),
    sum(full_output$effect_match_OK %in% TRUE, na.rm = TRUE),
    sum(full_output$effect_match_OK %in% FALSE, na.rm = TRUE),
    sum(is.na(full_output$effect_match_OK))
  )
)

fwrite(
  validation_summary,
  file.path(OUTDIR, "STEP5_validation_summary.csv")
)

############################
# 22. Output manifest and session info
############################
output_files <- list.files(
  OUTDIR,
  full.names = TRUE
)

manifest <- data.table(
  file = basename(output_files),
  path = output_files,
  size_bytes = file.info(output_files)$size
)

fwrite(
  manifest,
  file.path(OUTDIR, "STEP5_output_manifest.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTDIR, "STEP5_sessionInfo.txt")
)

cat("\n############################################################\n")
cat("STEP 5 ADDITIVE / DOMINANCE / PVE FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("Main manuscript table:\n")
cat("  Table1_additive_dominance_PVE_manuscript.csv\n\n")
cat("Main figures:\n")
cat("  Figure5A_additive_vs_dominance_plane.*\n")
cat("  Figure5B_strongest_additive_and_dominance_effects.*\n")
cat("  Figure5C_inheritance_modes_by_trait_class.*\n")
cat("  Figure5D_focal_QTL_genotype_mean_profiles.*\n")
cat("  Figure5_MAIN_additive_dominance_architecture.*\n\n")
cat("Important interpretation:\n")
cat("  a > 0: TIC homozygote BB has a higher phenotype than TEO AA.\n")
cat("  a < 0: TIC homozygote BB has a lower phenotype than TEO AA.\n")
cat("  d > 0: AB lies above the homozygote midpoint.\n")
cat("  d < 0: AB lies below the homozygote midpoint.\n")
cat("  PVE is observed-scale variance explained by module genotype.\n")
cat("############################################################\n")
