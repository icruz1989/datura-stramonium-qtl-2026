############################################################
# STEP 1: COMPLETE PHENOTYPE CHARACTERIZATION
# Datura stramonium F2 QTL study
#
# Inputs:
#   Sharedtoppeaks/phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv
#   Sharedtoppeaks/phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv
#
# Outputs:
#   Summary statistics, trait classification, publication-quality
#   density figures, missingness diagnostics, and correlations.
############################################################

############################
# 0. Packages
############################
required_pkgs <- c("data.table", "ggplot2", "ggridges", "scales")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}
library(data.table)
library(ggplot2)
library(ggridges)
library(scales)

############################
# 1. Paths and settings
############################
ROOT_DIR <- getwd()
SHARED_DIR <- file.path(ROOT_DIR, "Sharedtoppeaks")
PLANT_FILE <- file.path(SHARED_DIR, "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv")
HERB_FILE <- file.path(SHARED_DIR, "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv")
OUTDIR <- file.path(ROOT_DIR, "Phenotype_characterization_STEP1")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Close any graphics device left open by a previous interrupted run.
graphics.off()

BASE_FONT <- "sans"
COR_METHOD <- "spearman"
ZERO_HEAVY_THRESHOLD <- 20
MAX_DISCRETE_LEVELS <- 10

CLASS_LEVELS <- c(
  "Growth", "Chemistry", "Herbivores",
  "Damage / resistance", "Fitness", "Other"
)

CLASS_COLORS <- c(
  "Growth" = "#1B9E77",
  "Chemistry" = "#D95F02",
  "Herbivores" = "#7570B3",
  "Damage / resistance" = "#E7298A",
  "Fitness" = "#66A61E",
  "Other" = "#666666"
)

############################################################
# 2. OPTIONAL MANUAL CLASSIFICATION
# Inspect TableS2_trait_classification.csv after the first run.
# Add corrections here and rerun. Example:
# MANUAL_TRAIT_CLASSES <- data.table(
#   trait = c("PC1", "NFruit"),
#   trait_class = c("Chemistry", "Fitness")
# )
############################################################
MANUAL_TRAIT_CLASSES <- data.table(
  trait = c(
    "alt1", "alt2", "alt3", "alt4",
    "log1p_adult_ts_fruits"
  ),
  trait_class = c(
    "Growth", "Growth", "Growth", "Growth",
    "Herbivores"
  )
)

############################################################
# 2B. PUBLICATION LABELS AND ORDER FOR TABLE S1 AND FIGURE 1
#
# The labels in trait_label are plain text for CSV output.
# Scientific names are converted to italics only for plotting.
############################################################
PUBLICATION_TRAIT_METADATA <- data.table(
  trait = c(
    # Growth
    "height_slope", "rgr", "alt1", "alt2", "alt3", "alt4",

    # Chemistry
    "log1p_Ratio_anisodamine",
    "log1p_ratio_3_hydroxy_6_tigloyloxytropane",
    "log1p_ratio_atropine",
    "log1p_ratio_phenylacetaldehyde",
    "log1p_ratio_pyrroline",
    "log1p_ratio_scopolamine",
    "log1p_ratio_triterpenoid",
    "log1p_tot_ratio_alkaloids",

    # Herbivores
    "herbivore_pressure_15_zmean",
    "herbivore_pressure_30_zmean",
    "herbivore_pressure_45_zmean",
    "log1p_adult_ep_15", "log1p_adult_ep_30", "log1p_adult_ep_45",
    "log1p_adult_ld_15", "log1p_adult_ld_30", "log1p_adult_ld_45",
    "log1p_adult_ts_15", "log1p_adult_ts_30", "log1p_adult_ts_45",
    "log1p_adult_ts_fruits",
    "log1p_cluster_ld_15", "log1p_cluster_ld_30", "log1p_cluster_ld_45",
    "log1p_larva_ld_15", "log1p_larva_ld_30", "log1p_larva_ld_45",

    # Damage and resistance
    "dam1_logit", "dam2_logit", "dam3_logit", "dam4_logit", "dam5_logit",
    "damage_AUC_logit", "damage_slope",
    "r1_logit", "r2_logit", "r3_logit", "r4_logit", "r5_logit",
    "resistance_AUC_logit",

    # Fitness
    "seeds_log1p", "survival_binary", "wi_fitness", "wi_fitness_log1p"
  ),
  trait_label = c(
    # Growth
    "Height slope", "RGR", "Height S1", "Height S2", "Height S3", "Height S4",

    # Chemistry
    "Anisodamine",
    "3-hydroxy-6-tigloyloxytropane",
    "Atropine",
    "Phenylacetaldehyde",
    "Pyrroline",
    "Scopolamine",
    "Triterpenoid",
    "Total alkaloids",

    # Herbivores
    "Herbivore pressure S1",
    "Herbivore pressure S2",
    "Herbivore pressure S3",
    "Adult Epitrix parvula S1",
    "Adult Epitrix parvula S2",
    "Adult Epitrix parvula S3",
    "Adult Lema daturaphila S1",
    "Adult Lema daturaphila S2",
    "Adult Lema daturaphila S3",
    "Adult Trichobaris soror S1",
    "Adult Trichobaris soror S2",
    "Adult Trichobaris soror S3",
    "Adults Trichobaris soror in fruits",
    "Eggs Lema daturaphila S1",
    "Eggs Lema daturaphila S2",
    "Eggs Lema daturaphila S3",
    "Larvae Lema daturaphila S1",
    "Larvae Lema daturaphila S2",
    "Larvae Lema daturaphila S3",

    # Damage and resistance
    "Damage S1", "Damage S2", "Damage S3", "Damage S4", "Damage S5",
    "Damage AUC", "Damage slope",
    "Resistance S1", "Resistance S2", "Resistance S3", "Resistance S4",
    "Resistance S5", "Resistance AUC",

    # Fitness
    "Number of seeds", "Survival", "Relative fitness (untransformed)",
    "Relative fitness"
  )
)

PUBLICATION_TRAIT_METADATA[, publication_order := .I]

# The attached publication figure includes log1p relative fitness only.
# The untransformed version contains the same biological endpoint and is kept
# in Table S1 but omitted from the main density figure to avoid duplication.
MAIN_FIGURE_EXCLUDE <- c("wi_fitness")

############################################################
# 3. Helper functions
############################################################
clean_id <- function(x) trimws(as.character(x))

pretty_trait_name <- function(x) {
  x <- gsub("__herbivore$", " [herbivore file]", x)
  x <- gsub("__plant$", " [plant file]", x)
  x <- gsub("_", " ", x)
  x <- gsub("\\.", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

publication_trait_label <- function(x) {
  idx <- match(x, PUBLICATION_TRAIT_METADATA$trait)
  out <- PUBLICATION_TRAIT_METADATA$trait_label[idx]
  fallback <- pretty_trait_name(x)
  out[is.na(out)] <- fallback[is.na(out)]
  out
}

publication_trait_order <- function(x) {
  idx <- match(x, PUBLICATION_TRAIT_METADATA$trait)
  out <- PUBLICATION_TRAIT_METADATA$publication_order[idx]
  # Unlisted traits are retained after all explicitly ordered traits.
  fallback_start <- nrow(PUBLICATION_TRAIT_METADATA) + 1L
  out[is.na(out)] <- fallback_start + match(x[is.na(out)], sort(unique(x[is.na(out)])))
  out
}

# Convert publication labels to native R plotmath syntax. This avoids HTML
# tags and does not depend on ggtext, Cairo, or a particular PDF viewer.
plotmath_trait_label_text <- function(x) {
  species_names <- c(
    "Epitrix parvula",
    "Lema daturaphila",
    "Trichobaris soror"
  )

  vapply(x, function(label_i) {
    species_i <- species_names[
      vapply(species_names, grepl, logical(1), x = label_i, fixed = TRUE)
    ]

    if (length(species_i) == 0L) {
      return(encodeString(label_i, quote = '"'))
    }

    species_i <- species_i[1]
    species_start <- regexpr(species_i, label_i, fixed = TRUE)[1]
    prefix <- if (species_start > 1L) {
      substr(label_i, 1L, species_start - 1L)
    } else {
      ""
    }
    suffix_start <- species_start + nchar(species_i)
    suffix <- if (suffix_start <= nchar(label_i)) {
      substr(label_i, suffix_start, nchar(label_i))
    } else {
      ""
    }

    sprintf(
      "paste(%s, italic(%s), %s)",
      encodeString(prefix, quote = '"'),
      encodeString(species_i, quote = '"'),
      encodeString(suffix, quote = '"')
    )
  }, character(1))
}

plotmath_trait_label_expression <- function(x) {
  parse(text = plotmath_trait_label_text(x))
}

is_integerish <- function(x, tolerance = 1e-8) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(FALSE)
  all(abs(x - round(x)) < tolerance)
}

safe_skewness <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3L) return(NA_real_)
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(NA_real_)
  z <- (x - mean(x)) / s
  n / ((n - 1) * (n - 2)) * sum(z^3)
}

safe_cv <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  m <- mean(x)
  s <- stats::sd(x)
  if (!is.finite(m) || !is.finite(s) || m <= 0 || any(x < 0)) return(NA_real_)
  100 * s / m
}

automatic_trait_class <- function(trait_name) {
  x <- tolower(trait_name)

  if (grepl(
    "damage|resist|herbivory|dam_auc|damage_auc|resistance_auc|(^|[_.])dam[0-9]|(^|[_.])r[0-9]($|[_.])",
    x
  )) {
    return("Damage / resistance")
  }
  if (grepl(
    "herbivore|pressure|larv|adult|zmean|(^|[_.])ld([_.0-9]|$)|(^|[_.])ep([_.0-9]|$)|(^|[_.])ts([_.0-9]|$)",
    x
  )) {
    return("Herbivores")
  }
  if (grepl("seed|surviv|fitness|reprod|fruit|fecund|viab", x)) {
    return("Fitness")
  }
  if (grepl("alkaloid|atrop|scopol|hyoscy|tropane|chem|metabol|ratio|chemistry", x)) {
    return("Chemistry")
  }
  if (grepl("growth|height|alt[0-9]|diam|size|biomass|rgr|leaf|leaves|branch|shoot|root|flower|veget|pc.*growth|growth.*pc", x)) {
    return("Growth")
  }
  "Other"
}

coerce_phenotype_columns <- function(dt, dataset_name) {
  setnames(dt, names(dt)[1], "genotypes_ids")
  dt[, genotypes_ids := clean_id(genotypes_ids)]
  report <- list()

  for (nm in setdiff(names(dt), "genotypes_ids")) {
    original_class <- paste(class(dt[[nm]]), collapse = ";")

    if (is.logical(dt[[nm]])) {
      dt[, (nm) := as.numeric(get(nm))]
      conversion <- "logical_to_numeric"
    } else if (is.numeric(dt[[nm]])) {
      conversion <- "already_numeric"
    } else {
      original <- as.character(dt[[nm]])
      original[trimws(original) == ""] <- NA_character_
      numeric_version <- suppressWarnings(as.numeric(original))
      n_original <- sum(!is.na(original))
      n_success <- sum(!is.na(numeric_version) & !is.na(original))
      fraction <- if (n_original > 0) n_success / n_original else 0

      if (fraction >= 0.95) {
        dt[, (nm) := numeric_version]
        conversion <- sprintf("coerced_to_numeric_%.1f%%", 100 * fraction)
      } else {
        conversion <- sprintf("retained_non_numeric_%.1f%%", 100 * fraction)
      }
    }

    report[[nm]] <- data.table(
      dataset = dataset_name,
      column = nm,
      original_class = original_class,
      final_class = paste(class(dt[[nm]]), collapse = ";"),
      conversion = conversion
    )
  }

  list(data = dt, report = rbindlist(report, fill = TRUE))
}

compare_overlapping_trait <- function(plant_dt, herb_dt, trait_name) {
  a <- plant_dt[, .(genotypes_ids, plant_value = get(trait_name))]
  b <- herb_dt[, .(genotypes_ids, herbivore_value = get(trait_name))]
  m <- merge(a, b, by = "genotypes_ids", all = FALSE)

  if (nrow(m) == 0L || !is.numeric(m$plant_value) || !is.numeric(m$herbivore_value)) {
    return(FALSE)
  }

  valid <- is.finite(m$plant_value) & is.finite(m$herbivore_value)
  if (!any(valid)) return(TRUE)

  isTRUE(all.equal(
    m$plant_value[valid], m$herbivore_value[valid],
    tolerance = 1e-10, check.attributes = FALSE
  ))
}

save_ggplot_publication <- function(plot_object, filename_stem, width, height, dpi = 600) {
  pdf_file  <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))
  tiff_file <- file.path(OUTDIR, paste0(filename_stem, ".tiff"))

  # Remove incomplete files left by a previous failed graphics device.
  if (file.exists(pdf_file))  unlink(pdf_file)
  if (file.exists(tiff_file)) unlink(tiff_file)

  # IMPORTANT FOR macOS:
  # Use the standard R PDF device rather than cairo_pdf. The latter can fail
  # when the Cairo dynamic library is unavailable, producing grid.newpage()
  # and PDF_endpage errors.
  pdf_device_open <- FALSE
  tryCatch(
    {
      grDevices::pdf(
        file = pdf_file,
        width = width,
        height = height,
        onefile = TRUE,
        family = "Helvetica",
        paper = "special",
        useDingbats = FALSE,
        bg = "white"
      )
      pdf_device_open <- TRUE
      print(plot_object)
      grDevices::dev.off()
      pdf_device_open <- FALSE
    },
    error = function(e) {
      if (pdf_device_open && grDevices::dev.cur() > 1L) {
        try(grDevices::dev.off(), silent = TRUE)
      }
      stop(
        "Could not write PDF file: ", pdf_file, "\n",
        "Original error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )

  # TIFF is written with R's native bitmap device. On macOS this normally
  # uses Quartz and does not require Cairo.
  tiff_device_open <- FALSE
  tryCatch(
    {
      grDevices::tiff(
        filename = tiff_file,
        width = width,
        height = height,
        units = "in",
        res = dpi,
        compression = "lzw",
        bg = "white"
      )
      tiff_device_open <- TRUE
      print(plot_object)
      grDevices::dev.off()
      tiff_device_open <- FALSE
    },
    error = function(e) {
      if (tiff_device_open && grDevices::dev.cur() > 1L) {
        try(grDevices::dev.off(), silent = TRUE)
      }
      warning(
        "PDF was written, but TIFF could not be written: ", tiff_file, "\n",
        "Original error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )

  if (!file.exists(pdf_file) || file.info(pdf_file)$size <= 0) {
    stop("The PDF output was not created correctly: ", pdf_file, call. = FALSE)
  }
}

############################################################
# 4. Read and check files
############################################################
input_check <- data.table(
  dataset = c("plant", "herbivore"),
  path = c(PLANT_FILE, HERB_FILE),
  exists = file.exists(c(PLANT_FILE, HERB_FILE))
)
input_check[, size_bytes := fifelse(exists, file.info(path)$size, NA_real_)]
fwrite(input_check, file.path(OUTDIR, "STEP1_input_file_check.csv"))

if (any(!input_check$exists) || any(input_check$size_bytes <= 0)) {
  print(input_check)
  stop("At least one phenotype file is missing or empty.")
}

plant_raw <- fread(PLANT_FILE, na.strings = c("", "NA", "NaN", "."))
herb_raw <- fread(HERB_FILE, na.strings = c("", "NA", "NaN", "."))

plant_result <- coerce_phenotype_columns(copy(plant_raw), "plant")
herb_result <- coerce_phenotype_columns(copy(herb_raw), "herbivore")
plant_pheno <- plant_result$data
herb_pheno <- herb_result$data

fwrite(
  rbindlist(list(plant_result$report, herb_result$report), fill = TRUE),
  file.path(OUTDIR, "STEP1_column_conversion_report.csv")
)

############################################################
# 5. ID checks
############################################################
duplicate_ids <- rbindlist(list(
  plant_pheno[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "plant", genotypes_ids)
  ],
  herb_pheno[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "herbivore", genotypes_ids)
  ]
), fill = TRUE)
fwrite(duplicate_ids, file.path(OUTDIR, "STEP1_duplicate_IDs.csv"))

if (nrow(duplicate_ids) > 0L) {
  stop("Duplicated genotype IDs detected. See STEP1_duplicate_IDs.csv.")
}

id_overlap <- data.table(
  statistic = c("n_plant_IDs", "n_herbivore_IDs", "n_common_IDs", "n_only_plant", "n_only_herbivore"),
  value = c(
    nrow(plant_pheno), nrow(herb_pheno),
    length(intersect(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(herb_pheno$genotypes_ids, plant_pheno$genotypes_ids))
  )
)
fwrite(id_overlap, file.path(OUTDIR, "STEP1_ID_overlap_summary.csv"))

############################################################
# 6. Resolve trait names duplicated between files
############################################################
plant_traits <- setdiff(names(plant_pheno), "genotypes_ids")
herb_traits <- setdiff(names(herb_pheno), "genotypes_ids")
overlapping_traits <- intersect(plant_traits, herb_traits)
overlap_report <- data.table(trait = character(), identical_values = logical(), action = character())

for (tr in overlapping_traits) {
  same_values <- compare_overlapping_trait(plant_pheno, herb_pheno, tr)
  if (same_values) {
    herb_pheno[, (tr) := NULL]
    overlap_report <- rbind(overlap_report, data.table(
      trait = tr, identical_values = TRUE,
      action = "kept_plant_copy_removed_herbivore_copy"
    ))
  } else {
    new_name <- paste0(tr, "__herbivore")
    setnames(herb_pheno, tr, new_name)
    overlap_report <- rbind(overlap_report, data.table(
      trait = tr, identical_values = FALSE,
      action = paste0("renamed_herbivore_copy_to_", new_name)
    ))
  }
}
fwrite(overlap_report, file.path(OUTDIR, "STEP1_overlapping_trait_resolution.csv"))

############################################################
# 7. Long phenotype table
############################################################
numeric_plant_traits <- setdiff(names(plant_pheno)[vapply(plant_pheno, is.numeric, logical(1))], "genotypes_ids")
numeric_herb_traits <- setdiff(names(herb_pheno)[vapply(herb_pheno, is.numeric, logical(1))], "genotypes_ids")

non_numeric_traits <- rbindlist(list(
  data.table(dataset = "plant", trait = setdiff(setdiff(names(plant_pheno), "genotypes_ids"), numeric_plant_traits)),
  data.table(dataset = "herbivore", trait = setdiff(setdiff(names(herb_pheno), "genotypes_ids"), numeric_herb_traits))
), fill = TRUE)
fwrite(non_numeric_traits, file.path(OUTDIR, "STEP1_excluded_non_numeric_traits.csv"))

plant_long <- melt(
  plant_pheno, id.vars = "genotypes_ids", measure.vars = numeric_plant_traits,
  variable.name = "trait", value.name = "value", variable.factor = FALSE
)
plant_long[, source_file := "plant"]

herb_long <- melt(
  herb_pheno, id.vars = "genotypes_ids", measure.vars = numeric_herb_traits,
  variable.name = "trait", value.name = "value", variable.factor = FALSE
)
herb_long[, source_file := "herbivore"]

phenotype_long <- rbindlist(list(plant_long, herb_long), use.names = TRUE, fill = TRUE)
phenotype_long[, trait := as.character(trait)]
phenotype_long[, value := as.numeric(value)]

############################################################
# 8. Trait classification
############################################################
trait_classification <- unique(phenotype_long[, .(trait, source_file)])
trait_classification[, trait_class := vapply(trait, automatic_trait_class, character(1))]

if (nrow(MANUAL_TRAIT_CLASSES) > 0L) {
  invalid_classes <- setdiff(unique(MANUAL_TRAIT_CLASSES$trait_class), CLASS_LEVELS)
  if (length(invalid_classes) > 0L) {
    stop("Invalid manual class(es): ", paste(invalid_classes, collapse = ", "))
  }
  for (i in seq_len(nrow(MANUAL_TRAIT_CLASSES))) {
    trait_classification[
      trait == MANUAL_TRAIT_CLASSES$trait[i],
      trait_class := MANUAL_TRAIT_CLASSES$trait_class[i]
    ]
  }
}

trait_classification[, trait_class := factor(trait_class, levels = CLASS_LEVELS)]
trait_classification[, trait_label := publication_trait_label(trait)]
trait_classification[, publication_order := publication_trait_order(trait)]
setorder(trait_classification, trait_class, publication_order, trait)

phenotype_long <- merge(
  phenotype_long, trait_classification,
  by = c("trait", "source_file"), all.x = TRUE, sort = FALSE
)
fwrite(trait_classification, file.path(OUTDIR, "TableS2_trait_classification.csv"))

if (any(trait_classification$trait_class == "Other")) {
  warning("Some traits were classified as Other. Inspect TableS2 and use MANUAL_TRAIT_CLASSES.")
}

############################################################
# 9. Summary statistics
############################################################
trait_summary <- phenotype_long[, {
  finite_x <- value[is.finite(value)]
  n_total <- .N
  n_observed <- length(finite_x)
  n_missing <- n_total - n_observed
  n_unique <- uniqueN(finite_x)

  mean_x <- if (n_observed > 0L) mean(finite_x) else NA_real_
  median_x <- if (n_observed > 0L) median(finite_x) else NA_real_
  sd_x <- if (n_observed > 1L) sd(finite_x) else NA_real_
  min_x <- if (n_observed > 0L) min(finite_x) else NA_real_
  max_x <- if (n_observed > 0L) max(finite_x) else NA_real_
  q1_x <- if (n_observed > 0L) as.numeric(quantile(finite_x, 0.25, names = FALSE)) else NA_real_
  q3_x <- if (n_observed > 0L) as.numeric(quantile(finite_x, 0.75, names = FALSE)) else NA_real_
  n_zero <- if (n_observed > 0L) sum(finite_x == 0) else NA_integer_
  zero_percent <- if (n_observed > 0L) 100 * n_zero / n_observed else NA_real_

  plot_type <- if (n_unique <= 2L) {
    "binary"
  } else if (n_unique <= MAX_DISCRETE_LEVELS && is_integerish(finite_x)) {
    "discrete"
  } else {
    "density"
  }

  list(
    n_total = n_total,
    n_observed = n_observed,
    n_missing = n_missing,
    missing_percent = 100 * n_missing / n_total,
    n_unique = n_unique,
    mean = mean_x,
    median = median_x,
    sd = sd_x,
    minimum = min_x,
    q1 = q1_x,
    q3 = q3_x,
    maximum = max_x,
    range = max_x - min_x,
    coefficient_variation_percent = safe_cv(finite_x),
    cv_interpretable = n_observed > 1L && all(finite_x >= 0) && is.finite(mean_x) && mean_x > 0,
    skewness = safe_skewness(finite_x),
    n_zero = n_zero,
    zero_percent = zero_percent,
    zero_heavy = is.finite(zero_percent) && zero_percent >= ZERO_HEAVY_THRESHOLD,
    plot_type = plot_type
  )
}, by = .(trait, trait_label, source_file, trait_class)]

trait_summary[, publication_order := publication_trait_order(trait)]
setorder(trait_summary, trait_class, publication_order, trait)
trait_summary[, publication_order := NULL]
fwrite(trait_summary, file.path(OUTDIR, "TableS1_phenotype_summary_statistics.csv"))

############################################################
# 10. Combined wide table
############################################################
phenotype_wide <- dcast(
  phenotype_long, genotypes_ids ~ trait, value.var = "value",
  fun.aggregate = function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0L) NA_real_ else x[1]
  }
)
fwrite(phenotype_wide, file.path(OUTDIR, "STEP1_combined_numeric_phenotypes_wide.csv"))

############################################################
# 11. Main publication figure: standardized density ridgelines
############################################################
density_traits <- trait_summary[
  plot_type == "density" & n_observed >= 3L & is.finite(sd) & sd > 0,
  trait
]

main_density_traits <- setdiff(density_traits, MAIN_FIGURE_EXCLUDE)

density_long <- phenotype_long[trait %in% main_density_traits & is.finite(value)]
density_long[, z_value := (value - mean(value)) / sd(value), by = trait]
density_long[, z_value_plot := pmax(pmin(z_value, 5), -5)]

density_order <- trait_classification[
  trait %in% main_density_traits
][order(trait_class, publication_order, trait)]
density_long[, trait_factor := factor(trait, levels = rev(density_order$trait))]

p_density_ridges <- ggplot(
  density_long,
  aes(x = z_value_plot, y = trait_factor, fill = trait_class)
) +
  geom_vline(xintercept = 0, linewidth = 0.35, linetype = "dashed", color = "grey45") +
  ggridges::geom_density_ridges(
    scale = 0.95, rel_min_height = 0.01, alpha = 0.82,
    color = "white", linewidth = 0.28
  ) +
  facet_grid(rows = vars(trait_class), scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = CLASS_COLORS, drop = FALSE) +
  scale_y_discrete(
    labels = function(x) {
      plotmath_trait_label_expression(publication_trait_label(x))
    }
  ) +
  scale_x_continuous(breaks = -4:4, limits = c(-5, 5), expand = expansion(mult = c(0.01, 0.02))) +
  labs(
    x = "Standardized phenotype (z-score)", y = NULL
  ) +
  theme_minimal(base_size = 10.5, base_family = BASE_FONT) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(linewidth = 0.25, color = "grey88"),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1),
    axis.text.y = element_text(size = 7.5, color = "black"),
    axis.text.x = element_text(size = 8.5, color = "black"),
    axis.title.x = element_text(size = 10, margin = margin(t = 8)),
    legend.position = "none",
    plot.margin = margin(8, 12, 8, 8)
  )

# Retain the original page height so the regenerated figure matches the
# dimensions of the manually edited publication PDF.
ridge_height <- max(8, 2.2 + 0.26 * length(density_traits))
save_ggplot_publication(
  p_density_ridges, "Figure1_phenotype_density_ridgeline",
  width = 9.2, height = ridge_height
)

############################################################
# 12. Raw-scale density panels by biological class
############################################################
raw_density_stats <- trait_summary[
  trait %in% density_traits,
  .(trait, trait_label, trait_class, median)
]

for (class_i in CLASS_LEVELS) {
  class_traits <- trait_summary[
    trait_class == class_i & trait %in% density_traits,
    trait
  ]
  if (length(class_traits) == 0L) next

  plot_data <- phenotype_long[trait %in% class_traits & is.finite(value)]
  plot_data[, trait_factor := factor(
    trait,
    levels = class_traits,
    labels = plotmath_trait_label_text(publication_trait_label(class_traits))
  )]

  median_data <- raw_density_stats[trait %in% class_traits]
  median_data[, trait_factor := factor(
    trait,
    levels = class_traits,
    labels = plotmath_trait_label_text(publication_trait_label(class_traits))
  )]

  class_color <- unname(CLASS_COLORS[class_i])

  p_raw <- ggplot(plot_data, aes(x = value)) +
    geom_density(fill = class_color, color = class_color, alpha = 0.60, linewidth = 0.45, na.rm = TRUE) +
    geom_rug(color = alpha(class_color, 0.30), sides = "b", linewidth = 0.25, alpha = 0.35) +
    geom_vline(
      data = median_data, aes(xintercept = median),
      linewidth = 0.40, linetype = "dashed", color = "grey20"
    ) +
    facet_wrap(
      ~ trait_factor,
      scales = "free",
      ncol = 3,
      labeller = label_parsed
    ) +
    labs(
      x = "Phenotype value", y = "Density",
      title = paste0(class_i, " phenotypes"),
      subtitle = "Dashed lines indicate trait medians"
    ) +
    theme_classic(base_size = 10.5, base_family = BASE_FONT) +
    theme(
      strip.background = element_rect(fill = alpha(class_color, 0.12), color = NA),
      strip.text = element_text(face = "bold", size = 9),
      axis.text = element_text(size = 8, color = "black"),
      axis.title = element_text(size = 9.5),
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey30"),
      panel.spacing = unit(0.8, "lines")
    )

  safe_class_name <- gsub("[^A-Za-z0-9]+", "_", class_i)
  n_rows <- ceiling(length(class_traits) / 3)
  save_ggplot_publication(
    p_raw, paste0("FigureS1_raw_density_", safe_class_name),
    width = 10, height = max(4.2, 2.7 * n_rows)
  )
}

############################################################
# 13. Binary/discrete phenotype frequency panels
############################################################
discrete_traits <- trait_summary[
  plot_type %in% c("binary", "discrete") & n_observed > 0,
  trait
]

if (length(discrete_traits) > 0L) {
  discrete_data <- phenotype_long[trait %in% discrete_traits & is.finite(value)]
  discrete_data[, value_factor := factor(value, levels = sort(unique(value))), by = trait]

  discrete_order <- trait_classification[
    trait %in% discrete_traits
  ][order(trait_class, publication_order, trait), trait]

  discrete_data[, trait_factor := factor(
    trait,
    levels = discrete_order,
    labels = plotmath_trait_label_text(publication_trait_label(discrete_order))
  )]

  discrete_counts <- discrete_data[, .N, by = .(trait, trait_factor, trait_class, value_factor)]
  discrete_counts[, proportion := N / sum(N), by = trait]

  p_discrete <- ggplot(
    discrete_counts,
    aes(x = value_factor, y = proportion, fill = trait_class)
  ) +
    geom_col(width = 0.78, color = "white", linewidth = 0.25) +
    facet_wrap(
      ~ trait_factor,
      scales = "free_x",
      ncol = 3,
      labeller = label_parsed
    ) +
    scale_fill_manual(values = CLASS_COLORS, drop = FALSE) +
    scale_y_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.08))) +
    labs(
      x = "Observed value", y = "Proportion of individuals",
      title = "Binary and discrete phenotypes"
    ) +
    theme_classic(base_size = 10.5, base_family = BASE_FONT) +
    theme(
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold", size = 9),
      axis.text = element_text(size = 8, color = "black"),
      plot.title = element_text(face = "bold", size = 13),
      legend.position = "none",
      panel.spacing = unit(0.8, "lines")
    )

  n_rows <- ceiling(length(discrete_traits) / 3)
  save_ggplot_publication(
    p_discrete, "FigureS2_discrete_phenotype_frequencies",
    width = 10, height = max(4.2, 2.7 * n_rows)
  )
}

############################################################
# 14. Missingness figure
############################################################
missing_plot_data <- copy(trait_summary)
missing_order <- trait_summary[order(trait_class, missing_percent, trait), trait]
missing_plot_data[, trait_factor := factor(trait, levels = rev(missing_order))]

p_missing <- ggplot(
  missing_plot_data,
  aes(x = missing_percent, y = trait_factor, fill = trait_class)
) +
  geom_col(width = 0.72, color = "white", linewidth = 0.20) +
  facet_grid(rows = vars(trait_class), scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = CLASS_COLORS, drop = FALSE) +
  scale_y_discrete(
    labels = function(x) {
      plotmath_trait_label_expression(publication_trait_label(x))
    }
  ) +
  scale_x_continuous(labels = percent_format(scale = 1, accuracy = 1), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Missing observations", y = NULL, title = "Phenotype completeness") +
  theme_minimal(base_size = 10.5, base_family = BASE_FONT) +
  theme(
    panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 10, hjust = 1),
    axis.text.y = element_text(size = 7.5, color = "black"),
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "none"
  )

save_ggplot_publication(
  p_missing, "FigureS3_phenotype_missingness",
  width = 8.5, height = max(7, 2 + 0.22 * nrow(trait_summary))
)

############################################################
# 15. Pairwise Spearman correlations
############################################################
cor_traits <- trait_summary[n_observed >= 3L & n_unique >= 2L, trait]
cor_pairs <- list()
pair_index <- 0L

if (length(cor_traits) >= 2L) {
  for (i in seq_len(length(cor_traits) - 1L)) {
    for (j in (i + 1L):length(cor_traits)) {
      trait_x <- cor_traits[i]
      trait_y <- cor_traits[j]
      x <- phenotype_wide[[trait_x]]
      y <- phenotype_wide[[trait_y]]
      keep <- is.finite(x) & is.finite(y)
      n_pair <- sum(keep)
      pair_index <- pair_index + 1L

      if (n_pair >= 3L && uniqueN(x[keep]) >= 2L && uniqueN(y[keep]) >= 2L) {
        test <- tryCatch(
          suppressWarnings(cor.test(x[keep], y[keep], method = COR_METHOD, exact = FALSE)),
          error = function(e) NULL
        )
        rho <- if (is.null(test)) NA_real_ else unname(test$estimate)
        p_value <- if (is.null(test)) NA_real_ else test$p.value
      } else {
        rho <- NA_real_
        p_value <- NA_real_
      }

      cor_pairs[[pair_index]] <- data.table(
        trait_1 = trait_x, trait_2 = trait_y,
        n_pairwise = n_pair, correlation = rho, p_value = p_value
      )
    }
  }
}

correlation_table <- rbindlist(cor_pairs, fill = TRUE)

if (nrow(correlation_table) > 0L) {
  correlation_table[, q_value_BH := p.adjust(p_value, method = "BH")]
  correlation_table[, significance_FDR := fifelse(
    is.na(q_value_BH), "",
    fifelse(q_value_BH < 0.001, "***",
      fifelse(q_value_BH < 0.01, "**",
        fifelse(q_value_BH < 0.05, "*", "")
      )
    )
  )]
  fwrite(correlation_table, file.path(OUTDIR, "TableS3_pairwise_Spearman_correlations.csv"))
}

############################################################
# 16. Correlation heatmap
############################################################
if (nrow(correlation_table) > 0L) {
  trait_order <- trait_classification[
    trait %in% cor_traits
  ][order(trait_class, publication_order, trait), trait]

  diagonal <- data.table(
    trait_1 = trait_order,
    trait_2 = trait_order,
    n_pairwise = trait_summary[match(trait_order, trait), n_observed],
    correlation = 1,
    p_value = 0,
    q_value_BH = 0,
    significance_FDR = ""
  )

  heatmap_data <- rbindlist(list(correlation_table, diagonal), fill = TRUE)
  heatmap_data[, x_index := match(trait_1, trait_order)]
  heatmap_data[, y_index := match(trait_2, trait_order)]
  heatmap_data <- heatmap_data[x_index <= y_index]

  heatmap_data[, trait_1_factor := factor(
    trait_1,
    levels = trait_order
  )]
  heatmap_data[, trait_2_factor := factor(
    trait_2,
    levels = rev(trait_order)
  )]

  p_cor <- ggplot(
    heatmap_data,
    aes(x = trait_1_factor, y = trait_2_factor, fill = correlation)
  ) +
    geom_tile(color = "white", linewidth = 0.20) +
    geom_text(aes(label = significance_FDR), size = 2.2, color = "black", na.rm = TRUE) +
    scale_x_discrete(
      labels = function(x) {
        plotmath_trait_label_expression(publication_trait_label(x))
      }
    ) +
    scale_y_discrete(
      labels = function(x) {
        plotmath_trait_label_expression(publication_trait_label(x))
      }
    ) +
    scale_fill_gradient2(
      low = "#3B4CC0", mid = "white", high = "#B40426",
      midpoint = 0, limits = c(-1, 1),
      breaks = c(-1, -0.5, 0, 0.5, 1), name = expression(rho)
    ) +
    coord_fixed() +
    labs(
      x = NULL, y = NULL,
      title = "Phenotypic correlation structure",
      subtitle = "Pairwise Spearman correlations; asterisks indicate Benjamini-Hochberg FDR < 0.05"
    ) +
    theme_minimal(base_size = 9, base_family = BASE_FONT) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(
        angle = 55, hjust = 1, vjust = 1, size = 6.8, color = "black"
      ),
      axis.text.y = element_text(size = 6.8, color = "black"),
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey30"),
      legend.title = element_text(face = "italic")
    )

  cor_size <- max(9, 0.32 * length(trait_order) + 3)
  save_ggplot_publication(
    p_cor, "FigureS4_phenotypic_correlation_heatmap",
    width = cor_size, height = cor_size
  )
}

############################################################
# 17. Concise manuscript overview
############################################################
overview_table <- trait_summary[, .(
  trait_class, trait, n_observed, n_missing, missing_percent,
  mean, median, sd, minimum, maximum, skewness,
  zero_percent, plot_type
)]
fwrite(overview_table, file.path(OUTDIR, "TableS4_phenotype_overview_for_manuscript.csv"))

############################################################
# 18. Manifest and session information
############################################################
output_files <- list.files(OUTDIR, full.names = TRUE)
output_manifest <- data.table(
  file = basename(output_files), path = output_files,
  size_bytes = file.info(output_files)$size
)
fwrite(output_manifest, file.path(OUTDIR, "STEP1_output_manifest.csv"))
capture.output(sessionInfo(), file = file.path(OUTDIR, "STEP1_sessionInfo.txt"))

cat("\n############################################################\n")
cat("STEP 1 PHENOTYPE CHARACTERIZATION FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("Number of numeric phenotypes:", nrow(trait_summary), "\n")
cat("Traits classified as Other:", sum(trait_classification$trait_class == "Other"), "\n")
cat("Continuous density traits:", length(density_traits), "\n")
cat("Binary/discrete traits:", length(discrete_traits), "\n\n")
cat("Key outputs:\n")
cat("  TableS1_phenotype_summary_statistics.csv\n")
cat("  TableS2_trait_classification.csv\n")
cat("  TableS3_pairwise_Spearman_correlations.csv\n")
cat("  Figure1_phenotype_density_ridgeline.pdf/.tiff\n")
cat("  FigureS4_phenotypic_correlation_heatmap.pdf/.tiff\n")
cat("############################################################\n")
