############################################################
# STEP 2: MULTIVARIATE PHENOTYPIC ARCHITECTURE
# Datura stramonium F2 QTL study
#
# IMPORTANT CORRECTION:
# alt1-alt5 are plant height measurements (altura), therefore
# they are classified as GROWTH, not chemistry.
#
# Inputs:
#   Sharedtoppeaks/phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv
#   Sharedtoppeaks/phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv
#
# Outputs:
#   - Trait classification
#   - Complete Spearman correlation table with BH-FDR
#   - Category-level summaries
#   - Complete publication-quality heatmap
#   - Focused heatmaps for the main biological questions
#
# Graphics are exported as TIFF and PNG with ragg to avoid
# PDF/Cairo problems on macOS.
############################################################

############################
# 0. Packages
############################
required_pkgs <- c("data.table", "ggplot2", "ragg", "scales")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(data.table)
library(ggplot2)
library(scales)

############################
# 1. Paths and settings
############################
ROOT_DIR <- getwd()
SHARED_DIR <- file.path(ROOT_DIR, "Sharedtoppeaks")

PLANT_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv"
)
HERB_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv"
)

# Short ASCII-only path to avoid macOS/iCloud path problems.
OUTDIR <- file.path(
  path.expand("~"),
  "Datura_QTL_outputs",
  "Phenotypic_architecture_STEP2"
)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

MIN_PAIRWISE_N <- 20
CLASS_LEVELS <- c(
  "Growth",
  "Chemistry",
  "Herbivores",
  "Damage / resistance",
  "Fitness",
  "Other"
)

############################
# 2. Manual corrections
############################
# Exact names here override automatic classification.
MANUAL_TRAIT_CLASSES <- data.table(
  trait = c("alt1", "alt2", "alt3", "alt4", "alt5"),
  trait_class = rep("Growth", 5)
)

############################
# 3. Helper functions
############################
clean_id <- function(x) trimws(as.character(x))

pretty_trait_name <- function(x) {
  x <- gsub("__herbivore$", " [herbivore file]", x)
  x <- gsub("__plant$", " [plant file]", x)
  x <- gsub("[_\\.]", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

automatic_trait_class <- function(trait_name) {
  x <- tolower(trimws(trait_name))

  # alt1-alt5 = altura/height, not alkaloids.
  if (
    grepl("^alt[1-5]$", x) ||
    grepl(
      "altura|height|growth|diam|size|biomass|rgr|leaf|leaves|branch|shoot|root|veget|growth.*pc|pc.*growth",
      x
    )
  ) return("Growth")

  if (grepl("seed|surviv|fitness|reprod|fruit|fecund|viab", x)) {
    return("Fitness")
  }

  if (
    grepl("damage|resist|damage_auc|resistance_auc|dam_auc|res_auc", x) ||
    grepl("^dam[1-9][0-9]*$", x) ||
    grepl("^r[1-9][0-9]*$", x)
  ) return("Damage / resistance")

  if (
    grepl("herbivore|pressure|larv|adult|zmean", x) ||
    grepl("(^|[_.])ld([_.0-9]|$)", x) ||
    grepl("(^|[_.])ep([_.0-9]|$)", x) ||
    grepl("(^|[_.])ts([_.0-9]|$)", x)
  ) return("Herbivores")

  # Deliberately narrow chemistry rule.
  if (grepl(
    "alkaloid|atrop|scopol|hyoscy|tropane|chem|metabol|alk[1-9]|ratio",
    x
  )) return("Chemistry")

  "Other"
}

coerce_numeric_phenotypes <- function(dt, dataset_name) {
  setnames(dt, names(dt)[1], "genotypes_ids")
  dt[, genotypes_ids := clean_id(genotypes_ids)]

  report <- list()
  for (nm in setdiff(names(dt), "genotypes_ids")) {
    old_class <- paste(class(dt[[nm]]), collapse = ";")

    if (!is.numeric(dt[[nm]])) {
      raw <- as.character(dt[[nm]])
      raw[trimws(raw) == ""] <- NA_character_
      num <- suppressWarnings(as.numeric(raw))
      denominator <- sum(!is.na(raw))
      success <- if (denominator > 0) {
        sum(!is.na(num) & !is.na(raw)) / denominator
      } else 0

      if (success >= 0.95) {
        dt[, (nm) := num]
        action <- sprintf("converted_to_numeric_%.1f%%", 100 * success)
      } else {
        action <- sprintf("retained_non_numeric_%.1f%%", 100 * success)
      }
    } else {
      action <- "already_numeric"
    }

    report[[length(report) + 1L]] <- data.table(
      dataset = dataset_name,
      trait = nm,
      original_class = old_class,
      final_class = paste(class(dt[[nm]]), collapse = ";"),
      action = action
    )
  }

  list(data = dt, report = rbindlist(report, fill = TRUE))
}

same_overlapping_trait <- function(plant_dt, herb_dt, trait_name) {
  a <- plant_dt[, .(genotypes_ids, value_plant = get(trait_name))]
  b <- herb_dt[, .(genotypes_ids, value_herbivore = get(trait_name))]
  m <- merge(a, b, by = "genotypes_ids", all = FALSE)
  valid <- is.finite(m$value_plant) & is.finite(m$value_herbivore)
  if (!any(valid)) return(TRUE)
  isTRUE(all.equal(
    m$value_plant[valid],
    m$value_herbivore[valid],
    tolerance = 1e-10,
    check.attributes = FALSE
  ))
}

safe_cor_test <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  n <- sum(keep)
  if (n < MIN_PAIRWISE_N || uniqueN(x[keep]) < 2 || uniqueN(y[keep]) < 2) {
    return(list(n = n, rho = NA_real_, p = NA_real_))
  }

  z <- tryCatch(
    suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE)),
    error = function(e) NULL
  )

  if (is.null(z)) return(list(n = n, rho = NA_real_, p = NA_real_))
  list(n = n, rho = unname(z$estimate), p = z$p.value)
}

save_plot_ragg <- function(plot_object, filename_stem, width, height, dpi = 600) {
  # Final files are written to the short ASCII-only OUTDIR.
  pdf_file  <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))
  tiff_file <- file.path(OUTDIR, paste0(filename_stem, ".tiff"))
  png_file  <- file.path(OUTDIR, paste0(filename_stem, ".png"))

  # Render the PDF first in a safe staging directory. This avoids
  # PDF_endpage/write failures caused by long, synced, or Unicode paths.
  pdf_staging_dir <- file.path(
    path.expand("~"),
    "Datura_QTL_outputs",
    "pdf_staging"
  )
  dir.create(pdf_staging_dir, recursive = TRUE, showWarnings = FALSE)
  temporary_pdf <- tempfile(
    pattern = paste0(filename_stem, "_"),
    tmpdir = pdf_staging_dir,
    fileext = ".pdf"
  )

  for (f in c(pdf_file, tiff_file, png_file, temporary_pdf)) {
    if (file.exists(f)) unlink(f, force = TRUE)
  }

  # Close any device left open by a previous failed run.
  while (grDevices::dev.cur() > 1L) {
    try(grDevices::dev.off(), silent = TRUE)
  }

  pdf_success <- FALSE
  pdf_error <- NULL

  tryCatch({
    # On macOS, Quartz is independent of Cairo and is normally the most
    # reliable vector PDF device. Use native pdf() only as a fallback.
    if (identical(Sys.info()[["sysname"]], "Darwin") &&
        isTRUE(capabilities("aqua"))) {
      grDevices::quartz(
        type = "pdf",
        file = temporary_pdf,
        width = width,
        height = height,
        pointsize = 10,
        family = "Helvetica",
        antialias = "subpixel"
      )
    } else {
      grDevices::pdf(
        file = temporary_pdf,
        width = width,
        height = height,
        onefile = TRUE,
        family = "Helvetica",
        paper = "special",
        useDingbats = FALSE,
        compress = TRUE,
        bg = "white"
      )
    }

    print(plot_object)
    grDevices::dev.off()
    pdf_success <- file.exists(temporary_pdf) &&
      is.finite(file.info(temporary_pdf)$size) &&
      file.info(temporary_pdf)$size > 0
  }, error = function(e) {
    pdf_error <<- conditionMessage(e)
    while (grDevices::dev.cur() > 1L) {
      try(grDevices::dev.off(), silent = TRUE)
    }
  })

  if (pdf_success) {
    copied <- file.copy(
      from = temporary_pdf,
      to = pdf_file,
      overwrite = TRUE,
      copy.mode = TRUE,
      copy.date = TRUE
    )
    if (!isTRUE(copied)) {
      warning(
        "The PDF was created but could not be copied to OUTDIR. ",
        "It remains at: ", temporary_pdf
      )
    } else {
      unlink(temporary_pdf, force = TRUE)
    }
  } else {
    warning(
      "PDF creation failed for ", filename_stem,
      if (!is.null(pdf_error)) paste0(": ", pdf_error) else "",
      ". TIFF and PNG export will continue."
    )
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
}

############################
# 4. Read and validate inputs
############################
input_check <- data.table(
  dataset = c("plant", "herbivore"),
  path = c(PLANT_FILE, HERB_FILE),
  exists = file.exists(c(PLANT_FILE, HERB_FILE))
)
input_check[, size_bytes := fifelse(exists, file.info(path)$size, NA_real_)]
fwrite(input_check, file.path(OUTDIR, "STEP2_input_file_check.csv"))

if (any(!input_check$exists) || any(input_check$size_bytes <= 0)) {
  print(input_check)
  stop("Run the script from the directory containing Sharedtoppeaks.")
}

plant_result <- coerce_numeric_phenotypes(
  fread(PLANT_FILE, na.strings = c("", "NA", "NaN", ".")),
  "plant"
)
herb_result <- coerce_numeric_phenotypes(
  fread(HERB_FILE, na.strings = c("", "NA", "NaN", ".")),
  "herbivore"
)

plant_pheno <- plant_result$data
herb_pheno <- herb_result$data

fwrite(
  rbindlist(list(plant_result$report, herb_result$report), fill = TRUE),
  file.path(OUTDIR, "STEP2_column_conversion_report.csv")
)

############################
# 5. Check IDs and overlapping columns
############################
duplicate_ids <- rbindlist(list(
  plant_pheno[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "plant", genotypes_ids)
  ],
  herb_pheno[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "herbivore", genotypes_ids)
  ]
))
fwrite(duplicate_ids, file.path(OUTDIR, "STEP2_duplicate_IDs.csv"))
if (nrow(duplicate_ids) > 0) stop("Duplicated IDs found; see STEP2_duplicate_IDs.csv.")

id_summary <- data.table(
  statistic = c("plant_IDs", "herbivore_IDs", "common_IDs", "plant_only", "herbivore_only"),
  value = c(
    nrow(plant_pheno),
    nrow(herb_pheno),
    length(intersect(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(herb_pheno$genotypes_ids, plant_pheno$genotypes_ids))
  )
)
fwrite(id_summary, file.path(OUTDIR, "STEP2_ID_summary.csv"))

plant_traits <- setdiff(names(plant_pheno), "genotypes_ids")
herb_traits <- setdiff(names(herb_pheno), "genotypes_ids")
overlap_traits <- intersect(plant_traits, herb_traits)
overlap_report <- data.table(trait = character(), identical_values = logical(), action = character())

for (tr in overlap_traits) {
  same_values <- same_overlapping_trait(plant_pheno, herb_pheno, tr)
  if (same_values) {
    herb_pheno[, (tr) := NULL]
    overlap_report <- rbind(overlap_report, data.table(
      trait = tr,
      identical_values = TRUE,
      action = "kept_plant_copy"
    ))
  } else {
    new_name <- paste0(tr, "__herbivore")
    setnames(herb_pheno, tr, new_name)
    overlap_report <- rbind(overlap_report, data.table(
      trait = tr,
      identical_values = FALSE,
      action = paste0("renamed_herbivore_copy_to_", new_name)
    ))
  }
}
fwrite(overlap_report, file.path(OUTDIR, "STEP2_overlapping_traits.csv"))

############################
# 6. Combine numeric phenotypes
############################
numeric_plant <- setdiff(
  names(plant_pheno)[vapply(plant_pheno, is.numeric, logical(1))],
  "genotypes_ids"
)
numeric_herb <- setdiff(
  names(herb_pheno)[vapply(herb_pheno, is.numeric, logical(1))],
  "genotypes_ids"
)

combined <- merge(
  plant_pheno[, c("genotypes_ids", numeric_plant), with = FALSE],
  herb_pheno[, c("genotypes_ids", numeric_herb), with = FALSE],
  by = "genotypes_ids",
  all = TRUE
)
fwrite(combined, file.path(OUTDIR, "STEP2_combined_numeric_phenotypes.csv"))

############################
# 7. Classify traits
############################
all_traits <- setdiff(names(combined), "genotypes_ids")
trait_classification <- data.table(trait = all_traits)
trait_classification[, trait_class := vapply(trait, automatic_trait_class, character(1))]

for (i in seq_len(nrow(MANUAL_TRAIT_CLASSES))) {
  trait_i <- MANUAL_TRAIT_CLASSES$trait[i]
  class_i <- MANUAL_TRAIT_CLASSES$trait_class[i]
  trait_classification[tolower(trait) == tolower(trait_i), trait_class := class_i]
}

trait_classification[, trait_class := factor(trait_class, levels = CLASS_LEVELS)]
trait_classification[, trait_label := pretty_trait_name(trait)]
trait_classification[, n_observed := vapply(
  trait,
  function(tr) sum(is.finite(combined[[tr]])),
  integer(1)
)]
trait_classification[, n_unique := vapply(
  trait,
  function(tr) uniqueN(combined[[tr]][is.finite(combined[[tr]])]),
  integer(1)
)]
setorder(trait_classification, trait_class, trait)

fwrite(
  trait_classification,
  file.path(OUTDIR, "TableS2_trait_classification.csv")
)

if (any(trait_classification$trait_class == "Other")) {
  warning("Some traits remain classified as Other. Inspect TableS2_trait_classification.csv.")
}

############################
# 8. Pairwise Spearman correlations
############################
eligible_traits <- trait_classification[
  n_observed >= MIN_PAIRWISE_N & n_unique >= 2,
  trait
]

cor_results <- list()
index <- 0L
for (i in seq_len(length(eligible_traits) - 1L)) {
  for (j in (i + 1L):length(eligible_traits)) {
    tr1 <- eligible_traits[i]
    tr2 <- eligible_traits[j]
    z <- safe_cor_test(combined[[tr1]], combined[[tr2]])
    index <- index + 1L
    cor_results[[index]] <- data.table(
      trait_1 = tr1,
      trait_2 = tr2,
      n_pairwise = z$n,
      rho = z$rho,
      p_value = z$p
    )
  }
}

cor_table <- rbindlist(cor_results, fill = TRUE)
cor_table[, q_value_BH := p.adjust(p_value, method = "BH")]
cor_table[, significant_FDR05 := !is.na(q_value_BH) & q_value_BH < 0.05]
cor_table[, significance := fifelse(
  is.na(q_value_BH), "",
  fifelse(q_value_BH < 0.001, "***",
          fifelse(q_value_BH < 0.01, "**",
                  fifelse(q_value_BH < 0.05, "*", "")))
)]

class_lookup <- setNames(as.character(trait_classification$trait_class), trait_classification$trait)
label_lookup <- setNames(trait_classification$trait_label, trait_classification$trait)
cor_table[, class_1 := class_lookup[trait_1]]
cor_table[, class_2 := class_lookup[trait_2]]
cor_table[, label_1 := label_lookup[trait_1]]
cor_table[, label_2 := label_lookup[trait_2]]

fwrite(
  cor_table,
  file.path(OUTDIR, "TableS3_pairwise_Spearman_correlations.csv")
)

############################
# 9. Category-pair summaries
############################
canonical_pair <- function(a, b) {
  ia <- match(a, CLASS_LEVELS)
  ib <- match(b, CLASS_LEVELS)
  ifelse(ia <= ib, paste(a, b, sep = " -> "), paste(b, a, sep = " -> "))
}
cor_table[, category_pair := canonical_pair(class_1, class_2)]

category_summary <- cor_table[is.finite(rho), .(
  n_trait_pairs = .N,
  median_rho = median(rho),
  mean_rho = mean(rho),
  minimum_rho = min(rho),
  maximum_rho = max(rho),
  n_positive = sum(rho > 0),
  n_negative = sum(rho < 0),
  n_significant_FDR05 = sum(significant_FDR05),
  n_significant_positive = sum(significant_FDR05 & rho > 0),
  n_significant_negative = sum(significant_FDR05 & rho < 0)
), by = category_pair]

fwrite(
  category_summary,
  file.path(OUTDIR, "TableS4_category_pair_correlation_summary.csv")
)

############################
# 10. Focused biological questions
############################
question_definitions <- data.table(
  question_id = c("Q1", "Q2", "Q3", "Q4", "Q5"),
  biological_question = c(
    "Chemistry versus herbivores",
    "Herbivores versus damage/resistance",
    "Chemistry versus damage/resistance",
    "Damage/resistance versus fitness",
    "Among herbivore traits"
  ),
  class_a = c(
    "Chemistry", "Herbivores", "Chemistry", "Damage / resistance", "Herbivores"
  ),
  class_b = c(
    "Herbivores", "Damage / resistance", "Damage / resistance", "Fitness", "Herbivores"
  )
)

focused_pairs <- rbindlist(lapply(seq_len(nrow(question_definitions)), function(i) {
  qa <- question_definitions$class_a[i]
  qb <- question_definitions$class_b[i]
  if (qa == qb) {
    z <- cor_table[class_1 == qa & class_2 == qb]
  } else {
    z <- cor_table[
      (class_1 == qa & class_2 == qb) |
      (class_1 == qb & class_2 == qa)
    ]
  }
  if (nrow(z) == 0) return(data.table())
  z[, `:=`(
    question_id = question_definitions$question_id[i],
    biological_question = question_definitions$biological_question[i]
  )]
  z
}), fill = TRUE)

fwrite(
  focused_pairs,
  file.path(OUTDIR, "TableS5_focused_biological_correlations.csv")
)

focused_summary <- focused_pairs[is.finite(rho), .(
  n_trait_pairs = .N,
  median_rho = median(rho),
  mean_rho = mean(rho),
  n_significant_FDR05 = sum(significant_FDR05),
  n_significant_positive = sum(significant_FDR05 & rho > 0),
  n_significant_negative = sum(significant_FDR05 & rho < 0),
  strongest_positive_pair = {
    z <- .SD[which.max(rho)]
    paste0(z$label_1, " vs ", z$label_2, " (rho=", round(z$rho, 3), ")")
  },
  strongest_negative_pair = {
    z <- .SD[which.min(rho)]
    paste0(z$label_1, " vs ", z$label_2, " (rho=", round(z$rho, 3), ")")
  }
), by = .(question_id, biological_question)]

fwrite(
  focused_summary,
  file.path(OUTDIR, "TableS6_focused_biological_question_summary.csv")
)

############################
# 11. Complete correlation heatmap
############################
trait_order <- trait_classification[trait %in% eligible_traits, trait]

symmetric <- rbindlist(list(
  cor_table[, .(
    trait_x = trait_1,
    trait_y = trait_2,
    rho,
    q_value_BH,
    significance,
    n_pairwise
  )],
  cor_table[, .(
    trait_x = trait_2,
    trait_y = trait_1,
    rho,
    q_value_BH,
    significance,
    n_pairwise
  )],
  data.table(
    trait_x = trait_order,
    trait_y = trait_order,
    rho = 1,
    q_value_BH = 0,
    significance = "",
    n_pairwise = vapply(
      trait_order,
      function(tr) sum(is.finite(combined[[tr]])),
      integer(1)
    )
  )
))

symmetric[, x_index := match(trait_x, trait_order)]
symmetric[, y_index := match(trait_y, trait_order)]
heatmap_data <- symmetric[x_index >= y_index]
heatmap_data[, trait_x_factor := factor(
  trait_x,
  levels = trait_order,
  labels = pretty_trait_name(trait_order)
)]
heatmap_data[, trait_y_factor := factor(
  trait_y,
  levels = rev(trait_order),
  labels = rev(pretty_trait_name(trait_order))
)]

p_heatmap <- ggplot(
  heatmap_data,
  aes(x = trait_x_factor, y = trait_y_factor, fill = rho)
) +
  geom_tile(color = "white", linewidth = 0.20) +
  geom_text(
    data = heatmap_data[q_value_BH < 0.05 & trait_x != trait_y],
    aes(label = significance),
    size = 2.0,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    name = expression(rho)
  ) +
  coord_fixed() +
  labs(
    x = NULL,
    y = NULL,
    title = "Multivariate phenotypic architecture",
    subtitle = paste0(
      "Pairwise Spearman correlations among F2 phenotypes; ",
      "asterisks indicate Benjamini-Hochberg FDR < 0.05"
    )
  ) +
  theme_minimal(base_size = 9, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 55,
      hjust = 1,
      vjust = 1,
      size = 6.8,
      color = "black"
    ),
    axis.text.y = element_text(size = 6.8, color = "black"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey25"),
    legend.position = "right"
  )

heatmap_size <- max(10, 3.5 + 0.30 * length(trait_order))
save_plot_ragg(
  p_heatmap,
  "Figure2_multivariate_phenotypic_correlation_heatmap",
  width = heatmap_size,
  height = heatmap_size
)

############################
# 12. Focused heatmap function
############################
make_cross_category_heatmap <- function(category_x, category_y, filename_stem, title_text) {
  x_traits <- trait_classification[
    trait_class == category_x & trait %in% eligible_traits,
    trait
  ]
  y_traits <- trait_classification[
    trait_class == category_y & trait %in% eligible_traits,
    trait
  ]

  if (length(x_traits) == 0 || length(y_traits) == 0) {
    message("Skipping ", title_text, ": no eligible traits in one category.")
    return(invisible(NULL))
  }

  pair_lookup <- rbindlist(list(
    cor_table[, .(
      trait_x = trait_1,
      trait_y = trait_2,
      rho,
      q_value_BH,
      significance,
      n_pairwise
    )],
    cor_table[, .(
      trait_x = trait_2,
      trait_y = trait_1,
      rho,
      q_value_BH,
      significance,
      n_pairwise
    )]
  ))

  grid <- CJ(trait_x = x_traits, trait_y = y_traits, unique = TRUE)
  if (category_x == category_y) {
    grid <- grid[match(trait_x, x_traits) < match(trait_y, y_traits)]
  }

  plot_dt <- merge(grid, pair_lookup, by = c("trait_x", "trait_y"), all.x = TRUE)
  plot_dt[, trait_x_factor := factor(
    trait_x,
    levels = x_traits,
    labels = pretty_trait_name(x_traits)
  )]
  plot_dt[, trait_y_factor := factor(
    trait_y,
    levels = rev(y_traits),
    labels = rev(pretty_trait_name(y_traits))
  )]

  p <- ggplot(plot_dt, aes(x = trait_x_factor, y = trait_y_factor, fill = rho)) +
    geom_tile(color = "white", linewidth = 0.30) +
    geom_text(
      data = plot_dt[!is.na(q_value_BH) & q_value_BH < 0.05],
      aes(label = significance),
      size = 2.4,
      color = "black"
    ) +
    scale_fill_gradient2(
      low = "#3B4CC0",
      mid = "white",
      high = "#B40426",
      midpoint = 0,
      limits = c(-1, 1),
      name = expression(rho),
      na.value = "grey92"
    ) +
    labs(
      x = category_x,
      y = category_y,
      title = title_text,
      subtitle = "Spearman correlations; asterisks indicate FDR < 0.05"
    ) +
    theme_minimal(base_size = 10, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 55, hjust = 1, size = 8, color = "black"),
      axis.text.y = element_text(size = 8, color = "black"),
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey30")
    )

  width <- max(6.5, 2.5 + 0.45 * length(x_traits))
  height <- max(5.5, 2.5 + 0.38 * length(y_traits))
  save_plot_ragg(p, filename_stem, width, height)
}

make_cross_category_heatmap(
  "Chemistry", "Herbivores",
  "FigureS2_chemistry_vs_herbivores",
  "Chemistry and herbivore abundance"
)
make_cross_category_heatmap(
  "Herbivores", "Damage / resistance",
  "FigureS3_herbivores_vs_damage_resistance",
  "Herbivore abundance and plant damage/resistance"
)
make_cross_category_heatmap(
  "Chemistry", "Damage / resistance",
  "FigureS4_chemistry_vs_damage_resistance",
  "Chemistry and plant damage/resistance"
)
make_cross_category_heatmap(
  "Damage / resistance", "Fitness",
  "FigureS5_damage_resistance_vs_fitness",
  "Damage/resistance and plant fitness"
)
make_cross_category_heatmap(
  "Herbivores", "Herbivores",
  "FigureS6_among_herbivore_traits",
  "Covariation among herbivore taxa, stages, and times"
)

############################
# 13. Strongest associations and session information
############################
strongest_correlations <- cor_table[is.finite(rho)][order(-abs(rho))]
strongest_correlations <- strongest_correlations[1:min(.N, 50)]
fwrite(
  strongest_correlations,
  file.path(OUTDIR, "TableS7_strongest_absolute_correlations.csv")
)

capture.output(sessionInfo(), file = file.path(OUTDIR, "STEP2_sessionInfo.txt"))

cat("\n############################################################\n")
cat("STEP 2 MULTIVARIATE PHENOTYPIC ARCHITECTURE FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("Eligible traits:", length(eligible_traits), "\n")
cat("Pairwise correlations:", nrow(cor_table), "\n")
cat("FDR-significant correlations:", sum(cor_table$significant_FDR05, na.rm = TRUE), "\n")
cat("Traits classified as Other:", sum(trait_classification$trait_class == "Other"), "\n")
cat("IMPORTANT: alt1-alt5 were classified as Growth.\n")
cat("Inspect TableS2_trait_classification.csv before biological interpretation.\n")
cat("############################################################\n")
