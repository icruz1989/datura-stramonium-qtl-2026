############################################################
# STEP 8: FITNESS ENDPOINTS
# Survival, seed production among survivors, and integrated
# observed reproductive success
#
# Datura stramonium F2 QTL study
#
# IMPORTANT INTERPRETIVE FRAMEWORK
# --------------------------------
# These are phenotypic association models, not causal models.
# They should not be described as formal tests of tolerance.
#
# Resistance = reduction of herbivore damage/attack.
# Tolerance  = maintenance of fitness across damage levels,
#              ideally tested with replicated genotypes/families
#              and experimentally or naturally varying damage.
#
# This pipeline separates:
# 1. Survival probability (binomial model)
# 2. Seed production among surviving plants
# 3. Integrated observed reproductive success, with dead plants
#    assigned zero seeds and surviving plants retaining their
#    observed seed production
#
# Predictors are five standardized domain scores:
# Growth, Chemistry, Herbivores, Damage, Resistance.
# Each score is the row mean of its standardized component traits.
# This avoids fitting dozens of strongly correlated repeated traits
# in the same model.
#
# Expected working directory:
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
#
# Expected input files:
# Sharedtoppeaks/phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv
# Sharedtoppeaks/phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv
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
  "MASS"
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

PLANT_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv"
)

HERBIVORE_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "Fitness_endpoints_STEP8"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

############################
# 2. USER-EDITABLE SETTINGS
############################

# Leave as NA for automatic detection. If the script detects the
# wrong variables, write their exact column names here.
SURVIVAL_TRAIT <- NA_character_
SEED_TRAIT <- NA_character_

# Minimum proportion of a domain's component traits that an individual
# must have observed to receive a domain score.
MIN_DOMAIN_OBSERVED_FRACTION <- 0.50

# Traits matching these patterns are not used to construct domain
# scores by default. This avoids double weighting summary variables
# such as AUCs and PCs alongside their underlying repeated measures.
# Delete patterns from this vector if you prefer to include them.
EXCLUDE_FROM_DOMAIN_SCORE_PATTERNS <- c(
  "auc",
  "(^|[_.])pc[0-9]+($|[_.])",
  "ratio"
)

# Exact trait names that should be excluded from all domain scores.
MANUAL_EXCLUDE_TRAITS <- character()

# Manual domain corrections. Add exact names if automatic assignment
# is wrong. alt1-alt5 are explicitly treated as Growth/height.
MANUAL_TRAIT_DOMAINS <- data.table(
  trait = c("alt1", "alt2", "alt3", "alt4", "alt5"),
  domain = rep("Growth", 5)
)

# Optional orientation multipliers for domain-score construction.
# +1 means increasing trait values increase the domain score.
# -1 reverses a trait before averaging.
# Default for unlisted traits is +1.
# Example:
# MANUAL_TRAIT_DIRECTIONS <- data.table(
#   trait = c("some_reverse_coded_trait"),
#   direction_multiplier = c(-1)
# )
MANUAL_TRAIT_DIRECTIONS <- data.table(
  trait = character(),
  direction_multiplier = numeric()
)

# Count-model overdispersion threshold. Poisson models with dispersion
# above this value are replaced with negative-binomial models.
OVERDISPERSION_THRESHOLD <- 1.50

# Minimum observations recommended for fitting a model.
MIN_MODEL_N <- 30

# Prediction grid used in effect plots, expressed in SD units.
PREDICTOR_GRID <- seq(-2, 2, length.out = 101)

DOMAIN_LEVELS <- c(
  "Growth",
  "Chemistry",
  "Herbivores",
  "Damage",
  "Resistance"
)

DOMAIN_COLORS <- c(
  "Growth"      = "#1B9E77",
  "Chemistry"   = "#D95F02",
  "Herbivores"  = "#7570B3",
  "Damage"      = "#E7298A",
  "Resistance"  = "#00A087"
)

############################
# 3. Helper functions
############################

trim_char <- function(x) {
  trimws(as.character(x))
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

pretty_trait <- function(x) {
  x <- gsub("__herbivore$", " [herbivore file]", x)
  x <- gsub("__plant$", " [plant file]", x)
  x <- gsub("_", " ", x)
  x <- gsub("\\.", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

is_count_like <- function(x, tolerance = 1e-8) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(FALSE)

  all(x >= 0) &&
    all(abs(x - round(x)) < tolerance) &&
    max(x, na.rm = TRUE) > 1
}

coerce_numeric_phenotypes <- function(dt, dataset_name) {
  setnames(dt, names(dt)[1], "genotypes_ids")
  dt[, genotypes_ids := trim_char(genotypes_ids)]

  report <- list()

  for (nm in setdiff(names(dt), "genotypes_ids")) {
    original_class <- paste(class(dt[[nm]]), collapse = ";")

    if (is.logical(dt[[nm]])) {
      dt[, (nm) := as.numeric(get(nm))]
      action <- "logical_to_numeric"
    } else if (is.numeric(dt[[nm]])) {
      action <- "already_numeric"
    } else {
      raw <- trim_char(dt[[nm]])
      raw[raw == ""] <- NA_character_
      num <- suppressWarnings(as.numeric(raw))

      n_raw <- sum(!is.na(raw))
      n_num <- sum(!is.na(num) & !is.na(raw))
      rate <- if (n_raw > 0) n_num / n_raw else 0

      if (rate >= 0.95) {
        dt[, (nm) := num]
        action <- sprintf("converted_to_numeric_%.1f%%", 100 * rate)
      } else {
        action <- sprintf("retained_non_numeric_%.1f%%", 100 * rate)
      }
    }

    report[[length(report) + 1L]] <- data.table(
      dataset = dataset_name,
      trait = nm,
      original_class = original_class,
      final_class = paste(class(dt[[nm]]), collapse = ";"),
      action = action
    )
  }

  list(
    data = dt,
    report = rbindlist(report, fill = TRUE)
  )
}

same_overlapping_trait <- function(plant_dt, herb_dt, trait_name) {
  a <- plant_dt[, .(
    genotypes_ids,
    plant_value = get(trait_name)
  )]

  b <- herb_dt[, .(
    genotypes_ids,
    herbivore_value = get(trait_name)
  )]

  m <- merge(a, b, by = "genotypes_ids", all = FALSE)

  if (
    !is.numeric(m$plant_value) ||
    !is.numeric(m$herbivore_value)
  ) {
    return(FALSE)
  }

  keep <- is.finite(m$plant_value) & is.finite(m$herbivore_value)

  if (!any(keep)) return(TRUE)

  isTRUE(all.equal(
    m$plant_value[keep],
    m$herbivore_value[keep],
    tolerance = 1e-10,
    check.attributes = FALSE
  ))
}

classify_trait_domain <- function(trait) {
  x <- tolower(trim_char(trait))

  if (
    grepl("^alt[1-5]$", x) ||
    grepl(
      "altura|height|growth|diam|size|biomass|rgr|leaf|leaves|branch|shoot|root|veget",
      x
    )
  ) {
    return("Growth")
  }

  if (
    grepl("resist|resistance_auc|res_auc", x) ||
    grepl("^r[1-9][0-9]*$", x)
  ) {
    return("Resistance")
  }

  if (
    grepl("damage|damage_auc|dam_auc", x) ||
    grepl("^dam[1-9][0-9]*$", x)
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

  if (grepl(
    "alkaloid|atrop|scopol|hyoscy|tropane|chem|metabol|alk[1-9]",
    x
  )) {
    return("Chemistry")
  }

  if (grepl(
    "seed|surviv|fitness|reprod|fruit|fecund|viab",
    x
  )) {
    return("Fitness endpoint")
  }

  return("Other")
}

find_target_trait <- function(
  all_names,
  manual_name,
  target = c("survival", "seed")
) {
  target <- match.arg(target)

  if (
    length(manual_name) == 1L &&
    !is.na(manual_name) &&
    nzchar(manual_name)
  ) {
    if (!manual_name %in% all_names) {
      stop(
        "The manually specified ", target,
        " trait was not found: ", manual_name
      )
    }
    return(manual_name)
  }

  lower_names <- tolower(all_names)

  if (target == "survival") {
    exact_priority <- c(
      "survival",
      "surv",
      "alive",
      "survived",
      "supervivencia"
    )

    exact_hit <- all_names[
      match(exact_priority, lower_names, nomatch = 0L)
    ]
    exact_hit <- exact_hit[nzchar(exact_hit)]

    if (length(exact_hit) > 0L) return(exact_hit[1])

    candidates <- all_names[
      grepl("surviv|alive|superviv", lower_names)
    ]
  } else {
    exact_priority <- c(
      "seeds",
      "seed",
      "seed_number",
      "nseeds",
      "n_seed",
      "semillas"
    )

    exact_hit <- all_names[
      match(exact_priority, lower_names, nomatch = 0L)
    ]
    exact_hit <- exact_hit[nzchar(exact_hit)]

    if (length(exact_hit) > 0L) return(exact_hit[1])

    candidates <- all_names[
      grepl("seed|semilla", lower_names)
    ]

    # Prefer raw-looking seed variables over transformed or standardized ones.
    if (length(candidates) > 1L) {
      raw_candidates <- candidates[
        !grepl(
          "log|transform|scaled|standard|_z$|\\.z$|pc",
          tolower(candidates)
        )
      ]
      if (length(raw_candidates) == 1L) return(raw_candidates)
      if (length(raw_candidates) > 1L) candidates <- raw_candidates
    }
  }

  if (length(candidates) == 0L) {
    stop(
      "No candidate ", target,
      " trait was detected. Specify it manually near the top of the script."
    )
  }

  if (length(candidates) > 1L) {
    stop(
      "Multiple candidate ", target,
      " traits were detected: ",
      paste(candidates, collapse = ", "),
      ". Specify the correct exact name near the top of the script."
    )
  }

  candidates[1]
}

recode_survival <- function(x) {
  original <- x

  if (is.logical(x)) {
    return(list(
      value = as.integer(x),
      coding = "logical FALSE/TRUE recoded to 0/1"
    ))
  }

  if (is.numeric(x)) {
    vals <- sort(unique(x[is.finite(x)]))

    if (all(vals %in% c(0, 1))) {
      return(list(
        value = as.integer(x),
        coding = "numeric 0/1 retained"
      ))
    }

    if (length(vals) == 2L) {
      out <- rep(NA_integer_, length(x))
      out[is.finite(x) & x == vals[1]] <- 0L
      out[is.finite(x) & x == vals[2]] <- 1L

      return(list(
        value = out,
        coding = paste0(
          "two numeric levels recoded: ",
          vals[1], "=0, ", vals[2], "=1"
        )
      ))
    }
  }

  z <- tolower(trim_char(original))
  out <- rep(NA_integer_, length(z))

  out[z %in% c(
    "1", "yes", "y", "alive", "survived", "survival",
    "si", "sí", "vivo", "sobrevivio", "sobrevivió"
  )] <- 1L

  out[z %in% c(
    "0", "no", "n", "dead", "died", "death",
    "muerto", "murio", "murió"
  )] <- 0L

  if (all(is.na(out) == is.na(original))) {
    return(list(
      value = out,
      coding = "character alive/dead labels recoded to 0/1"
    ))
  }

  stop(
    "Survival could not be unambiguously recoded to 0/1. Values were: ",
    paste(sort(unique(z)), collapse = ", ")
  )
}

safe_z <- function(x) {
  out <- rep(NA_real_, length(x))
  keep <- is.finite(x)

  if (sum(keep) < 2L) return(out)

  s <- sd(x[keep])
  if (!is.finite(s) || s == 0) return(out)

  out[keep] <- (x[keep] - mean(x[keep])) / s
  out
}

build_domain_score <- function(
  dt,
  traits,
  direction_lookup,
  min_fraction
) {
  traits <- traits[traits %in% names(dt)]

  if (length(traits) == 0L) {
    return(list(
      score = rep(NA_real_, nrow(dt)),
      component_table = data.table(),
      n_components = 0L
    ))
  }

  component_list <- list()
  retained <- character()

  for (tr in traits) {
    x <- dt[[tr]]
    z <- safe_z(x)

    if (all(is.na(z))) next

    multiplier <- direction_lookup[[tr]]
    if (is.null(multiplier) || !is.finite(multiplier)) multiplier <- 1

    z <- z * multiplier
    component_list[[tr]] <- z
    retained <- c(retained, tr)
  }

  if (length(retained) == 0L) {
    return(list(
      score = rep(NA_real_, nrow(dt)),
      component_table = data.table(),
      n_components = 0L
    ))
  }

  mat <- do.call(cbind, component_list)
  colnames(mat) <- retained

  n_obs <- rowSums(is.finite(mat))
  required_n <- max(1L, ceiling(length(retained) * min_fraction))

  raw_score <- rowMeans(mat, na.rm = TRUE)
  raw_score[n_obs < required_n] <- NA_real_
  raw_score[!is.finite(raw_score)] <- NA_real_

  standardized_score <- safe_z(raw_score)

  component_table <- data.table(
    trait = retained,
    direction_multiplier = vapply(
      retained,
      function(tr) {
        z <- direction_lookup[[tr]]
        if (is.null(z) || !is.finite(z)) 1 else z
      },
      numeric(1)
    ),
    n_observed = vapply(
      retained,
      function(tr) sum(is.finite(dt[[tr]])),
      integer(1)
    )
  )

  list(
    score = standardized_score,
    raw_score = raw_score,
    n_observed_components = n_obs,
    required_components = required_n,
    component_table = component_table,
    n_components = length(retained)
  )
}

make_formula <- function(outcome, predictors) {
  as.formula(
    paste(
      outcome,
      "~",
      paste(predictors, collapse = " + ")
    )
  )
}

fit_count_or_linear <- function(
  data,
  outcome,
  predictors,
  model_label
) {
  needed <- c(outcome, predictors)
  d <- data[
    complete.cases(data[, ..needed])
  ]

  if (nrow(d) < MIN_MODEL_N) {
    stop(
      model_label,
      " has fewer than ", MIN_MODEL_N,
      " complete observations (n=", nrow(d), ")."
    )
  }

  y <- d[[outcome]]
  formula_obj <- make_formula(outcome, predictors)

  if (is_count_like(y)) {
    poisson_model <- glm(
      formula_obj,
      data = d,
      family = poisson(link = "log")
    )

    dispersion <- sum(
      residuals(poisson_model, type = "pearson")^2
    ) / poisson_model$df.residual

    if (
      is.finite(dispersion) &&
      dispersion > OVERDISPERSION_THRESHOLD
    ) {
      model <- MASS::glm.nb(
        formula_obj,
        data = d,
        link = log
      )

      family_label <- "Negative binomial"
      effect_metric <- "Log incidence-rate effect"
      exponentiate <- TRUE
    } else {
      model <- poisson_model
      family_label <- "Poisson"
      effect_metric <- "Log incidence-rate effect"
      exponentiate <- TRUE
    }
  } else {
    z_name <- paste0(outcome, "_model_z")
    d[, (z_name) := safe_z(get(outcome))]

    formula_z <- make_formula(z_name, predictors)
    model <- lm(formula_z, data = d)

    dispersion <- NA_real_
    family_label <- "Gaussian; standardized outcome"
    effect_metric <- "Standardized linear effect"
    exponentiate <- FALSE
  }

  list(
    model = model,
    data = d,
    family_label = family_label,
    effect_metric = effect_metric,
    exponentiate = exponentiate,
    dispersion = dispersion,
    outcome_original = outcome,
    model_label = model_label
  )
}

tidy_model <- function(
  model_object,
  outcome_label,
  model_scope,
  family_label,
  effect_metric,
  exponentiate
) {
  sm <- summary(model_object)
  co <- as.data.table(sm$coefficients, keep.rownames = "term")

  setnames(
    co,
    names(co)[2:5],
    c("estimate", "std_error", "statistic", "p_value")
  )

  co[, conf_low := estimate - 1.96 * std_error]
  co[, conf_high := estimate + 1.96 * std_error]

  if (exponentiate) {
    co[, transformed_estimate := exp(estimate)]
    co[, transformed_low := exp(conf_low)]
    co[, transformed_high := exp(conf_high)]
    transformed_metric <- if (
      grepl("binomial", tolower(family_label))
    ) {
      "Odds ratio"
    } else {
      "Incidence-rate ratio"
    }
  } else {
    co[, transformed_estimate := estimate]
    co[, transformed_low := conf_low]
    co[, transformed_high := conf_high]
    transformed_metric <- effect_metric
  }

  co[, outcome := outcome_label]
  co[, model_scope := model_scope]
  co[, family := family_label]
  co[, effect_metric := effect_metric]
  co[, transformed_metric := transformed_metric]

  co[]
}

model_fit_summary <- function(
  model,
  outcome,
  scope,
  family,
  n,
  n_events = NA_integer_,
  dispersion = NA_real_
) {
  null_loglik <- NA_real_
  full_loglik <- suppressWarnings(as.numeric(logLik(model)))
  mcfadden <- NA_real_
  deviance_explained <- NA_real_
  adjusted_r2 <- NA_real_

  if (inherits(model, "glm") || inherits(model, "negbin")) {
    if (
      !is.null(model$null.deviance) &&
      is.finite(model$null.deviance) &&
      model$null.deviance > 0
    ) {
      deviance_explained <- 100 * (
        1 - model$deviance / model$null.deviance
      )
    }

    null_model <- tryCatch(
      update(model, . ~ 1),
      error = function(e) NULL
    )

    if (!is.null(null_model)) {
      null_loglik <- suppressWarnings(
        as.numeric(logLik(null_model))
      )

      if (
        is.finite(full_loglik) &&
        is.finite(null_loglik) &&
        null_loglik != 0
      ) {
        mcfadden <- 1 - full_loglik / null_loglik
      }
    }
  }

  if (inherits(model, "lm")) {
    adjusted_r2 <- summary(model)$adj.r.squared
  }

  data.table(
    outcome = outcome,
    model_scope = scope,
    family = family,
    n = n,
    n_events = n_events,
    AIC = AIC(model),
    logLik = full_loglik,
    McFadden_R2 = mcfadden,
    deviance_explained_percent = deviance_explained,
    adjusted_R2 = adjusted_r2,
    dispersion = dispersion
  )
}

calculate_vif <- function(data, predictors) {
  out <- list()

  for (pred in predictors) {
    others <- setdiff(predictors, pred)

    if (length(others) == 0L) {
      vif <- 1
      r2 <- 0
      n <- sum(is.finite(data[[pred]]))
    } else {
      needed <- c(pred, others)
      d <- data[complete.cases(data[, ..needed])]
      n <- nrow(d)

      if (n < length(others) + 3L) {
        vif <- NA_real_
        r2 <- NA_real_
      } else {
        model <- lm(
          make_formula(pred, others),
          data = d
        )
        r2 <- summary(model)$r.squared
        vif <- if (
          is.finite(r2) && r2 < 1
        ) {
          1 / (1 - r2)
        } else {
          Inf
        }
      }
    }

    out[[length(out) + 1L]] <- data.table(
      predictor = pred,
      n = n,
      R2_from_other_predictors = r2,
      VIF = vif
    )
  }

  rbindlist(out)
}

predict_with_ci <- function(
  model,
  newdata,
  family_label
) {
  if (inherits(model, "lm")) {
    p <- predict(
      model,
      newdata = newdata,
      se.fit = TRUE
    )

    newdata[, predicted := as.numeric(p$fit)]
    newdata[, conf_low := predicted - 1.96 * p$se.fit]
    newdata[, conf_high := predicted + 1.96 * p$se.fit]
  } else {
    p <- predict(
      model,
      newdata = newdata,
      type = "link",
      se.fit = TRUE
    )

    link <- as.numeric(p$fit)
    low_link <- link - 1.96 * p$se.fit
    high_link <- link + 1.96 * p$se.fit

    if (grepl("binomial", tolower(family_label))) {
      inv <- plogis
    } else {
      inv <- exp
    }

    newdata[, predicted := inv(link)]
    newdata[, conf_low := inv(low_link)]
    newdata[, conf_high := inv(high_link)]
  }

  newdata[]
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
    paste0(filename_stem, ".tiff")
  )
  png_file <- file.path(
    OUTDIR,
    paste0(filename_stem, ".png")
  )
  svg_file <- file.path(
    OUTDIR,
    paste0(filename_stem, ".svg")
  )
  pdf_file <- file.path(
    OUTDIR,
    paste0(filename_stem, ".pdf")
  )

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

  grDevices::svg(
    filename = svg_file,
    width = width,
    height = height,
    bg = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  # Render PDF through a short temporary path to reduce macOS
  # PDF_endpage failures on long/synchronised paths.
  tmp_pdf <- tempfile(pattern = "step8_", fileext = ".pdf")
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
    file.copy(tmp_pdf, pdf_file, overwrite = TRUE)
  }

  if (file.exists(tmp_pdf)) unlink(tmp_pdf)
}

############################
# 4. Check and read inputs
############################

input_check <- data.table(
  dataset = c("plant", "herbivore"),
  path = c(PLANT_FILE, HERBIVORE_FILE),
  exists = file.exists(c(PLANT_FILE, HERBIVORE_FILE))
)

input_check[, size_bytes := fifelse(
  exists,
  file.info(path)$size,
  NA_real_
)]

fwrite(
  input_check,
  file.path(OUTDIR, "STEP8_input_file_check.csv")
)

if (any(!input_check$exists) || any(input_check$size_bytes <= 0)) {
  print(input_check)
  stop(
    "One or both phenotype files are missing or empty. ",
    "Run the script from the directory containing Sharedtoppeaks/."
  )
}

plant_raw <- fread(
  PLANT_FILE,
  na.strings = c("", "NA", "NaN", ".")
)

herb_raw <- fread(
  HERBIVORE_FILE,
  na.strings = c("", "NA", "NaN", ".")
)

plant_result <- coerce_numeric_phenotypes(
  copy(plant_raw),
  "plant"
)

herb_result <- coerce_numeric_phenotypes(
  copy(herb_raw),
  "herbivore"
)

plant <- plant_result$data
herb <- herb_result$data

fwrite(
  rbindlist(
    list(
      plant_result$report,
      herb_result$report
    ),
    fill = TRUE
  ),
  file.path(OUTDIR, "STEP8_column_conversion_report.csv")
)

############################
# 5. ID checks and overlap resolution
############################

duplicate_ids <- rbindlist(list(
  plant[
    duplicated(genotypes_ids) |
      duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "plant", genotypes_ids)
  ],
  herb[
    duplicated(genotypes_ids) |
      duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "herbivore", genotypes_ids)
  ]
))

fwrite(
  duplicate_ids,
  file.path(OUTDIR, "STEP8_duplicate_IDs.csv")
)

if (nrow(duplicate_ids) > 0L) {
  stop(
    "Duplicated genotype IDs were detected. ",
    "See STEP8_duplicate_IDs.csv."
  )
}

plant_traits <- setdiff(names(plant), "genotypes_ids")
herb_traits <- setdiff(names(herb), "genotypes_ids")
overlap_traits <- intersect(plant_traits, herb_traits)

overlap_report <- data.table(
  trait = character(),
  identical_values = logical(),
  action = character()
)

for (tr in overlap_traits) {
  identical_values <- same_overlapping_trait(
    plant,
    herb,
    tr
  )

  if (identical_values) {
    herb[, (tr) := NULL]

    overlap_report <- rbind(
      overlap_report,
      data.table(
        trait = tr,
        identical_values = TRUE,
        action = "kept_plant_copy"
      )
    )
  } else {
    new_name <- paste0(tr, "__herbivore")
    setnames(herb, tr, new_name)

    overlap_report <- rbind(
      overlap_report,
      data.table(
        trait = tr,
        identical_values = FALSE,
        action = paste0(
          "renamed_herbivore_copy_to_",
          new_name
        )
      )
    )
  }
}

fwrite(
  overlap_report,
  file.path(OUTDIR, "STEP8_overlapping_trait_resolution.csv")
)

combined <- merge(
  plant,
  herb,
  by = "genotypes_ids",
  all = TRUE
)

############################
# 6. Detect fitness endpoints
############################

numeric_traits <- setdiff(
  names(combined)[
    vapply(combined, is.numeric, logical(1))
  ],
  "genotypes_ids"
)

survival_trait <- find_target_trait(
  numeric_traits,
  SURVIVAL_TRAIT,
  target = "survival"
)

seed_trait <- find_target_trait(
  numeric_traits,
  SEED_TRAIT,
  target = "seed"
)

survival_recode <- recode_survival(
  combined[[survival_trait]]
)

combined[, survival_binary := survival_recode$value]
combined[, seed_observed := safe_numeric(get(seed_trait))]

if (any(
  combined$seed_observed < 0,
  na.rm = TRUE
)) {
  warning(
    "The selected seed phenotype contains negative values. ",
    "It is likely transformed/standardized and will be modeled as Gaussian."
  )
}

# Integrated reproductive success:
# dead plants = 0 seeds;
# survivors retain observed seeds;
# survivors with missing seed values remain missing.
combined[, seed_integrated := fifelse(
  survival_binary == 0,
  0,
  seed_observed
)]

fitness_detection <- data.table(
  endpoint = c("survival", "seed production"),
  detected_trait = c(survival_trait, seed_trait),
  coding_or_scale = c(
    survival_recode$coding,
    if (is_count_like(combined$seed_observed)) {
      "non-negative integer count"
    } else {
      "continuous or transformed analytical phenotype"
    }
  )
)

fwrite(
  fitness_detection,
  file.path(OUTDIR, "TableS1_detected_fitness_endpoints.csv")
)

############################
# 7. Trait-domain annotation
############################

all_predictor_traits <- setdiff(
  numeric_traits,
  c(survival_trait, seed_trait)
)

trait_annotation <- data.table(
  trait = all_predictor_traits
)

trait_annotation[
  ,
  domain := vapply(
    trait,
    classify_trait_domain,
    character(1)
  )
]

if (nrow(MANUAL_TRAIT_DOMAINS) > 0L) {
  for (i in seq_len(nrow(MANUAL_TRAIT_DOMAINS))) {
    tr <- MANUAL_TRAIT_DOMAINS$trait[i]
    dm <- MANUAL_TRAIT_DOMAINS$domain[i]

    trait_annotation[
      tolower(trait) == tolower(tr),
      domain := dm
    ]
  }
}

trait_annotation[, manually_excluded := trait %in% MANUAL_EXCLUDE_TRAITS]

trait_annotation[
  ,
  excluded_by_pattern := vapply(
    trait,
    function(tr) {
      any(vapply(
        EXCLUDE_FROM_DOMAIN_SCORE_PATTERNS,
        function(pattern) {
          grepl(pattern, tolower(tr))
        },
        logical(1)
      ))
    },
    logical(1)
  )
]

trait_annotation[
  ,
  included_in_score :=
    domain %in% DOMAIN_LEVELS &
    !manually_excluded &
    !excluded_by_pattern
]

trait_annotation[
  ,
  n_observed := vapply(
    trait,
    function(tr) sum(is.finite(combined[[tr]])),
    integer(1)
  )
]

trait_annotation[
  ,
  n_unique := vapply(
    trait,
    function(tr) uniqueN(
      combined[[tr]][is.finite(combined[[tr]])]
    ),
    integer(1)
  )
]

fwrite(
  trait_annotation,
  file.path(OUTDIR, "TableS2_trait_domain_annotation.csv")
)

if (any(trait_annotation$domain == "Other")) {
  warning(
    "Some traits were classified as Other. Inspect ",
    "TableS2_trait_domain_annotation.csv before interpreting the models."
  )
}

############################
# 8. Build domain scores
############################

direction_lookup <- as.list(setNames(
  MANUAL_TRAIT_DIRECTIONS$direction_multiplier,
  MANUAL_TRAIT_DIRECTIONS$trait
))

domain_score_table <- combined[, .(genotypes_ids)]
domain_component_tables <- list()
domain_diagnostics <- list()

for (domain_i in DOMAIN_LEVELS) {
  traits_i <- trait_annotation[
    domain == domain_i &
      included_in_score == TRUE,
    trait
  ]

  result <- build_domain_score(
    dt = combined,
    traits = traits_i,
    direction_lookup = direction_lookup,
    min_fraction = MIN_DOMAIN_OBSERVED_FRACTION
  )

  score_name <- paste0(
    tolower(domain_i),
    "_score"
  )

  obs_name <- paste0(
    tolower(domain_i),
    "_n_components_observed"
  )

  domain_score_table[, (score_name) := result$score]

  if (!is.null(result$n_observed_components)) {
    domain_score_table[
      ,
      (obs_name) := result$n_observed_components
    ]
  } else {
    domain_score_table[, (obs_name) := NA_integer_]
  }

  if (nrow(result$component_table) > 0L) {
    result$component_table[, domain := domain_i]
    result$component_table[, score_name := score_name]
    result$component_table[
      ,
      minimum_components_required := result$required_components
    ]

    domain_component_tables[[domain_i]] <- result$component_table
  }

  domain_diagnostics[[domain_i]] <- data.table(
    domain = domain_i,
    score_name = score_name,
    n_component_traits = result$n_components,
    minimum_components_required = if (
      is.null(result$required_components)
    ) {
      NA_integer_
    } else {
      result$required_components
    },
    n_individuals_with_score = sum(
      is.finite(result$score)
    )
  )
}

component_table <- rbindlist(
  domain_component_tables,
  fill = TRUE
)

domain_score_diagnostics <- rbindlist(
  domain_diagnostics,
  fill = TRUE
)

fwrite(
  component_table,
  file.path(OUTDIR, "TableS3_domain_score_components.csv")
)

fwrite(
  domain_score_diagnostics,
  file.path(OUTDIR, "TableS4_domain_score_diagnostics.csv")
)

fwrite(
  domain_score_table,
  file.path(OUTDIR, "TableS5_individual_domain_scores.csv")
)

analysis_dt <- merge(
  combined[, .(
    genotypes_ids,
    survival_binary,
    seed_observed,
    seed_integrated
  )],
  domain_score_table,
  by = "genotypes_ids",
  all.x = TRUE
)

candidate_predictors <- paste0(
  tolower(DOMAIN_LEVELS),
  "_score"
)

predictors <- candidate_predictors[
  vapply(
    candidate_predictors,
    function(p) {
      p %in% names(analysis_dt) &&
        sum(is.finite(analysis_dt[[p]])) >= MIN_MODEL_N &&
        uniqueN(
          analysis_dt[[p]][is.finite(analysis_dt[[p]])]
        ) >= 2L
    },
    logical(1)
  )
]

if (length(predictors) < 2L) {
  stop(
    "Fewer than two usable domain scores were constructed. ",
    "Inspect TableS2_trait_domain_annotation.csv and ",
    "TableS4_domain_score_diagnostics.csv."
  )
}

predictor_labels <- setNames(
  DOMAIN_LEVELS[
    match(
      predictors,
      paste0(tolower(DOMAIN_LEVELS), "_score")
    )
  ],
  predictors
)

############################
# 9. Descriptive fitness summaries
############################

fitness_summary <- data.table(
  statistic = c(
    "Total individuals",
    "Observed survival values",
    "Survivors",
    "Deaths",
    "Survival proportion",
    "Observed seed values",
    "Observed seed values among survivors",
    "Mean seeds among survivors",
    "Median seeds among survivors",
    "Zero-seed survivors",
    "Mean integrated observed reproductive success",
    "Median integrated observed reproductive success"
  ),
  value = c(
    nrow(analysis_dt),
    sum(!is.na(analysis_dt$survival_binary)),
    sum(analysis_dt$survival_binary == 1, na.rm = TRUE),
    sum(analysis_dt$survival_binary == 0, na.rm = TRUE),
    mean(analysis_dt$survival_binary, na.rm = TRUE),
    sum(is.finite(analysis_dt$seed_observed)),
    sum(
      analysis_dt$survival_binary == 1 &
        is.finite(analysis_dt$seed_observed),
      na.rm = TRUE
    ),
    mean(
      analysis_dt$seed_observed[
        analysis_dt$survival_binary == 1
      ],
      na.rm = TRUE
    ),
    median(
      analysis_dt$seed_observed[
        analysis_dt$survival_binary == 1
      ],
      na.rm = TRUE
    ),
    sum(
      analysis_dt$survival_binary == 1 &
        analysis_dt$seed_observed == 0,
      na.rm = TRUE
    ),
    mean(analysis_dt$seed_integrated, na.rm = TRUE),
    median(analysis_dt$seed_integrated, na.rm = TRUE)
  )
)

fwrite(
  fitness_summary,
  file.path(OUTDIR, "Table1_fitness_endpoint_summary.csv")
)

############################
# 10. Collinearity diagnostics
############################

vif_table <- calculate_vif(
  analysis_dt,
  predictors
)

vif_table[
  ,
  domain := predictor_labels[predictor]
]

fwrite(
  vif_table,
  file.path(OUTDIR, "TableS6_domain_score_VIF.csv")
)

score_cor <- cor(
  analysis_dt[, ..predictors],
  use = "pairwise.complete.obs",
  method = "spearman"
)

score_cor_long <- as.data.table(
  as.table(score_cor)
)
setnames(
  score_cor_long,
  c("predictor_1", "predictor_2", "rho")
)

score_cor_long[, domain_1 := predictor_labels[predictor_1]]
score_cor_long[, domain_2 := predictor_labels[predictor_2]]

fwrite(
  score_cor_long,
  file.path(OUTDIR, "TableS7_domain_score_correlations.csv")
)

############################
# 11. Survival model
############################

survival_needed <- c(
  "survival_binary",
  predictors
)

survival_data <- analysis_dt[
  complete.cases(analysis_dt[, ..survival_needed])
]

if (nrow(survival_data) < MIN_MODEL_N) {
  stop(
    "Survival model has fewer than ", MIN_MODEL_N,
    " complete observations."
  )
}

survival_model <- glm(
  make_formula(
    "survival_binary",
    predictors
  ),
  data = survival_data,
  family = binomial(link = "logit")
)

survival_separation_flag <- any(
  abs(coef(survival_model)) > 10,
  na.rm = TRUE
) || any(
  coef(summary(survival_model))[, 2] > 10,
  na.rm = TRUE
)

survival_coefficients <- tidy_model(
  model_object = survival_model,
  outcome_label = "Survival probability",
  model_scope = "Multivariable",
  family_label = "Binomial logistic",
  effect_metric = "Log-odds effect",
  exponentiate = TRUE
)

survival_fit <- model_fit_summary(
  model = survival_model,
  outcome = "Survival probability",
  scope = "Multivariable",
  family = "Binomial logistic",
  n = nrow(survival_data),
  n_events = sum(survival_data$survival_binary == 1),
  dispersion = NA_real_
)

survival_fit[, possible_separation := survival_separation_flag]

############################
# 12. Conditional seed model among survivors
############################

seed_survivor_data <- analysis_dt[
  survival_binary == 1
]

conditional_seed_fit <- fit_count_or_linear(
  data = seed_survivor_data,
  outcome = "seed_observed",
  predictors = predictors,
  model_label = "Seed production among survivors"
)

conditional_seed_coefficients <- tidy_model(
  model_object = conditional_seed_fit$model,
  outcome_label = "Seeds among survivors",
  model_scope = "Multivariable",
  family_label = conditional_seed_fit$family_label,
  effect_metric = conditional_seed_fit$effect_metric,
  exponentiate = conditional_seed_fit$exponentiate
)

conditional_seed_model_fit <- model_fit_summary(
  model = conditional_seed_fit$model,
  outcome = "Seeds among survivors",
  scope = "Multivariable",
  family = conditional_seed_fit$family_label,
  n = nrow(conditional_seed_fit$data),
  n_events = NA_integer_,
  dispersion = conditional_seed_fit$dispersion
)

############################
# 13. Integrated observed reproductive success model
############################

integrated_seed_fit <- fit_count_or_linear(
  data = analysis_dt,
  outcome = "seed_integrated",
  predictors = predictors,
  model_label = "Integrated observed reproductive success"
)

integrated_seed_coefficients <- tidy_model(
  model_object = integrated_seed_fit$model,
  outcome_label = "Integrated reproductive success",
  model_scope = "Multivariable",
  family_label = integrated_seed_fit$family_label,
  effect_metric = integrated_seed_fit$effect_metric,
  exponentiate = integrated_seed_fit$exponentiate
)

integrated_seed_model_fit <- model_fit_summary(
  model = integrated_seed_fit$model,
  outcome = "Integrated reproductive success",
  scope = "Multivariable",
  family = integrated_seed_fit$family_label,
  n = nrow(integrated_seed_fit$data),
  n_events = NA_integer_,
  dispersion = integrated_seed_fit$dispersion
)

############################
# 14. Univariate models for comparison
############################

univariate_coefficients <- list()
univariate_fit <- list()

for (pred in predictors) {
  domain_label <- predictor_labels[[pred]]

  # Survival
  needed <- c("survival_binary", pred)
  d_surv <- analysis_dt[
    complete.cases(analysis_dt[, ..needed])
  ]

  if (nrow(d_surv) >= MIN_MODEL_N) {
    m <- glm(
      make_formula("survival_binary", pred),
      data = d_surv,
      family = binomial(link = "logit")
    )

    tmp <- tidy_model(
      m,
      outcome_label = "Survival probability",
      model_scope = paste0("Univariate: ", domain_label),
      family_label = "Binomial logistic",
      effect_metric = "Log-odds effect",
      exponentiate = TRUE
    )

    univariate_coefficients[[length(univariate_coefficients) + 1L]] <- tmp

    univariate_fit[[length(univariate_fit) + 1L]] <- model_fit_summary(
      m,
      outcome = "Survival probability",
      scope = paste0("Univariate: ", domain_label),
      family = "Binomial logistic",
      n = nrow(d_surv),
      n_events = sum(d_surv$survival_binary == 1)
    )
  }

  # Conditional seeds
  try({
    fit_i <- fit_count_or_linear(
      data = seed_survivor_data,
      outcome = "seed_observed",
      predictors = pred,
      model_label = paste0(
        "Univariate conditional seeds: ",
        domain_label
      )
    )

    tmp <- tidy_model(
      fit_i$model,
      outcome_label = "Seeds among survivors",
      model_scope = paste0("Univariate: ", domain_label),
      family_label = fit_i$family_label,
      effect_metric = fit_i$effect_metric,
      exponentiate = fit_i$exponentiate
    )

    univariate_coefficients[[length(univariate_coefficients) + 1L]] <- tmp

    univariate_fit[[length(univariate_fit) + 1L]] <- model_fit_summary(
      fit_i$model,
      outcome = "Seeds among survivors",
      scope = paste0("Univariate: ", domain_label),
      family = fit_i$family_label,
      n = nrow(fit_i$data),
      dispersion = fit_i$dispersion
    )
  }, silent = TRUE)

  # Integrated success
  try({
    fit_i <- fit_count_or_linear(
      data = analysis_dt,
      outcome = "seed_integrated",
      predictors = pred,
      model_label = paste0(
        "Univariate integrated success: ",
        domain_label
      )
    )

    tmp <- tidy_model(
      fit_i$model,
      outcome_label = "Integrated reproductive success",
      model_scope = paste0("Univariate: ", domain_label),
      family_label = fit_i$family_label,
      effect_metric = fit_i$effect_metric,
      exponentiate = fit_i$exponentiate
    )

    univariate_coefficients[[length(univariate_coefficients) + 1L]] <- tmp

    univariate_fit[[length(univariate_fit) + 1L]] <- model_fit_summary(
      fit_i$model,
      outcome = "Integrated reproductive success",
      scope = paste0("Univariate: ", domain_label),
      family = fit_i$family_label,
      n = nrow(fit_i$data),
      dispersion = fit_i$dispersion
    )
  }, silent = TRUE)
}

univariate_coefficients <- rbindlist(
  univariate_coefficients,
  fill = TRUE
)

univariate_fit <- rbindlist(
  univariate_fit,
  fill = TRUE
)

############################
# 15. Combine and export model tables
############################

full_coefficients <- rbindlist(list(
  survival_coefficients,
  conditional_seed_coefficients,
  integrated_seed_coefficients
), fill = TRUE)

all_coefficients <- rbindlist(list(
  full_coefficients,
  univariate_coefficients
), fill = TRUE)

all_coefficients[, domain := predictor_labels[term]]
all_coefficients[
  term == "(Intercept)",
  domain := "Intercept"
]

all_model_fit <- rbindlist(list(
  survival_fit,
  conditional_seed_model_fit,
  integrated_seed_model_fit,
  univariate_fit
), fill = TRUE)

fwrite(
  full_coefficients,
  file.path(OUTDIR, "Table2_multivariable_model_coefficients.csv")
)

fwrite(
  all_coefficients,
  file.path(OUTDIR, "TableS8_all_univariate_and_multivariable_coefficients.csv")
)

fwrite(
  all_model_fit,
  file.path(OUTDIR, "Table3_model_fit_statistics.csv")
)

############################
# 16. Predictions for effect plots
############################

make_prediction_grid <- function(
  model,
  predictors,
  outcome_label,
  family_label
) {
  out <- list()

  for (pred in predictors) {
    nd <- as.data.table(
      matrix(
        0,
        nrow = length(PREDICTOR_GRID),
        ncol = length(predictors)
      )
    )

    setnames(nd, predictors)
    nd[, (pred) := PREDICTOR_GRID]

    nd <- predict_with_ci(
      model,
      nd,
      family_label
    )

    nd[, focal_predictor := pred]
    nd[, focal_value := get(pred)]
    nd[, domain := predictor_labels[pred]]
    nd[, outcome := outcome_label]

    out[[length(out) + 1L]] <- nd
  }

  rbindlist(out, fill = TRUE)
}

survival_predictions <- make_prediction_grid(
  model = survival_model,
  predictors = predictors,
  outcome_label = "Survival probability",
  family_label = "Binomial logistic"
)

conditional_seed_predictions <- make_prediction_grid(
  model = conditional_seed_fit$model,
  predictors = predictors,
  outcome_label = "Seeds among survivors",
  family_label = conditional_seed_fit$family_label
)

integrated_seed_predictions <- make_prediction_grid(
  model = integrated_seed_fit$model,
  predictors = predictors,
  outcome_label = "Integrated reproductive success",
  family_label = integrated_seed_fit$family_label
)

all_predictions <- rbindlist(list(
  survival_predictions,
  conditional_seed_predictions,
  integrated_seed_predictions
), fill = TRUE)

fwrite(
  all_predictions,
  file.path(OUTDIR, "TableS9_model_prediction_curves.csv")
)

############################
# 17. Figure 8A: coefficient forest plot
############################

coef_plot_dt <- full_coefficients[
  term != "(Intercept)"
]

coef_plot_dt[, domain := predictor_labels[term]]
coef_plot_dt[, domain := factor(domain, levels = rev(DOMAIN_LEVELS))]
coef_plot_dt[, outcome := factor(
  outcome,
  levels = c(
    "Survival probability",
    "Seeds among survivors",
    "Integrated reproductive success"
  )
)]

p_coef <- ggplot(
  coef_plot_dt,
  aes(
    x = estimate,
    y = domain,
    color = domain
  )
) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "grey45"
  ) +
  geom_errorbarh(
    aes(
      xmin = conf_low,
      xmax = conf_high
    ),
    height = 0.18,
    linewidth = 0.65
  ) +
  geom_point(
    size = 3.6
  ) +
  facet_grid(
    outcome ~ .,
    scales = "free_x"
  ) +
  scale_color_manual(
    values = DOMAIN_COLORS,
    drop = FALSE
  ) +
  labs(
    x = "Model coefficient per 1-SD increase in domain score",
    y = NULL,
    title = "Associations of phenotype domains with fitness endpoints",
    subtitle = paste0(
      "Survival coefficients are on the log-odds scale; count outcomes are on the log-rate scale; ",
      "Gaussian seed outcomes are standardized linear effects"
    )
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey94",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 10
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30"
    ),
    legend.position = "none",
    axis.text.y = element_text(
      color = "black"
    )
  )

save_plot_multi(
  p_coef,
  "Figure8A_multivariable_fitness_coefficients",
  width = 9.5,
  height = 8.2
)

############################
# 18. Figure 8B: predicted survival
############################

p_survival <- ggplot(
  survival_predictions,
  aes(
    x = focal_value,
    y = predicted,
    color = domain,
    fill = domain
  )
) +
  geom_ribbon(
    aes(
      ymin = conf_low,
      ymax = conf_high
    ),
    alpha = 0.16,
    color = NA
  ) +
  geom_line(
    linewidth = 1.05
  ) +
  facet_wrap(
    ~ domain,
    ncol = 3
  ) +
  scale_color_manual(values = DOMAIN_COLORS) +
  scale_fill_manual(values = DOMAIN_COLORS) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = percent_format(accuracy = 1)
  ) +
  labs(
    x = "Domain score (SD units)",
    y = "Predicted probability of survival",
    title = "Predicted survival across phenotype-domain scores",
    subtitle = "Other domain scores are held at their population means"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey94",
      color = NA
    ),
    strip.text = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30"
    ),
    legend.position = "none"
  )

save_plot_multi(
  p_survival,
  "Figure8B_predicted_survival",
  width = 10,
  height = 6.8
)

############################
# 19. Figure 8C: conditional seed production
############################

conditional_y_label <- if (
  conditional_seed_fit$exponentiate
) {
  "Predicted seeds among survivors"
} else {
  "Predicted standardized seed production among survivors"
}

p_conditional_seed <- ggplot(
  conditional_seed_predictions,
  aes(
    x = focal_value,
    y = predicted,
    color = domain,
    fill = domain
  )
) +
  geom_ribbon(
    aes(
      ymin = conf_low,
      ymax = conf_high
    ),
    alpha = 0.16,
    color = NA
  ) +
  geom_line(
    linewidth = 1.05
  ) +
  facet_wrap(
    ~ domain,
    ncol = 3,
    scales = "free_y"
  ) +
  scale_color_manual(values = DOMAIN_COLORS) +
  scale_fill_manual(values = DOMAIN_COLORS) +
  labs(
    x = "Domain score (SD units)",
    y = conditional_y_label,
    title = "Conditional seed production among surviving plants",
    subtitle = "Other domain scores are held at their population means"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey94",
      color = NA
    ),
    strip.text = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30"
    ),
    legend.position = "none"
  )

save_plot_multi(
  p_conditional_seed,
  "Figure8C_predicted_seeds_among_survivors",
  width = 10,
  height = 6.8
)

############################
# 20. Figure 8D: integrated observed reproductive success
############################

integrated_y_label <- if (
  integrated_seed_fit$exponentiate
) {
  "Predicted integrated observed reproductive success"
} else {
  "Predicted standardized integrated reproductive success"
}

p_integrated <- ggplot(
  integrated_seed_predictions,
  aes(
    x = focal_value,
    y = predicted,
    color = domain,
    fill = domain
  )
) +
  geom_ribbon(
    aes(
      ymin = conf_low,
      ymax = conf_high
    ),
    alpha = 0.16,
    color = NA
  ) +
  geom_line(
    linewidth = 1.05
  ) +
  facet_wrap(
    ~ domain,
    ncol = 3,
    scales = "free_y"
  ) +
  scale_color_manual(values = DOMAIN_COLORS) +
  scale_fill_manual(values = DOMAIN_COLORS) +
  labs(
    x = "Domain score (SD units)",
    y = integrated_y_label,
    title = "Integrated observed reproductive success",
    subtitle = paste0(
      "Plants that died were assigned zero seeds; surviving plants retained observed seed production"
    )
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    strip.background = element_rect(
      fill = "grey94",
      color = NA
    ),
    strip.text = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30"
    ),
    legend.position = "none"
  )

save_plot_multi(
  p_integrated,
  "Figure8D_predicted_integrated_reproductive_success",
  width = 10,
  height = 6.8
)

############################
# 21. Figure 8E: domain-score correlation matrix
############################

score_cor_plot <- copy(score_cor_long)
score_cor_plot[
  ,
  domain_1 := factor(
    domain_1,
    levels = DOMAIN_LEVELS
  )
]
score_cor_plot[
  ,
  domain_2 := factor(
    domain_2,
    levels = rev(DOMAIN_LEVELS)
  )
]
score_cor_plot[
  ,
  rho_label := sprintf("%.2f", rho)
]

p_score_cor <- ggplot(
  score_cor_plot,
  aes(
    x = domain_1,
    y = domain_2,
    fill = rho
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(label = rho_label),
    size = 3.5
  ) +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-1, 1),
    name = expression(rho)
  ) +
  coord_fixed() +
  labs(
    x = NULL,
    y = NULL,
    title = "Correlation among phenotype-domain scores",
    subtitle = "Pairwise Spearman correlations"
  ) +
  theme_minimal(
    base_size = 10.5,
    base_family = "sans"
  ) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 40,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(
      color = "black"
    ),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "grey30"
    )
  )

save_plot_multi(
  p_score_cor,
  "FigureS8_domain_score_correlation_matrix",
  width = 7,
  height = 6.3
)

############################
# 22. Combined main figure
############################

combined_main <- (
  p_coef |
  p_survival
) /
  p_conditional_seed +
  plot_layout(
    heights = c(1, 0.9)
  ) +
  plot_annotation(
    title = "Phenotypic predictors of survival and reproductive output",
    tag_levels = "A"
  )

save_plot_multi(
  combined_main,
  "Figure8_MAIN_fitness_endpoints",
  width = 16,
  height = 13
)

############################
# 23. Interpretation notes
############################

interpretation_notes <- c(
  "STEP 8 INTERPRETATION NOTES",
  "",
  "1. These models estimate phenotypic associations, not causal effects.",
  "2. Do not call the damage-fitness association formal tolerance unless the design supports a reaction norm of fitness across damage levels with replicated genetic units.",
  "3. The survival model is binomial logistic regression.",
  paste0(
    "4. Conditional seed model family: ",
    conditional_seed_fit$family_label,
    "."
  ),
  paste0(
    "5. Integrated reproductive-success model family: ",
    integrated_seed_fit$family_label,
    "."
  ),
  "6. Integrated reproductive success assigns zero seeds to dead plants; it represents total observed reproductive success, not a latent causal fitness process.",
  "7. Each domain score is an equal-weight mean of standardized component phenotypes and is standardized again across individuals.",
  "8. Inspect TableS2_trait_domain_annotation.csv and TableS3_domain_score_components.csv before interpreting coefficients.",
  "9. A positive Damage-score coefficient means greater damage is associated with a higher endpoint after adjustment; a negative coefficient means greater damage is associated with a lower endpoint.",
  "10. A positive Resistance-score coefficient means greater resistance is associated with a higher endpoint after adjustment.",
  paste0(
    "11. Possible logistic separation flagged: ",
    survival_separation_flag,
    "."
  )
)

writeLines(
  interpretation_notes,
  con = file.path(
    OUTDIR,
    "STEP8_interpretation_notes.txt"
  )
)

############################
# 24. Output manifest and session info
############################

capture.output(
  sessionInfo(),
  file = file.path(
    OUTDIR,
    "STEP8_sessionInfo.txt"
  )
)

files_out <- list.files(
  OUTDIR,
  full.names = TRUE
)

manifest <- data.table(
  file = basename(files_out),
  path = files_out,
  size_bytes = file.info(files_out)$size
)

fwrite(
  manifest,
  file.path(
    OUTDIR,
    "STEP8_output_manifest.csv"
  )
)

cat("\n############################################################\n")
cat("STEP 8 FITNESS ENDPOINT ANALYSIS FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("Detected endpoints:\n")
cat("  Survival: ", survival_trait, "\n", sep = "")
cat("  Seeds: ", seed_trait, "\n\n", sep = "")
cat("Predictor domain scores:\n")
cat("  ", paste(predictor_labels[predictors], collapse = ", "), "\n\n", sep = "")
cat("Main tables:\n")
cat("  Table1_fitness_endpoint_summary.csv\n")
cat("  Table2_multivariable_model_coefficients.csv\n")
cat("  Table3_model_fit_statistics.csv\n")
cat("  TableS2_trait_domain_annotation.csv\n")
cat("  TableS3_domain_score_components.csv\n\n")
cat("Main figures:\n")
cat("  Figure8A_multivariable_fitness_coefficients.*\n")
cat("  Figure8B_predicted_survival.*\n")
cat("  Figure8C_predicted_seeds_among_survivors.*\n")
cat("  Figure8D_predicted_integrated_reproductive_success.*\n")
cat("  Figure8_MAIN_fitness_endpoints.*\n")
cat("############################################################\n")
