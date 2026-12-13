############################################################
# STEP 8 REVISED: TEMPORALLY EXPLICIT PHENOTYPIC ASSOCIATIONS
# WITH FITNESS
#
# Datura stramonium F2 QTL study
#
# V5 FIGURE STRATEGY:
#   MAIN Figure 4 = model-adjusted temporal trend plots.
#   SUPPLEMENTARY coefficient figure = standardized coefficients + 95% CIs.
#   Adjusted points and fitted lines come from the SAME fitted models:
#   the focal predictor varies while height is held at its standardized mean (0).
#   Individual adjusted points add each model residual to the corresponding
#   height-adjusted fitted value, avoiding a mismatch between raw points and
#   adjusted regression lines.
#
# V5 FIGURE-OUTPUT RULE:
#   All figures are generated ONLY as vector PDF files using R's native pdf() device.
#   No PNG, TIFF, JPEG, or SVG figure files are written.
#
# V2 protocol-specific corrections:
#   1. Final survival was assessed at S5/day 75.
#   2. 100% damage means observed complete defoliation and is NOT synonymous
#      with death; death required the plant to be dried/dead.
#   3. Values entered as 0 solely because a plant was already dead must not be
#      treated as true zero damage. Supply alive-at-census indicators whenever
#      such placeholders occur.
#   4. S5/day-75 damage is excluded from final-survival and integrated-success
#      models because it is contemporaneous with the survival endpoint.
#   5. seeds_log1p is already ln(1 + seeds) and is not transformed twice.
#
# PRIMARY BIOLOGICAL QUESTION
# ---------------------------
# Does the association between herbivory and eventual fitness change
# across plant development?
#
# This script deliberately DOES NOT construct season-wide domain scores.
# Instead, it keeps repeated measurements separate:
#   - foliar damage: S1-S5
#   - herbivore load index: S1-S3
#   - plant height: S1-S5 (adjustment variable)
#
# PRIMARY FITNESS ENDPOINT
# ------------------------
# Integrated observed reproductive success:
#   * plants that died before reproduction = 0 seeds
#   * surviving plants retain their observed seed count
#   * surviving plants with missing seed counts remain missing
#
# IMPORTANT: assigning zero to dead plants is valid ONLY if the survival
# variable means death before reproductive output. The script checks for
# positive observed seed counts among plants coded dead and, by default,
# stops if any are found.
#
# LANDMARK / TIMING PRINCIPLE
# ---------------------------
# A trait measured at census t can only be used for plants that were alive
# and observable at census t. A plant that died before S3, for example,
# must not enter an S3 model with an artificial damage value of 0.
#
# Therefore, every time-specific model is restricted to a census-specific
# landmark cohort. If explicit alive-at-census variables are supplied below,
# they are used. Otherwise, the script requires the focal census measurement
# to be observed and produces a warning/audit because a numeric 0 cannot be
# distinguished from a post-mortality placeholder without an alive indicator.
#
# MODEL SETS
# ----------
# A. MAIN TEMPORAL MODELS (recommended for Figure 4)
#    Damage S1-S5:
#      fitness ~ height_t + damage_t
#    Herbivore load S1-S3:
#      fitness ~ height_t + herbivore_load_t
#
#    These models keep the adjustment set consistent across time within each
#    focal predictor, which makes temporal comparison cleaner.
#
# B. JOINT MODELS S1-S3 (secondary / sensitivity analysis)
#      fitness ~ height_t + damage_t + herbivore_load_t
#    These ask whether damage and herbivore abundance show independent
#    associations with fitness when entered simultaneously.
#
# FITNESS ENDPOINTS
# -----------------
# 1. Integrated observed reproductive success (PRIMARY)
# 2. Final survival (SECONDARY decomposition)
# 3. Seed production among final survivors (SECONDARY decomposition)
#
# Statistical interpretation:
# These are phenotypic associations, not causal effects and not formal
# tolerance tests.
############################################################

############################
# 0. Packages
############################

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "patchwork",
  "scales"
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(data.table)
library(ggplot2)
library(patchwork)
library(scales)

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
  "Fitness_endpoints_STEP8_TEMPORAL"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

############################
# 2. USER-EDITABLE SETTINGS
############################

# ---- Fitness endpoints ----
# Leave as NA_character_ for automatic detection.
SURVIVAL_TRAIT <- NA_character_
SEED_TRAIT <- NA_character_

# IMPORTANT biological safeguard.
# TRUE = stop if a plant coded as dead has a positive observed seed count.
STOP_IF_DEAD_HAVE_POSITIVE_SEEDS <- TRUE

# ---- Census definitions ----
CENSUS_LEVELS <- c("S1", "S2", "S3", "S4", "S5")
CENSUS_DAY <- c(S1 = 15, S2 = 30, S3 = 45, S4 = 60, S5 = 75)

# ---- Preferred exact trait names ----
# The script first tries these exact names, then uses conservative pattern
# matching if the exact name is absent.
#
# alt1-alt5 are treated here as repeated height measurements, following the
# previous Step 8 script.
HEIGHT_TRAITS <- c(
  S1 = "alt1",
  S2 = "alt2",
  S3 = "alt3",
  S4 = "alt4",
  # No concurrent S5 height was resolved in V1. For the optional S5
  # seed-among-survivors model, use the most recent preceding height (S4).
  S5 = "alt4"
)

# Prefer raw percentage damage if available. If only transformed versions
# such as dam1_logit exist, the resolver can use them.
DAMAGE_TRAITS <- c(
  S1 = "dam1",
  S2 = "dam2",
  S3 = "dam3",
  S4 = "dam4",
  S5 = "dam5"
)

# Existing files may still use the historical variable name
# "herbivore_pressure_*". In this script it is interpreted and reported as
# Herbivore load index.
HERBIVORE_LOAD_TRAITS <- c(
  S1 = "herbivore_pressure_15",
  S2 = "herbivore_pressure_30",
  S3 = "herbivore_pressure_45"
)

# Optional: if herbivore load index is NOT already present, list constituent
# count columns here and the script will construct a row sum.
# Leave empty if the precomputed total-load variables exist.
HERBIVORE_COMPONENTS <- list(
  S1 = character(),
  S2 = character(),
  S3 = character()
)

# BEST OPTION for timing control: provide explicit alive-at-census variables
# if they exist. Values must be recodable to 0/1.
# Example:
# ALIVE_AT_CENSUS_TRAITS <- c(S1="alive_S1", S2="alive_S2", ...)
#
# If they do not exist, leave NA. The script will then define the landmark
# cohort from observed census measurements and will flag this assumption.
ALIVE_AT_CENSUS_TRAITS <- c(
  S1 = NA_character_,
  S2 = NA_character_,
  S3 = NA_character_,
  S4 = NA_character_,
  S5 = NA_character_
)

# Optional: day on which the final survival endpoint was assessed.
# Leave NA if final survival was assessed after all five censuses and you are
# certain of the chronology. If supplied, survival models at or after this day
# are skipped because a predictor must precede the survival endpoint.
FINAL_SURVIVAL_ASSESSMENT_DAY <- 75

# ---- Analysis choices ----
MIN_MODEL_N <- 30
TREND_GRID_N <- 150
TREND_POINT_ALPHA <- 0.32
TREND_POINT_SIZE <- 1.55
TREND_LINEWIDTH <- 0.90
TREND_RIBBON_ALPHA <- 0.18
ALPHA <- 0.05

# Use a fixed outcome standardization reference so effect sizes across
# censuses are on the same response scale.
STANDARDIZE_OUTCOMES_GLOBALLY <- TRUE

# Scale of the seed phenotype in the input file.
# "auto" detects names containing "log1p"; use "raw" for raw counts or
# "log1p" when the input is already ln(1 + seeds).
SEED_INPUT_SCALE <- "auto"

# Main temporal models:
#   Damage: outcome ~ height + damage
#   Herbivore: outcome ~ height + herbivore load index
RUN_MAIN_TEMPORAL_MODELS <- TRUE

# Joint sensitivity models S1-S3:
#   outcome ~ height + damage + herbivore load index
RUN_JOINT_MODELS <- TRUE

# Secondary decomposition endpoints.
RUN_SURVIVAL_MODELS <- TRUE
RUN_SEEDS_AMONG_SURVIVORS_MODELS <- TRUE

# Multiple-testing correction is descriptive/supportive here.
# BH q-values are added separately within endpoint x focal-analysis family.
APPLY_BH_FDR <- TRUE

# Plotting range and appearance.
PLOT_POINT_SIZE <- 3.2
PLOT_LINEWIDTH <- 0.7

############################
# 3. Helper functions
############################

trim_char <- function(x) trimws(as.character(x))

safe_numeric <- function(x) suppressWarnings(as.numeric(x))

safe_z <- function(x, ref = NULL) {
  out <- rep(NA_real_, length(x))

  if (is.null(ref)) {
    ref <- x
  }

  ref <- ref[is.finite(ref)]
  if (length(ref) < 2L) return(out)

  mu <- mean(ref)
  s <- sd(ref)
  if (!is.finite(s) || s == 0) return(out)

  keep <- is.finite(x)
  out[keep] <- (x[keep] - mu) / s
  attr(out, "reference_mean") <- mu
  attr(out, "reference_sd") <- s
  out
}

make_formula <- function(outcome, predictors) {
  as.formula(
    paste(outcome, "~", paste(predictors, collapse = " + "))
  )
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

  list(data = dt, report = rbindlist(report, fill = TRUE))
}

same_overlapping_trait <- function(plant_dt, herb_dt, trait_name) {
  a <- plant_dt[, .(genotypes_ids, plant_value = get(trait_name))]
  b <- herb_dt[, .(genotypes_ids, herbivore_value = get(trait_name))]
  m <- merge(a, b, by = "genotypes_ids", all = FALSE)

  if (!is.numeric(m$plant_value) || !is.numeric(m$herbivore_value)) {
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

find_target_trait <- function(all_names, manual_name, target = c("survival", "seed")) {
  target <- match.arg(target)

  if (length(manual_name) == 1L && !is.na(manual_name) && nzchar(manual_name)) {
    if (!manual_name %in% all_names) {
      stop("Manually specified ", target, " trait not found: ", manual_name)
    }
    return(manual_name)
  }

  low <- tolower(all_names)

  if (target == "survival") {
    exact_priority <- c("survival", "surv", "survived", "alive", "supervivencia")
    idx <- match(exact_priority, low, nomatch = 0L)
    idx <- idx[idx > 0]
    if (length(idx) > 0) return(all_names[idx[1]])
    candidates <- all_names[grepl("surviv|superviv|alive", low)]
  } else {
    exact_priority <- c("seeds", "seed", "seed_number", "nseeds", "n_seed", "semillas")
    idx <- match(exact_priority, low, nomatch = 0L)
    idx <- idx[idx > 0]
    if (length(idx) > 0) return(all_names[idx[1]])

    candidates <- all_names[grepl("seed|semilla", low)]
    if (length(candidates) > 1) {
      raw_candidates <- candidates[
        !grepl("log|transform|scaled|standard|_z$|\\.z$|pc", tolower(candidates))
      ]
      if (length(raw_candidates) == 1) return(raw_candidates)
      if (length(raw_candidates) > 1) candidates <- raw_candidates
    }
  }

  if (length(candidates) == 0) {
    stop("No candidate ", target, " trait detected. Specify it manually in Section 2.")
  }
  if (length(candidates) > 1) {
    stop(
      "Multiple candidate ", target, " traits detected: ",
      paste(candidates, collapse = ", "),
      ". Specify the correct exact name in Section 2."
    )
  }

  candidates[1]
}

recode_binary <- function(x, label = "binary variable") {
  original <- x

  if (is.logical(x)) {
    return(list(value = as.integer(x), coding = "logical FALSE/TRUE -> 0/1"))
  }

  if (is.numeric(x)) {
    vals <- sort(unique(x[is.finite(x)]))
    if (all(vals %in% c(0, 1))) {
      return(list(value = as.integer(x), coding = "numeric 0/1 retained"))
    }
    if (length(vals) == 2L) {
      out <- rep(NA_integer_, length(x))
      out[is.finite(x) & x == vals[1]] <- 0L
      out[is.finite(x) & x == vals[2]] <- 1L
      return(list(
        value = out,
        coding = paste0(vals[1], "=0; ", vals[2], "=1")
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

  unresolved <- !is.na(original) & is.na(out)
  if (any(unresolved)) {
    stop(
      label, " could not be unambiguously recoded. Unresolved values: ",
      paste(sort(unique(z[unresolved])), collapse = ", ")
    )
  }

  list(value = out, coding = "character alive/dead labels -> 0/1")
}

# Resolve repeated trait names conservatively.
resolve_repeated_trait <- function(
  all_names,
  preferred_name,
  census,
  type = c("height", "damage", "herbivore")
) {
  type <- match.arg(type)

  if (!is.na(preferred_name) && preferred_name %in% all_names) {
    return(preferred_name)
  }

  low <- tolower(all_names)
  s_num <- as.integer(sub("S", "", census))
  day <- unname(CENSUS_DAY[census])

  if (type == "height") {
    patterns <- c(
      paste0("^alt", s_num, "$"),
      paste0("^height[_\\.]?", s_num, "$"),
      paste0("^height[_\\.]?s", s_num, "$"),
      paste0("altura[_\\.]?", s_num)
    )
  } else if (type == "damage") {
    patterns <- c(
      paste0("^dam", s_num, "$"),
      paste0("^dam", s_num, "_logit$"),
      paste0("^damage[_\\.]?", s_num, "$"),
      paste0("^damage[_\\.]?s", s_num, "$"),
      paste0("^damage[_\\.]?", day, "$"),
      paste0("dam", s_num)
    )
  } else {
    patterns <- c(
      paste0("^herbivore_pressure_", day, "$"),
      paste0("^total_herbivore_load_", day, "$"),
      paste0("^total[_\\.]?herbivore[_\\.]?load[_\\.]?s", s_num, "$"),
      paste0("^herbivore[_\\.]?load[_\\.]?s", s_num, "$"),
      paste0("herbivore.*", day),
      paste0("pressure.*", day)
    )
  }

  for (p in patterns) {
    hit <- all_names[grepl(p, low, perl = TRUE)]
    if (length(hit) == 1) return(hit)
    if (length(hit) > 1) {
      # Prefer raw-looking damage over transformed versions when both exist.
      if (type == "damage") {
        raw_hit <- hit[!grepl("logit|log|transform|scaled|_z$", tolower(hit))]
        if (length(raw_hit) == 1) return(raw_hit)
      }
      stop(
        "Ambiguous ", type, " trait for ", census, ": ",
        paste(hit, collapse = ", "),
        ". Set the exact name in Section 2."
      )
    }
  }

  NA_character_
}

construct_total_herbivore_load <- function(dt, components, new_name) {
  missing_components <- setdiff(components, names(dt))
  if (length(missing_components) > 0) {
    stop(
      "Cannot construct ", new_name, ". Missing component columns: ",
      paste(missing_components, collapse = ", ")
    )
  }

  mat <- as.matrix(dt[, ..components])
  storage.mode(mat) <- "numeric"
  n_obs <- rowSums(is.finite(mat))
  total <- rowSums(mat, na.rm = TRUE)
  total[n_obs == 0] <- NA_real_
  dt[, (new_name) := total]
  new_name
}

calculate_vif <- function(data, predictors) {
  if (length(predictors) == 1) {
    return(data.table(predictor = predictors, n = sum(is.finite(data[[predictors]])), VIF = 1))
  }

  out <- list()
  for (pred in predictors) {
    others <- setdiff(predictors, pred)
    d <- data[complete.cases(data[, c(pred, others), with = FALSE])]

    if (nrow(d) < length(others) + 3L) {
      vif <- NA_real_
    } else {
      m <- lm(make_formula(pred, others), data = d)
      r2 <- summary(m)$r.squared
      vif <- if (is.finite(r2) && r2 < 1) 1 / (1 - r2) else Inf
    }

    out[[length(out) + 1L]] <- data.table(
      predictor = pred,
      n = nrow(d),
      VIF = vif
    )
  }
  rbindlist(out)
}

extract_model_coefficients <- function(
  model,
  endpoint,
  model_family,
  census,
  day,
  analysis_family,
  focal_predictor,
  n_model,
  n_events = NA_integer_
) {
  sm <- summary(model)
  co <- as.data.table(sm$coefficients, keep.rownames = "term")
  setnames(co, names(co)[2:5], c("estimate", "std_error", "statistic", "p_value"))

  # Confidence intervals: t-based for Gaussian lm; Wald for logistic glm.
  # This avoids dependence on profile-likelihood methods/packages and makes
  # the interval method completely explicit in the manuscript.
  if (inherits(model, "glm") && family(model)$family == "binomial") {
    crit <- qnorm(0.975)
    co[, conf_low := estimate - crit * std_error]
    co[, conf_high := estimate + crit * std_error]
    ci_method <- "95% Wald confidence interval (binomial logistic glm)"
  } else if (inherits(model, "lm")) {
    ci <- confint(model, level = 0.95)
    co[, conf_low := ci[, 1]]
    co[, conf_high := ci[, 2]]
    ci_method <- "95% t-based confidence interval (Gaussian lm)"
  } else {
    stop("Unsupported model class in extract_model_coefficients().")
  }

  co[, endpoint := endpoint]
  co[, model_family := model_family]
  co[, census := census]
  co[, day := day]
  co[, analysis_family := analysis_family]
  co[, focal_predictor := focal_predictor]
  co[, n := n_model]
  co[, n_events := n_events]
  co[, confidence_interval_method := ci_method]

  if (inherits(model, "glm") && family(model)$family == "binomial") {
    co[, effect_scale := "log odds"]
    co[, transformed_estimate := exp(estimate)]
    co[, transformed_low := exp(conf_low)]
    co[, transformed_high := exp(conf_high)]
    co[, transformed_scale := "odds ratio"]
  } else {
    co[, effect_scale := "standardized linear coefficient"]
    co[, transformed_estimate := estimate]
    co[, transformed_low := conf_low]
    co[, transformed_high := conf_high]
    co[, transformed_scale := "standardized coefficient"]
  }

  co[]
}

fit_endpoint_model <- function(
  data,
  endpoint_col,
  endpoint_label,
  predictors,
  census,
  day,
  analysis_family,
  focal_predictor,
  endpoint_type = c("gaussian", "binomial")
) {
  endpoint_type <- match.arg(endpoint_type)
  needed <- c(endpoint_col, predictors)
  d <- data[complete.cases(data[, ..needed])]

  if (nrow(d) < MIN_MODEL_N) {
    return(list(
      ok = FALSE,
      reason = paste0("n < ", MIN_MODEL_N),
      n = nrow(d)
    ))
  }

  if (endpoint_type == "binomial") {
    events <- sum(d[[endpoint_col]] == 1, na.rm = TRUE)
    non_events <- sum(d[[endpoint_col]] == 0, na.rm = TRUE)

    if (events == 0 || non_events == 0) {
      return(list(
        ok = FALSE,
        reason = "no outcome variation",
        n = nrow(d)
      ))
    }

    model <- glm(
      make_formula(endpoint_col, predictors),
      data = d,
      family = binomial(link = "logit")
    )

    family_label <- "Binomial logistic"
    n_events <- events
  } else {
    if (sd(d[[endpoint_col]]) == 0) {
      return(list(
        ok = FALSE,
        reason = "no outcome variation",
        n = nrow(d)
      ))
    }

    model <- lm(make_formula(endpoint_col, predictors), data = d)
    family_label <- "Gaussian linear model"
    n_events <- NA_integer_
  }

  co <- extract_model_coefficients(
    model = model,
    endpoint = endpoint_label,
    model_family = family_label,
    census = census,
    day = day,
    analysis_family = analysis_family,
    focal_predictor = focal_predictor,
    n_model = nrow(d),
    n_events = n_events
  )

  fit <- data.table(
    endpoint = endpoint_label,
    model_family = family_label,
    census = census,
    day = day,
    analysis_family = analysis_family,
    focal_predictor = focal_predictor,
    n = nrow(d),
    n_events = n_events,
    AIC = AIC(model),
    adjusted_R2 = if (!inherits(model, "glm") && inherits(model, "lm")) summary(model)$adj.r.squared else NA_real_,
    deviance_explained_percent = if (inherits(model, "glm") && !is.null(model$null.deviance) && model$null.deviance > 0) {
      100 * (1 - model$deviance / model$null.deviance)
    } else {
      NA_real_
    }
  )

  vif <- calculate_vif(d, predictors)
  vif[, endpoint := endpoint_label]
  vif[, census := census]
  vif[, day := day]
  vif[, analysis_family := analysis_family]
  vif[, focal_predictor := focal_predictor]

  cor_mat <- if (length(predictors) > 1) {
    tmp <- cor(d[, ..predictors], use = "complete.obs", method = "spearman")
    z <- as.data.table(as.table(tmp))
    setnames(z, c("predictor_1", "predictor_2", "rho"))
    z[, endpoint := endpoint_label]
    z[, census := census]
    z[, day := day]
    z[, analysis_family := analysis_family]
    z[, focal_predictor := focal_predictor]
    z
  } else {
    data.table()
  }

  list(
    ok = TRUE,
    model = model,
    data = d,
    coefficients = co,
    fit = fit,
    vif = vif,
    correlations = cor_mat
  )
}


make_adjusted_trend <- function(
  model,
  model_data,
  focal_predictor,
  endpoint_label,
  census,
  day,
  analysis_family,
  grid_n = TREND_GRID_N
) {
  # This helper is intended for Gaussian linear models used for the
  # primary integrated-reproductive-success analysis.
  if (!inherits(model, "lm") || inherits(model, "glm")) {
    stop("make_adjusted_trend() currently supports Gaussian lm objects only.")
  }

  model_terms <- attr(terms(model), "term.labels")
  if (!focal_predictor %in% model_terms) {
    stop("Focal predictor not found in model: ", focal_predictor)
  }

  x <- model_data[[focal_predictor]]
  x <- x[is.finite(x)]
  if (length(x) < 2L) {
    stop("Insufficient finite focal-predictor values for trend plot.")
  }

  # Use the observed predictor range. All covariates other than the focal
  # predictor are held at 0, which is their standardized mean.
  grid_x <- seq(min(x), max(x), length.out = grid_n)

  nd <- as.data.table(
    matrix(
      0,
      nrow = grid_n,
      ncol = length(model_terms)
    )
  )
  setnames(nd, model_terms)
  nd[, (focal_predictor) := grid_x]

  pred <- predict(
    model,
    newdata = nd,
    se.fit = TRUE
  )

  crit <- qt(0.975, df = df.residual(model))

  trend <- data.table(
    endpoint = endpoint_label,
    census = census,
    day = day,
    analysis_family = analysis_family,
    focal_predictor = focal_predictor,
    focal_value = grid_x,
    predicted = as.numeric(pred$fit),
    conf_low = as.numeric(pred$fit - crit * pred$se.fit),
    conf_high = as.numeric(pred$fit + crit * pred$se.fit)
  )

  # Individual model-adjusted points:
  # fitted response at the individual's focal-predictor value with all other
  # standardized predictors fixed at 0, plus the individual's model residual.
  #
  # Thus both points and line represent the same adjusted relationship.
  point_nd <- as.data.table(
    matrix(
      0,
      nrow = nrow(model_data),
      ncol = length(model_terms)
    )
  )
  setnames(point_nd, model_terms)
  point_nd[, (focal_predictor) := model_data[[focal_predictor]]]

  adjusted_fit <- as.numeric(
    predict(model, newdata = point_nd)
  )

  adjusted_points <- data.table(
    endpoint = endpoint_label,
    census = census,
    day = day,
    analysis_family = analysis_family,
    focal_predictor = focal_predictor,
    focal_value = model_data[[focal_predictor]],
    adjusted_outcome = adjusted_fit + residuals(model)
  )

  list(
    trend = trend,
    points = adjusted_points
  )
}

save_plot_pdf <- function(plot_object, filename_stem, width, height) {
  # Publication figures are written ONLY as vector PDF files.
  # Uses R's native PDF device, avoiding Cairo DLL dependencies on macOS.
  pdf_file <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))

  if (file.exists(pdf_file)) {
    unlink(pdf_file)
  }

  # Open native vector-PDF device.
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

  # Ensure the device closes even if plotting throws an error.
  tryCatch(
    {
      print(plot_object)
    },
    finally = {
      grDevices::dev.off()
    }
  )

  # Verify that a non-empty PDF was actually written.
  if (!file.exists(pdf_file) || file.info(pdf_file)$size <= 0) {
    stop("PDF figure was not written correctly: ", pdf_file)
  }
}

############################
# 4. Read inputs
############################

input_check <- data.table(
  dataset = c("plant", "herbivore"),
  path = c(PLANT_FILE, HERBIVORE_FILE),
  exists = file.exists(c(PLANT_FILE, HERBIVORE_FILE))
)

input_check[, size_bytes := fifelse(exists, file.info(path)$size, NA_real_)]
fwrite(input_check, file.path(OUTDIR, "STEP8_input_file_check.csv"))

if (any(!input_check$exists) || any(input_check$size_bytes <= 0)) {
  print(input_check)
  stop(
    "One or both phenotype files are missing/empty. Run this script from ",
    "the directory containing Sharedtoppeaks/."
  )
}

plant_raw <- fread(PLANT_FILE, na.strings = c("", "NA", "NaN", "."))
herb_raw <- fread(HERBIVORE_FILE, na.strings = c("", "NA", "NaN", "."))

plant_result <- coerce_numeric_phenotypes(copy(plant_raw), "plant")
herb_result <- coerce_numeric_phenotypes(copy(herb_raw), "herbivore")

plant <- plant_result$data
herb <- herb_result$data

fwrite(
  rbindlist(list(plant_result$report, herb_result$report), fill = TRUE),
  file.path(OUTDIR, "STEP8_column_conversion_report.csv")
)

############################
# 5. ID checks and merge
############################

duplicate_ids <- rbindlist(list(
  plant[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "plant", genotypes_ids)
  ],
  herb[
    duplicated(genotypes_ids) | duplicated(genotypes_ids, fromLast = TRUE),
    .(dataset = "herbivore", genotypes_ids)
  ]
))

fwrite(duplicate_ids, file.path(OUTDIR, "STEP8_duplicate_IDs.csv"))

if (nrow(duplicate_ids) > 0) {
  stop("Duplicated genotype IDs detected. See STEP8_duplicate_IDs.csv.")
}

plant_traits <- setdiff(names(plant), "genotypes_ids")
herb_traits <- setdiff(names(herb), "genotypes_ids")
overlap_traits <- intersect(plant_traits, herb_traits)

overlap_report <- list()

for (tr in overlap_traits) {
  identical_values <- same_overlapping_trait(plant, herb, tr)

  if (identical_values) {
    herb[, (tr) := NULL]
    overlap_report[[length(overlap_report) + 1L]] <- data.table(
      trait = tr,
      identical_values = TRUE,
      action = "kept_plant_copy"
    )
  } else {
    new_name <- paste0(tr, "__herbivore")
    setnames(herb, tr, new_name)
    overlap_report[[length(overlap_report) + 1L]] <- data.table(
      trait = tr,
      identical_values = FALSE,
      action = paste0("renamed_herbivore_copy_to_", new_name)
    )
  }
}

fwrite(
  rbindlist(overlap_report, fill = TRUE),
  file.path(OUTDIR, "STEP8_overlapping_trait_resolution.csv")
)

combined <- merge(plant, herb, by = "genotypes_ids", all = TRUE)

############################
# 6. Detect and construct fitness endpoints
############################

numeric_traits <- setdiff(
  names(combined)[vapply(combined, is.numeric, logical(1))],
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

surv_rec <- recode_binary(combined[[survival_trait]], "final survival")
combined[, survival_binary := surv_rec$value]
combined[, seed_observed := safe_numeric(get(seed_trait))]

if (any(combined$seed_observed < 0, na.rm = TRUE)) {
  stop(
    "The selected seed phenotype contains negative values. Verify SEED_TRAIT ",
    "and SEED_INPUT_SCALE. Selected trait: ", seed_trait
  )
}

# Detect whether the seed input is raw seed number or already ln(1 + seeds).
seed_input_scale_resolved <- SEED_INPUT_SCALE
if (identical(SEED_INPUT_SCALE, "auto")) {
  seed_input_scale_resolved <- if (
    grepl("log1p|ln1p|log_?1p", tolower(seed_trait))
  ) {
    "log1p"
  } else {
    "raw"
  }
}

if (!seed_input_scale_resolved %in% c("raw", "log1p")) {
  stop("SEED_INPUT_SCALE must be 'auto', 'raw', or 'log1p'.")
}

# Biological audit before assigning zero integrated reproductive success.
dead_seed_audit <- combined[survival_binary == 0, .(
  n_dead = .N,
  n_dead_with_seed_observed = sum(is.finite(seed_observed)),
  n_dead_with_positive_seeds = sum(seed_observed > 0, na.rm = TRUE),
  n_dead_with_zero_seeds = sum(seed_observed == 0, na.rm = TRUE),
  max_seed_value_among_dead = if (any(is.finite(seed_observed))) max(seed_observed, na.rm = TRUE) else NA_real_,
  seed_input_scale = seed_input_scale_resolved
)]

fwrite(dead_seed_audit, file.path(OUTDIR, "STEP8_dead_plant_seed_audit.csv"))

if (
  STOP_IF_DEAD_HAVE_POSITIVE_SEEDS &&
  dead_seed_audit$n_dead_with_positive_seeds > 0
) {
  stop(
    "At least one plant coded as dead has a positive observed seed value. ",
    "Do NOT assign zero reproductive success automatically. Inspect ",
    "STEP8_dead_plant_seed_audit.csv."
  )
}

# Put survivors and deaths on one common pre-standardization scale.
#
# Raw-count input:
#   survivors = ln(1 + raw seeds)
#   dead      = ln(1 + 0) = 0
#
# Already-log1p input (the current data):
#   survivors = observed seeds_log1p
#   dead      = 0
#
# This prevents the double-log transformation present in V1.
if (seed_input_scale_resolved == "raw") {
  combined[, seed_survivor_analysis_raw := log1p(seed_observed)]
  combined[, seed_integrated_analysis_raw := fifelse(
    survival_binary == 0,
    0,
    log1p(seed_observed)
  )]
  outcome_transform_label <- "ln(1 + seeds), calculated from raw seed counts"
} else {
  combined[, seed_survivor_analysis_raw := seed_observed]
  combined[, seed_integrated_analysis_raw := fifelse(
    survival_binary == 0,
    0,
    seed_observed
  )]
  outcome_transform_label <- "input already on ln(1 + seeds) scale; no second log transformation"
}

# Alias retained for compatibility with the output table. It is the common
# pre-standardization analytical value, not necessarily a raw seed count.
combined[, seed_integrated_raw := seed_integrated_analysis_raw]

# FIXED reference distributions across all time-specific models.
# Integrated endpoint: all individuals with known integrated success.
combined[, seed_integrated_z := safe_z(
  seed_integrated_analysis_raw,
  ref = seed_integrated_analysis_raw
)]

# Conditional seed endpoint: only final survivors with observed seed counts.
seed_survivor_reference <- combined[
  survival_binary == 1 & is.finite(seed_survivor_analysis_raw),
  seed_survivor_analysis_raw
]

combined[, seed_survivor_z := safe_z(
  seed_survivor_analysis_raw,
  ref = seed_survivor_reference
)]

fitness_detection <- data.table(
  endpoint = c(
    "Final survival",
    "Seed production among survivors",
    "Integrated observed reproductive success"
  ),
  source_trait = c(survival_trait, seed_trait, paste0(survival_trait, " + ", seed_trait)),
  analysis_scale = c(
    "0/1 binomial",
    paste0(outcome_transform_label, ", then standardized"),
    paste0(outcome_transform_label, ", then standardized")
  ),
  zero_rule = c(
    NA_character_,
    "Only observed seeds among survivors; missing remains missing",
    "Dead plants assigned 0 BEFORE transformation/standardization; survivors retain observed seeds"
  )
)

fwrite(fitness_detection, file.path(OUTDIR, "TableS1_fitness_endpoint_definition.csv"))

############################
# 7. Resolve time-specific phenotype columns
############################

all_names <- names(combined)

trait_map <- data.table(
  census = CENSUS_LEVELS,
  day = as.numeric(CENSUS_DAY[CENSUS_LEVELS])
)

trait_map[, height_trait := vapply(
  census,
  function(s) resolve_repeated_trait(
    all_names,
    HEIGHT_TRAITS[[s]],
    s,
    type = "height"
  ),
  character(1)
)]

trait_map[, damage_trait := vapply(
  census,
  function(s) resolve_repeated_trait(
    all_names,
    DAMAGE_TRAITS[[s]],
    s,
    type = "damage"
  ),
  character(1)
)]

trait_map[, herbivore_load_trait := NA_character_]

for (s in c("S1", "S2", "S3")) {
  resolved <- resolve_repeated_trait(
    all_names,
    HERBIVORE_LOAD_TRAITS[[s]],
    s,
    type = "herbivore"
  )

  if (is.na(resolved) && length(HERBIVORE_COMPONENTS[[s]]) > 0) {
    new_name <- paste0("total_herbivore_load_constructed_", s)
    resolved <- construct_total_herbivore_load(
      combined,
      HERBIVORE_COMPONENTS[[s]],
      new_name
    )
    all_names <- names(combined)
  }

  trait_map[census == s, herbivore_load_trait := resolved]
}

# Optional explicit alive-at-census variables.
trait_map[, alive_trait := ALIVE_AT_CENSUS_TRAITS[census]]
trait_map[!is.na(alive_trait) & !alive_trait %in% names(combined), alive_trait := NA_character_]

fwrite(trait_map, file.path(OUTDIR, "TableS2_resolved_temporal_trait_map.csv"))

protocol_decisions <- data.table(
  item = c(
    "Final survival assessment",
    "Meaning of 100% damage",
    "Death classification",
    "Post-death damage values",
    "S5 use in final-survival model",
    "S5 use in integrated-success model",
    "S5 use in seed-among-survivors model",
    "Seed input scale"
  ),
  decision = c(
    "Day 75 (S5)",
    "Observed complete defoliation; the plant could still be alive",
    "Dead only when the plant was dried/dead, not merely defoliated",
    "NA or sometimes 0; placeholder zeros must be excluded if identifiable",
    "Excluded because S5 and final survival are assessed on the same day",
    "Excluded because integrated success contains the day-75 survival component",
    "Permitted descriptively among day-75 survivors; uses the most recent available height (S4) if no S5 height exists",
    seed_input_scale_resolved
  )
)
fwrite(
  protocol_decisions,
  file.path(OUTDIR, "STEP8_V2_protocol_decisions.csv")
)

if (any(is.na(trait_map$height_trait))) {
  warning(
    "At least one height trait could not be resolved. Inspect TableS2_resolved_temporal_trait_map.csv. ",
    "The affected models will omit height if necessary."
  )
}

if (any(is.na(trait_map$damage_trait))) {
  stop(
    "At least one damage trait S1-S5 could not be resolved. Inspect ",
    "TableS2_resolved_temporal_trait_map.csv and set exact DAMAGE_TRAITS names in Section 2."
  )
}

if (any(is.na(trait_map[census %in% c("S1", "S2", "S3"), herbivore_load_trait]))) {
  stop(
    "At least one total herbivore-load trait S1-S3 could not be resolved. Inspect ",
    "TableS2_resolved_temporal_trait_map.csv and set HERBIVORE_LOAD_TRAITS or HERBIVORE_COMPONENTS."
  )
}

############################
# 8. Create census-specific standardized predictors and landmark flags
############################

standardization_report <- list()
landmark_audit <- list()

for (i in seq_len(nrow(trait_map))) {
  s <- trait_map$census[i]
  day_i <- trait_map$day[i]
  h <- trait_map$height_trait[i]
  d <- trait_map$damage_trait[i]
  herb <- trait_map$herbivore_load_trait[i]
  alive_var <- trait_map$alive_trait[i]

  # Recode explicit alive-at-census indicator if supplied.
  alive_col <- paste0("alive_at_", s)
  if (!is.na(alive_var)) {
    rec <- recode_binary(combined[[alive_var]], paste0("alive-at-census ", s))
    combined[, (alive_col) := rec$value]
    alive_source <- alive_var
    landmark_rule <- "explicit alive-at-census indicator == 1"
  } else {
    combined[, (alive_col) := NA_integer_]
    alive_source <- NA_character_
    landmark_rule <- "no explicit alive indicator; landmark inferred from observed focal measurement"
  }

  # Standardize each time-specific predictor across individuals with observed
  # values at that census. This preserves a one-SD interpretation within time.
  if (!is.na(h)) {
    zname <- paste0("height_z_", s)
    z <- safe_z(combined[[h]])
    combined[, (zname) := z]
    standardization_report[[length(standardization_report) + 1L]] <- data.table(
      census = s,
      day = day_i,
      role = "Height",
      source_trait = h,
      standardized_trait = zname,
      n_reference = sum(is.finite(combined[[h]])),
      reference_mean = attr(z, "reference_mean"),
      reference_sd = attr(z, "reference_sd")
    )
  }

  zname_d <- paste0("damage_z_", s)
  z_d <- safe_z(combined[[d]])
  combined[, (zname_d) := z_d]
  standardization_report[[length(standardization_report) + 1L]] <- data.table(
    census = s,
    day = day_i,
    role = "Damage",
    source_trait = d,
    standardized_trait = zname_d,
    n_reference = sum(is.finite(combined[[d]])),
    reference_mean = attr(z_d, "reference_mean"),
    reference_sd = attr(z_d, "reference_sd")
  )

  if (!is.na(herb)) {
    zname_hb <- paste0("herbivore_load_z_", s)
    z_hb <- safe_z(combined[[herb]])
    combined[, (zname_hb) := z_hb]
    standardization_report[[length(standardization_report) + 1L]] <- data.table(
      census = s,
      day = day_i,
      role = "Herbivore load index",
      source_trait = herb,
      standardized_trait = zname_hb,
      n_reference = sum(is.finite(combined[[herb]])),
      reference_mean = attr(z_hb, "reference_mean"),
      reference_sd = attr(z_hb, "reference_sd")
    )
  }

  # Timing audit among plants ultimately coded dead.
  death_subset <- combined[survival_binary == 0]

  landmark_audit[[length(landmark_audit) + 1L]] <- data.table(
    census = s,
    day = day_i,
    explicit_alive_indicator = alive_source,
    landmark_rule = landmark_rule,
    n_total = nrow(combined),
    n_final_deaths = nrow(death_subset),
    n_damage_observed_all = sum(is.finite(combined[[d]])),
    n_damage_observed_among_final_deaths = sum(is.finite(death_subset[[d]])),
    n_damage_exact_zero_among_final_deaths = sum(death_subset[[d]] == 0, na.rm = TRUE),
    n_height_observed_among_final_deaths = if (!is.na(h)) sum(is.finite(death_subset[[h]])) else NA_integer_,
    n_height_exact_zero_among_final_deaths = if (!is.na(h)) sum(death_subset[[h]] == 0, na.rm = TRUE) else NA_integer_,
    n_herbivore_observed_among_final_deaths = if (!is.na(herb)) sum(is.finite(death_subset[[herb]])) else NA_integer_,
    n_herbivore_exact_zero_among_final_deaths = if (!is.na(herb)) sum(death_subset[[herb]] == 0, na.rm = TRUE) else NA_integer_
  )
}

fwrite(
  rbindlist(standardization_report, fill = TRUE),
  file.path(OUTDIR, "TableS3_predictor_standardization_reference.csv")
)

landmark_audit_dt <- rbindlist(landmark_audit, fill = TRUE)
fwrite(
  landmark_audit_dt,
  file.path(OUTDIR, "TableS4_survival_timing_landmark_audit.csv")
)

if (all(is.na(trait_map$alive_trait))) {
  warning(
    "No explicit alive-at-census variables were supplied. Survival and integrated-success ",
    "models will require the focal census measurement to be observed, but this does NOT ",
    "protect against post-mortality values that were coded numerically (e.g., 0). Inspect ",
    "TableS4_survival_timing_landmark_audit.csv carefully before interpreting survival models."
  )
}

############################
# 9. Define landmark cohort function
############################

get_landmark_data <- function(dt, census_value, focal_source_trait, extra_required = character()) {
  row <- trait_map[trait_map$census == census_value]
  if (nrow(row) != 1) stop("Internal census lookup error for ", census_value)

  alive_col <- paste0("alive_at_", census_value)
  required <- unique(c(focal_source_trait, extra_required))

  # A focal measurement must be genuinely present at census t.
  keep <- is.finite(dt[[focal_source_trait]])

  # If explicit alive-at-census information exists, require alive == 1.
  if (!is.na(row$alive_trait)) {
    keep <- keep & dt[[alive_col]] == 1
  }

  # Additional required predictors must also be observed.
  if (length(extra_required) > 0) {
    for (x in extra_required) {
      keep <- keep & is.finite(dt[[x]])
    }
  }

  dt[which(keep)]
}

############################
# 10. Endpoint metadata
############################

endpoint_specs <- list(
  integrated = list(
    col = "seed_integrated_z",
    label = "Integrated reproductive success",
    type = "gaussian"
  )
)

if (RUN_SURVIVAL_MODELS) {
  endpoint_specs$survival <- list(
    col = "survival_binary",
    label = "Final survival",
    type = "binomial"
  )
}

if (RUN_SEEDS_AMONG_SURVIVORS_MODELS) {
  endpoint_specs$conditional_seed <- list(
    col = "seed_survivor_z",
    label = "Seeds among survivors",
    type = "gaussian"
  )
}

############################
# 11. Fit MAIN TEMPORAL models
############################

all_coefficients <- list()
all_fit <- list()
all_vif <- list()
all_correlations <- list()
failed_models <- list()

# Model-adjusted trend data for the PRIMARY integrated-success models.
primary_trends <- list()
primary_adjusted_points <- list()

run_one_model <- function(
  dt_landmark,
  endpoint_spec,
  predictors,
  census,
  day,
  analysis_family,
  focal_predictor
) {
  # Predictors for endpoints containing the day-75 survival outcome must be
  # strictly earlier than day 75. Integrated reproductive success contains
  # this survival component because plants dead by day 75 receive zero.
  #
  # Therefore S5/day-75 predictors are excluded from both final-survival and
  # integrated-success models. S5 can still be used for a descriptive
  # seed-production-among-survivors model.
  if (
    endpoint_spec$label %in% c("Final survival", "Integrated reproductive success") &&
    is.finite(FINAL_SURVIVAL_ASSESSMENT_DAY) &&
    day >= FINAL_SURVIVAL_ASSESSMENT_DAY
  ) {
    return(list(
      ok = FALSE,
      reason = paste0(
        "predictor day (", day, ") is not strictly before the day-",
        FINAL_SURVIVAL_ASSESSMENT_DAY,
        " survival assessment contained in this endpoint"
      ),
      n = nrow(dt_landmark)
    ))
  }

  # Conditional-seed models are restricted to final survivors.
  d <- copy(dt_landmark)
  if (endpoint_spec$label == "Seeds among survivors") {
    d <- d[survival_binary == 1]
  }

  fit <- fit_endpoint_model(
    data = d,
    endpoint_col = endpoint_spec$col,
    endpoint_label = endpoint_spec$label,
    predictors = predictors,
    census = census,
    day = day,
    analysis_family = analysis_family,
    focal_predictor = focal_predictor,
    endpoint_type = endpoint_spec$type
  )

  fit
}

if (RUN_MAIN_TEMPORAL_MODELS) {
  # ---- A. Damage S1-S5, consistently adjusted for concurrent height ----
  for (s in CENSUS_LEVELS) {
    row <- trait_map[census == s]
    day_i <- row$day
    damage_source <- row$damage_trait
    height_source <- row$height_trait

    damage_z <- paste0("damage_z_", s)
    height_z <- if (!is.na(height_source)) paste0("height_z_", s) else NA_character_

    predictors <- c()
    if (!is.na(height_z) && height_z %in% names(combined)) predictors <- c(predictors, height_z)
    predictors <- c(predictors, damage_z)

    extra_required <- if (!is.na(height_source)) height_source else character()
    d_landmark <- get_landmark_data(
      combined,
      census_value = s,
      focal_source_trait = damage_source,
      extra_required = extra_required
    )

    for (ep in endpoint_specs) {
      fit <- run_one_model(
        d_landmark,
        ep,
        predictors,
        census = s,
        day = day_i,
        analysis_family = "Main temporal damage",
        focal_predictor = damage_z
      )

      if (isTRUE(fit$ok)) {
        all_coefficients[[length(all_coefficients) + 1L]] <- fit$coefficients
        all_fit[[length(all_fit) + 1L]] <- fit$fit
        all_vif[[length(all_vif) + 1L]] <- fit$vif
        all_correlations[[length(all_correlations) + 1L]] <- fit$correlations

        # Main-figure adjusted trends use only the primary integrated-success model.
        if (ep$label == "Integrated reproductive success") {
          adj <- make_adjusted_trend(
            model = fit$model,
            model_data = fit$data,
            focal_predictor = damage_z,
            endpoint_label = ep$label,
            census = s,
            day = day_i,
            analysis_family = "Main temporal damage"
          )
          adj$trend[, predictor_role := "Damage"]
          adj$points[, predictor_role := "Damage"]
          primary_trends[[length(primary_trends) + 1L]] <- adj$trend
          primary_adjusted_points[[length(primary_adjusted_points) + 1L]] <- adj$points
        }
      } else {
        failed_models[[length(failed_models) + 1L]] <- data.table(
          endpoint = ep$label,
          census = s,
          day = day_i,
          analysis_family = "Main temporal damage",
          reason = fit$reason,
          n = fit$n
        )
      }
    }
  }

  # ---- B. Herbivore load S1-S3, consistently adjusted for concurrent height ----
  for (s in c("S1", "S2", "S3")) {
    row <- trait_map[census == s]
    day_i <- row$day
    herb_source <- row$herbivore_load_trait
    height_source <- row$height_trait

    herb_z <- paste0("herbivore_load_z_", s)
    height_z <- if (!is.na(height_source)) paste0("height_z_", s) else NA_character_

    predictors <- c()
    if (!is.na(height_z) && height_z %in% names(combined)) predictors <- c(predictors, height_z)
    predictors <- c(predictors, herb_z)

    extra_required <- if (!is.na(height_source)) height_source else character()
    d_landmark <- get_landmark_data(
      combined,
      census_value = s,
      focal_source_trait = herb_source,
      extra_required = extra_required
    )

    for (ep in endpoint_specs) {
      fit <- run_one_model(
        d_landmark,
        ep,
        predictors,
        census = s,
        day = day_i,
        analysis_family = "Main temporal herbivore load",
        focal_predictor = herb_z
      )

      if (isTRUE(fit$ok)) {
        all_coefficients[[length(all_coefficients) + 1L]] <- fit$coefficients
        all_fit[[length(all_fit) + 1L]] <- fit$fit
        all_vif[[length(all_vif) + 1L]] <- fit$vif
        all_correlations[[length(all_correlations) + 1L]] <- fit$correlations

        # Main-figure adjusted trends use only the primary integrated-success model.
        if (ep$label == "Integrated reproductive success") {
          adj <- make_adjusted_trend(
            model = fit$model,
            model_data = fit$data,
            focal_predictor = herb_z,
            endpoint_label = ep$label,
            census = s,
            day = day_i,
            analysis_family = "Main temporal herbivore load"
          )
          adj$trend[, predictor_role := "Herbivore load index"]
          adj$points[, predictor_role := "Herbivore load index"]
          primary_trends[[length(primary_trends) + 1L]] <- adj$trend
          primary_adjusted_points[[length(primary_adjusted_points) + 1L]] <- adj$points
        }
      } else {
        failed_models[[length(failed_models) + 1L]] <- data.table(
          endpoint = ep$label,
          census = s,
          day = day_i,
          analysis_family = "Main temporal herbivore load",
          reason = fit$reason,
          n = fit$n
        )
      }
    }
  }
}

############################
# 12. Fit JOINT S1-S3 models
############################

if (RUN_JOINT_MODELS) {
  for (s in c("S1", "S2", "S3")) {
    row <- trait_map[census == s]
    day_i <- row$day

    damage_source <- row$damage_trait
    herb_source <- row$herbivore_load_trait
    height_source <- row$height_trait

    damage_z <- paste0("damage_z_", s)
    herb_z <- paste0("herbivore_load_z_", s)
    height_z <- if (!is.na(height_source)) paste0("height_z_", s) else NA_character_

    predictors <- c()
    if (!is.na(height_z) && height_z %in% names(combined)) predictors <- c(predictors, height_z)
    predictors <- c(predictors, damage_z, herb_z)

    extra_required <- c(herb_source)
    if (!is.na(height_source)) extra_required <- c(extra_required, height_source)

    d_landmark <- get_landmark_data(
      combined,
      census_value = s,
      focal_source_trait = damage_source,
      extra_required = extra_required
    )

    for (ep in endpoint_specs) {
      fit <- run_one_model(
        d_landmark,
        ep,
        predictors,
        census = s,
        day = day_i,
        analysis_family = "Joint damage + herbivore load",
        focal_predictor = "damage_and_herbivore"
      )

      if (isTRUE(fit$ok)) {
        all_coefficients[[length(all_coefficients) + 1L]] <- fit$coefficients
        all_fit[[length(all_fit) + 1L]] <- fit$fit
        all_vif[[length(all_vif) + 1L]] <- fit$vif
        all_correlations[[length(all_correlations) + 1L]] <- fit$correlations
      } else {
        failed_models[[length(failed_models) + 1L]] <- data.table(
          endpoint = ep$label,
          census = s,
          day = day_i,
          analysis_family = "Joint damage + herbivore load",
          reason = fit$reason,
          n = fit$n
        )
      }
    }
  }
}

############################
# 13. Combine model outputs
############################

coef_dt <- rbindlist(all_coefficients, fill = TRUE)
fit_dt <- rbindlist(all_fit, fill = TRUE)
vif_dt <- rbindlist(all_vif, fill = TRUE)
cor_dt <- rbindlist(all_correlations, fill = TRUE)
failed_dt <- rbindlist(failed_models, fill = TRUE)

if (ncol(vif_dt) == 0) {
  vif_dt <- data.table(
    predictor = character(), n = integer(), VIF = numeric(),
    endpoint = character(), census = character(), day = numeric(),
    analysis_family = character(), focal_predictor = character()
  )
}
if (ncol(cor_dt) == 0) {
  cor_dt <- data.table(
    predictor_1 = character(), predictor_2 = character(), rho = numeric(),
    endpoint = character(), census = character(), day = numeric(),
    analysis_family = character(), focal_predictor = character()
  )
}
if (ncol(failed_dt) == 0) {
  failed_dt <- data.table(
    endpoint = character(), census = character(), day = numeric(),
    analysis_family = character(), reason = character(), n = integer()
  )
}

if (nrow(coef_dt) == 0) {
  stop("No models were successfully fitted. Inspect trait mapping and missingness audits.")
}

# Human-readable role for each coefficient.
coef_dt[, predictor_role := fifelse(
  grepl("^damage_z_", term),
  "Damage",
  fifelse(
    grepl("^herbivore_load_z_", term),
    "Herbivore load index",
    fifelse(grepl("^height_z_", term), "Height", fifelse(term == "(Intercept)", "Intercept", term))
  )
)]

# Identify focal coefficients in each analysis family.
coef_dt[, is_focal := FALSE]
coef_dt[
  analysis_family == "Main temporal damage" & predictor_role == "Damage",
  is_focal := TRUE
]
coef_dt[
  analysis_family == "Main temporal herbivore load" & predictor_role == "Herbivore load index",
  is_focal := TRUE
]
coef_dt[
  analysis_family == "Joint damage + herbivore load" & predictor_role %in% c("Damage", "Herbivore load index"),
  is_focal := TRUE
]

# BH correction within endpoint x analysis family for focal tests.
coef_dt[, q_BH := NA_real_]
if (APPLY_BH_FDR) {
  coef_dt[
    is_focal == TRUE,
    q_BH := p.adjust(p_value, method = "BH"),
    by = .(endpoint, analysis_family)
  ]
}

# Additional single primary-family FDR across the seven main integrated-success
# tests (Damage S1-S4 + Herbivore index S1-S3).
coef_dt[, q_BH_primary_integrated_7tests := NA_real_]
primary_idx <- which(
  coef_dt$endpoint == "Integrated reproductive success" &
    coef_dt$is_focal == TRUE &
    coef_dt$analysis_family %in% c("Main temporal damage", "Main temporal herbivore load")
)
if (length(primary_idx) > 0 && APPLY_BH_FDR) {
  coef_dt$q_BH_primary_integrated_7tests[primary_idx] <- p.adjust(
    coef_dt$p_value[primary_idx],
    method = "BH"
  )
}

fwrite(coef_dt, file.path(OUTDIR, "Table1_all_temporal_fitness_coefficients.csv"))
fwrite(fit_dt, file.path(OUTDIR, "Table2_temporal_model_fit_statistics.csv"))
fwrite(vif_dt, file.path(OUTDIR, "TableS5_temporal_model_VIF.csv"))
fwrite(cor_dt, file.path(OUTDIR, "TableS6_temporal_predictor_correlations.csv"))
fwrite(failed_dt, file.path(OUTDIR, "TableS7_failed_or_skipped_models.csv"))

# Concise main table: primary integrated-success temporal tests.
primary_integrated <- coef_dt[
  endpoint == "Integrated reproductive success" &
    is_focal == TRUE &
    analysis_family %in% c("Main temporal damage", "Main temporal herbivore load")
]

setorder(primary_integrated, analysis_family, day)
fwrite(
  primary_integrated,
  file.path(OUTDIR, "Table3_PRIMARY_integrated_success_temporal_associations.csv")
)

# Secondary decomposition table.
secondary_decomposition <- coef_dt[
  endpoint %in% c("Final survival", "Seeds among survivors") &
    is_focal == TRUE &
    analysis_family %in% c("Main temporal damage", "Main temporal herbivore load")
]

fwrite(
  secondary_decomposition,
  file.path(OUTDIR, "TableS8_secondary_survival_and_seed_decomposition.csv")
)

# Joint-model focal table.
joint_focal <- coef_dt[
  analysis_family == "Joint damage + herbivore load" &
    is_focal == TRUE
]

fwrite(
  joint_focal,
  file.path(OUTDIR, "TableS9_joint_damage_herbivore_models_S1_S3.csv")
)

############################
# 13B. Assemble model-adjusted data for the main trend figure
############################

trend_dt <- rbindlist(primary_trends, fill = TRUE)
adjusted_point_dt <- rbindlist(primary_adjusted_points, fill = TRUE)

if (nrow(trend_dt) == 0L || nrow(adjusted_point_dt) == 0L) {
  stop(
    "No primary adjusted trend data were generated. ",
    "Inspect failed/skipped models and trait mapping."
  )
}

trend_dt[, census := factor(census, levels = CENSUS_LEVELS)]
adjusted_point_dt[, census := factor(census, levels = CENSUS_LEVELS)]

fwrite(
  trend_dt,
  file.path(OUTDIR, "TableS11_primary_adjusted_trend_curves.csv")
)
fwrite(
  adjusted_point_dt,
  file.path(OUTDIR, "TableS12_primary_adjusted_individual_points.csv")
)

############################
# 14. Model sample-size / landmark summary
############################

sample_size_summary <- fit_dt[, .(
  endpoint,
  analysis_family,
  census,
  day,
  focal_predictor,
  n,
  n_events
)]

setorder(sample_size_summary, endpoint, analysis_family, day)
fwrite(
  sample_size_summary,
  file.path(OUTDIR, "TableS10_model_sample_sizes_by_census.csv")
)

############################
# 15. MAIN Figure 4: model-adjusted temporal trends
############################

# IMPORTANT:
# Points are not raw y-vs-x scatter points. They are model-adjusted individual
# responses: each plant's model residual is added to the fitted value expected
# at its focal-predictor value while standardized height is held at 0.
# Therefore the points, fitted line, and 95% CI all correspond to the SAME
# height-adjusted model.

damage_points <- adjusted_point_dt[
  predictor_role == "Damage" &
    census %in% c("S1", "S2", "S3", "S4")
]
damage_trend <- trend_dt[
  predictor_role == "Damage" &
    census %in% c("S1", "S2", "S3", "S4")
]

damage_points[, census_label := factor(
  paste0(as.character(census), "  (", day, " d)"),
  levels = paste0(
    c("S1", "S2", "S3", "S4"), "  (",
    CENSUS_DAY[c("S1", "S2", "S3", "S4")], " d)"
  )
)]
damage_trend[, census_label := factor(
  paste0(as.character(census), "  (", day, " d)"),
  levels = levels(damage_points$census_label)
)]

p_damage_trend <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    linetype = 2,
    color = "grey65"
  ) +
  geom_point(
    data = damage_points,
    aes(x = focal_value, y = adjusted_outcome),
    size = TREND_POINT_SIZE,
    alpha = TREND_POINT_ALPHA
  ) +
  geom_ribbon(
    data = damage_trend,
    aes(
      x = focal_value,
      ymin = conf_low,
      ymax = conf_high
    ),
    alpha = TREND_RIBBON_ALPHA,
    linewidth = 0
  ) +
  geom_line(
    data = damage_trend,
    aes(x = focal_value, y = predicted),
    linewidth = TREND_LINEWIDTH
  ) +
  facet_wrap(
    ~ census_label,
    nrow = 1,
    scales = "free_x"
  ) +
  labs(
    x = "Foliar damage (SD within sampling period)",
    y = "Adjusted integrated reproductive success (SD)",
    title = "Foliar damage"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

herb_points <- adjusted_point_dt[
  predictor_role == "Herbivore load index" &
    census %in% c("S1", "S2", "S3")
]
herb_trend <- trend_dt[
  predictor_role == "Herbivore load index" &
    census %in% c("S1", "S2", "S3")
]

herb_points[, census_label := factor(
  paste0(as.character(census), "  (", day, " d)"),
  levels = paste0(
    c("S1", "S2", "S3"), "  (",
    CENSUS_DAY[c("S1", "S2", "S3")], " d)"
  )
)]
herb_trend[, census_label := factor(
  paste0(as.character(census), "  (", day, " d)"),
  levels = levels(herb_points$census_label)
)]

p_herb_trend <- ggplot() +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    linetype = 2,
    color = "grey65"
  ) +
  geom_point(
    data = herb_points,
    aes(x = focal_value, y = adjusted_outcome),
    size = TREND_POINT_SIZE,
    alpha = TREND_POINT_ALPHA
  ) +
  geom_ribbon(
    data = herb_trend,
    aes(
      x = focal_value,
      ymin = conf_low,
      ymax = conf_high
    ),
    alpha = TREND_RIBBON_ALPHA,
    linewidth = 0
  ) +
  geom_line(
    data = herb_trend,
    aes(x = focal_value, y = predicted),
    linewidth = TREND_LINEWIDTH
  ) +
  facet_wrap(
    ~ census_label,
    nrow = 1,
    scales = "free_x"
  ) +
  labs(
    x = "Herbivore load index (SD within sampling period)",
    y = "Adjusted integrated reproductive success (SD)",
    title = "Herbivore load index"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

# Main publication figure:
# Panel A = damage trends S1-S4
# Panel B = herbivore-load trends S1-S3
p_main_trends <- p_damage_trend / p_herb_trend
p_main_trends <- p_main_trends + plot_annotation(
  title = "Temporal phenotypic associations of herbivory with reproductive success",
  subtitle = paste0(
    "Lines and 95% confidence bands are predictions from height-adjusted models; ",
    "points are individual model-adjusted responses. ",
    "Integrated reproductive success combines day-75 survival and observed ln(1 + seeds)."
  ),
  tag_levels = "A"
)

save_plot_pdf(
  p_main_trends,
  "Figure4_MAIN_adjusted_temporal_trends",
  width = 12.8,
  height = 8.2
)

save_plot_pdf(
  p_damage_trend,
  "Figure4A_adjusted_damage_trends",
  width = 12.2,
  height = 4.2
)

save_plot_pdf(
  p_herb_trend,
  "Figure4B_adjusted_herbivore_load_trends",
  width = 9.5,
  height = 4.2
)

############################
# 15B. SUPPLEMENTARY coefficient summary
############################

# Retain the compact coefficient plot as the statistical summary.
# This is moved to the Supplement because the adjusted trend figure is easier
# to interpret biologically in the main text.

plot_primary <- copy(primary_integrated)
plot_primary <- plot_primary[
  predictor_role %in% c("Damage", "Herbivore load index")
]

p_coef_damage <- ggplot(
  plot_primary[predictor_role == "Damage"],
  aes(x = day, y = estimate)
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    linetype = 2,
    color = "grey45"
  ) +
  geom_errorbar(
    aes(ymin = conf_low, ymax = conf_high),
    width = 2,
    linewidth = PLOT_LINEWIDTH
  ) +
  geom_point(size = PLOT_POINT_SIZE) +
  scale_x_continuous(
    breaks = CENSUS_DAY[c("S1", "S2", "S3", "S4")],
    labels = paste0(
      c("S1", "S2", "S3", "S4"), "\n",
      CENSUS_DAY[c("S1", "S2", "S3", "S4")], " d"
    )
  ) +
  labs(
    x = "Sampling period",
    y = "Standardized coefficient (95% CI)",
    title = "Foliar damage"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

p_coef_herb <- ggplot(
  plot_primary[predictor_role == "Herbivore load index"],
  aes(x = day, y = estimate)
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    linetype = 2,
    color = "grey45"
  ) +
  geom_errorbar(
    aes(ymin = conf_low, ymax = conf_high),
    width = 2,
    linewidth = PLOT_LINEWIDTH
  ) +
  geom_point(size = PLOT_POINT_SIZE) +
  scale_x_continuous(
    breaks = CENSUS_DAY[c("S1", "S2", "S3")],
    labels = paste0(
      c("S1", "S2", "S3"), "\n",
      CENSUS_DAY[c("S1", "S2", "S3")], " d"
    )
  ) +
  labs(
    x = "Sampling period",
    y = "Standardized coefficient (95% CI)",
    title = "Herbivore load index"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

p_coef_main <- p_coef_damage | p_coef_herb
p_coef_main <- p_coef_main + plot_annotation(
  title = "Standardized temporal associations with integrated reproductive success",
  subtitle = "Coefficients represent a one-SD increase in the focal predictor after adjustment for plant height.",
  tag_levels = "A"
)

save_plot_pdf(
  p_coef_main,
  "FigureS_primary_temporal_coefficient_summary",
  width = 11.5,
  height = 5.8
)

############################
# 16. Secondary decomposition figure
############################

plot_secondary <- copy(secondary_decomposition)
plot_secondary <- plot_secondary[predictor_role %in% c("Damage", "Herbivore load index")]

if (nrow(plot_secondary) > 0) {
  # For survival, plot log-odds coefficient so the null remains 0 and is
  # directly comparable in sign with Gaussian standardized coefficients.
  p_secondary <- ggplot(
    plot_secondary,
    aes(x = day, y = estimate, group = predictor_role)
  ) +
    geom_hline(yintercept = 0, linewidth = 0.45, linetype = 2, color = "grey45") +
    geom_errorbar(
      aes(ymin = conf_low, ymax = conf_high),
      width = 1.6,
      linewidth = 0.6
    ) +
    geom_point(size = 2.8) +
    facet_grid(endpoint ~ predictor_role, scales = "free_x") +
    scale_x_continuous(breaks = CENSUS_DAY) +
    labs(
      x = "Days after initial census",
      y = "Model coefficient",
      title = "Secondary decomposition of temporal fitness associations",
      subtitle = "Survival coefficients are log-odds; seed-production coefficients are standardized Gaussian effects"
    ) +
    theme_classic(base_size = 10.5, base_family = "sans") +
    theme(
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(color = "black")
    )

  save_plot_pdf(
    p_secondary,
    "FigureS_temporal_survival_and_seed_decomposition",
    width = 10.5,
    height = 7.5
  )
}

############################
# 17. Joint-model figure S1-S3
############################

if (nrow(joint_focal) > 0) {
  plot_joint <- copy(joint_focal)
  plot_joint[, predictor_role := factor(
    predictor_role,
    levels = c("Damage", "Herbivore load index")
  )]

  p_joint <- ggplot(
    plot_joint,
    aes(x = day, y = estimate, shape = predictor_role)
  ) +
    geom_hline(yintercept = 0, linewidth = 0.45, linetype = 2, color = "grey45") +
    geom_errorbar(
      aes(ymin = conf_low, ymax = conf_high),
      width = 1.5,
      linewidth = 0.55,
      position = position_dodge(width = 2)
    ) +
    geom_point(
      size = 2.8,
      position = position_dodge(width = 2)
    ) +
    facet_wrap(~ endpoint, scales = "free_y") +
    scale_x_continuous(
      breaks = CENSUS_DAY[c("S1", "S2", "S3")]
    ) +
    labs(
      x = "Days after initial census",
      y = "Adjusted model coefficient",
      shape = NULL,
      title = "Joint temporal models of damage and herbivore load",
      subtitle = "S1-S3 models include concurrent height, damage, and herbivore load index simultaneously"
    ) +
    theme_classic(base_size = 10.5, base_family = "sans") +
    theme(
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      legend.position = "top"
    )

  save_plot_pdf(
    p_joint,
    "FigureS_joint_damage_herbivore_models_S1_S3",
    width = 10.5,
    height = 5.8
  )
}

############################
# 18. Export analysis-ready individual-level data
############################

analysis_columns <- c(
  "genotypes_ids",
  "survival_binary",
  "seed_observed",
  "seed_integrated_raw",
  "seed_integrated_analysis_raw",
  "seed_integrated_z",
  "seed_survivor_analysis_raw",
  "seed_survivor_z"
)

for (s in CENSUS_LEVELS) {
  analysis_columns <- c(
    analysis_columns,
    paste0("alive_at_", s),
    paste0("height_z_", s),
    paste0("damage_z_", s)
  )
  if (s %in% c("S1", "S2", "S3")) {
    analysis_columns <- c(analysis_columns, paste0("herbivore_load_z_", s))
  }
}

analysis_columns <- intersect(unique(analysis_columns), names(combined))

fwrite(
  combined[, ..analysis_columns],
  file.path(OUTDIR, "TableS11_individual_temporal_analysis_data.csv")
)

############################
# 19. Interpretation and methods notes
############################

interpretation_notes <- c(
  "STEP 8 REVISED: TEMPORAL FITNESS ANALYSIS",
  "",
  "PRIMARY QUESTION",
  "Do damage and herbivore load index show different associations with eventual reproductive success at different stages of plant development?",
  "",
  "INTEGRATED REPRODUCTIVE SUCCESS",
  "This endpoint combines mortality and reproduction into one observed outcome.",
  "Plants that died before reproduction are assigned 0 seeds on the raw scale.",
  "Survivors retain their observed seed count.",
  "Survivors with missing seed counts remain missing; they are NOT changed to 0.",
  paste0("The analytical response is ", outcome_transform_label, " followed by standardization."),
  "The zero assignment occurs BEFORE transformation and centering/scaling.",
  "Therefore, after z-standardization a dead plant will usually have a negative standardized value; this does not mean that its biological fitness was assigned a negative value. Its raw reproductive success remains exactly 0.",
  "",
  "TIMING / LANDMARK PRINCIPLE",
  "A time-specific predictor is defined only for plants alive and observable at that census.",
  "A plant that died before S3 must not enter an S3 survival or reproductive-success model with a post-mortality placeholder such as damage=0.",
  "If explicit alive-at-census indicators are supplied, models require alive_at_t = 1.",
  "If no explicit indicators are supplied, the script requires the focal measurement to be observed and warns that numeric post-mortality placeholders cannot be detected automatically.",
  "Observed 100% damage is retained because complete defoliation was scored independently of death.",
  "Death required the plant to be dried/dead; a severely defoliated plant could remain alive and regrow.",
  "Numeric 0 values entered solely because a plant was already dead are not valid zero-damage observations; use explicit alive-at-census indicators whenever such placeholders can be identified.",
  "S4/day 60 precedes the day-75 survival endpoint and can be used in survival/integrated-success models.",
  "S5/day 75 is contemporaneous with final survival and is excluded from final-survival and integrated-success models.",
  "Inspect TableS4_survival_timing_landmark_audit.csv before interpreting survival models.",
  "If FINAL_SURVIVAL_ASSESSMENT_DAY is supplied, the script skips survival models whose predictor census is not strictly earlier than that endpoint.",
  "",
  "MAIN TEMPORAL MODELS",
  "Damage S1-S5: endpoint ~ concurrent height + damage.",
  "Herbivore load index S1-S3: endpoint ~ concurrent height + herbivore load index.",
  "These are recommended for the main temporal figure because the adjustment set remains consistent within each focal predictor across censuses.",
  "",
  "JOINT S1-S3 MODELS",
  "Endpoint ~ concurrent height + damage + herbivore load index.",
  "These models test whether damage and herbivore abundance show independent phenotypic associations after mutual adjustment.",
  "",
  "INTERPRETATION",
  "All predictors are standardized within census, so coefficients refer to a one-SD increase at that census.",
  "Main Figure 4 shows model-adjusted individual responses and fitted trends rather than only coefficient estimates.",
  "For the main Gaussian trend plots, standardized height is held at 0 (its reference mean), and each adjusted point equals the height-adjusted fitted value plus that individual's model residual.",
  "Integrated-success and conditional-seed outcomes use a fixed global standardization reference, facilitating comparison of standardized coefficients across censuses.",
  "The analyses are associational, not causal, and should not be called formal tests of tolerance.",
  "Later-census analyses are conditional on plants having survived/been observable to that census; this is inherent to temporally explicit landmark analyses and should be stated in the Methods."
)

writeLines(
  interpretation_notes,
  con = file.path(OUTDIR, "STEP8_temporal_analysis_interpretation_notes.txt")
)

############################
# 20. Session info and manifest
############################

capture.output(
  sessionInfo(),
  file = file.path(OUTDIR, "STEP8_sessionInfo.txt")
)

files_out <- list.files(OUTDIR, full.names = TRUE)
manifest <- data.table(
  file = basename(files_out),
  path = files_out,
  size_bytes = file.info(files_out)$size
)
fwrite(manifest, file.path(OUTDIR, "STEP8_output_manifest.csv"))

############################
# 21. Console summary
############################

cat("\n############################################################\n")
cat("STEP 8 TEMPORAL FITNESS ANALYSIS FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n", sep = "")
cat("Detected fitness traits:\n")
cat("  Final survival: ", survival_trait, "\n", sep = "")
cat("  Raw seed count: ", seed_trait, "\n\n", sep = "")

cat("Resolved repeated traits:\n")
print(trait_map)
cat("\n")

cat("PRIMARY outputs:\n")
cat("  Table3_PRIMARY_integrated_success_temporal_associations.csv\n")
cat("  Figure4_MAIN_adjusted_temporal_trends.pdf\n")
cat("  Figure4A_adjusted_damage_trends.pdf\n")
cat("  Figure4B_adjusted_herbivore_load_trends.pdf\n")
cat("  FigureS_primary_temporal_coefficient_summary.pdf\n\n")

cat("IMPORTANT AUDITS TO INSPECT BEFORE INTERPRETATION:\n")
cat("  STEP8_dead_plant_seed_audit.csv\n")
cat("  TableS2_resolved_temporal_trait_map.csv\n")
cat("  TableS4_survival_timing_landmark_audit.csv\n")
cat("  TableS10_model_sample_sizes_by_census.csv\n\n")

if (all(is.na(trait_map$alive_trait))) {
  cat("WARNING: no explicit alive-at-census variables were supplied.\n")
  cat("Confirm that post-mortality measurements were stored as NA, not 0,\n")
  cat("before interpreting survival or later-census integrated-success models.\n\n")
}

cat("Interpretation: these are temporal phenotypic associations, not causal effects.\n")
cat("############################################################\n")
