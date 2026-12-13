############################################################
# STEP 9 ONLY
# Conditional models for priority QTL modules
# Trend-only figures + 95% confidence intervals + P-values
#
# This script does NOT rerun QTL mapping.
# It uses:
#   1. Step 3 module genotype-phenotype database
#   2. Step 7 priority interpretation table
#
# PURPOSE OF THE CONDITIONAL MODELS
# ---------------------------------
# These are secondary, hypothesis-generating analyses asking:
#
#   Does module genotype remain associated with an outcome after
#   accounting for a biologically related trait (the "mediator")?
#
# Examples:
#   damage ~ genotype + herbivore pressure
#   herbivore pressure ~ genotype + chemistry
#   herbivore pressure ~ genotype + growth
#   fitness ~ genotype + chemistry
#
# IMPORTANT CAUSAL CAUTION
# ------------------------
# A smaller genotype coefficient after adding the mediator is
# consistent with attenuation through that trait, but it does not
# prove causal mediation. These models are adjusted associations.
# Causal mediation would additionally require defensible temporal
# ordering and assumptions about unmeasured confounding.
#
# FIGURES
# -------
# Default figures contain:
#   - no individual observation circles
#   - one fitted line for each genotype (AA, AB, BB)
#   - genotype-coloured 95% confidence bands
#   - P-values for:
#       * any mediator-outcome trend after genotype
#       * differences among genotype-specific slopes
#       * genotype after accounting for the mediator
#   - genotype-specific slope estimates and P-values in the caption
############################################################

required_pkgs <- c("data.table", "ggplot2")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(data.table)
library(ggplot2)

############################################################
# 1. Paths
############################################################

ROOT_DIR <- getwd()

STEP3_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP3_module_genotypes"
)

STEP7_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP7_priority_interpretation"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP9_conditional_models_TRENDS_ONLY"
)
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

PLOT_DIR <- file.path(OUTDIR, "01_conditional_model_trends")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

PRIORITY_FILE <- file.path(
  STEP7_DIR,
  "STEP7_priority_interpretation_TABLE.csv"
)

############################################################
# 2. User settings
############################################################

MIN_N_MODEL <- 20
MIN_GENOTYPE_CLASSES <- 2

# Requested appearance
SHOW_RAW_POINTS <- FALSE
SHOW_CONFIDENCE_BANDS <- TRUE
CONFIDENCE_LEVEL <- 0.95

# Export settings
# Individual PDFs are safest. PNG and multipage output are optional.
SAVE_INDIVIDUAL_PDF <- TRUE
SAVE_INDIVIDUAL_PNG <- FALSE
SAVE_MULTIPAGE_PDF <- FALSE

# P-values in the plots:
# FALSE = raw P-values; TRUE = global Benjamini-Hochberg P-values.
# Both raw and adjusted P-values are always exported to CSV.
DISPLAY_ADJUSTED_P <- FALSE
P_ADJUST_METHOD <- "BH"

A_ALLELE_ORIGIN <- paste(
  "A = Teotihuacan allele, low tropane-alkaloid parent"
)

B_ALLELE_ORIGIN <- paste(
  "B = Ticuman allele, high tropane-alkaloid parent"
)

############################################################
# 3. Helper functions
############################################################

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

format_p <- function(x, digits = 2) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) {
    return("NA")
  }
  if (x < 0.001) {
    return(formatC(x, format = "e", digits = digits))
  }
  formatC(x, format = "f", digits = 3)
}

format_num <- function(x, digits = 2) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) {
    return("NA")
  }
  sprintf(paste0("%.", digits, "f"), x)
}

safe_nested_p <- function(reduced_fit, full_fit) {
  out <- tryCatch(
    anova(reduced_fit, full_fit),
    error = function(e) NULL
  )

  if (is.null(out) || nrow(out) < 2) {
    return(NA_real_)
  }

  p_col <- grep("^Pr\\(", names(out), value = TRUE)
  if (length(p_col) == 0) {
    return(NA_real_)
  }

  as.numeric(out[[p_col[1]]][2])
}

safe_r2 <- function(fit) {
  tryCatch(
    as.numeric(summary(fit)$r.squared),
    error = function(e) NA_real_
  )
}

safe_adjust <- function(x, method = "BH") {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  if (any(ok)) {
    out[ok] <- p.adjust(x[ok], method = method)
  }
  out
}

extract_simple_slopes <- function(fit, metadata) {
  genotype_levels <- fit$xlevels$module_genotype

  if (is.null(genotype_levels) || length(genotype_levels) == 0) {
    return(data.table())
  }

  beta <- coef(fit)
  vc <- vcov(fit)
  residual_df <- df.residual(fit)

  slope_rows <- lapply(genotype_levels, function(genotype_i) {
    nd0 <- data.frame(
      mediator_z = 0,
      module_genotype = factor(
        genotype_i,
        levels = genotype_levels
      )
    )

    nd1 <- nd0
    nd1$mediator_z <- 1

    mm0 <- model.matrix(
      delete.response(terms(fit)),
      data = nd0,
      contrasts.arg = fit$contrasts,
      xlev = fit$xlevels
    )

    mm1 <- model.matrix(
      delete.response(terms(fit)),
      data = nd1,
      contrasts.arg = fit$contrasts,
      xlev = fit$xlevels
    )

    contrast <- setNames(rep(0, length(beta)), names(beta))
    common_names <- intersect(colnames(mm1), names(contrast))
    contrast[common_names] <-
      mm1[1, common_names] - mm0[1, common_names]

    active_coefficients <- which(abs(contrast) > 0)

    estimable <- (
      length(active_coefficients) > 0 &&
        all(is.finite(beta[active_coefficients])) &&
        all(is.finite(vc[
          active_coefficients,
          active_coefficients,
          drop = FALSE
        ]))
    )

    if (!estimable) {
      slope <- NA_real_
      slope_se <- NA_real_
      t_value <- NA_real_
      p_value <- NA_real_
      lower_ci <- NA_real_
      upper_ci <- NA_real_
    } else {
      active_contrast <- contrast[active_coefficients]
      active_beta <- beta[active_coefficients]
      active_vc <- vc[
        active_coefficients,
        active_coefficients,
        drop = FALSE
      ]

      slope <- as.numeric(sum(active_contrast * active_beta))
      slope_var <- as.numeric(
        t(active_contrast) %*% active_vc %*% active_contrast
      )
      slope_se <- ifelse(
        is.finite(slope_var) && slope_var >= 0,
        sqrt(slope_var),
        NA_real_
      )
      t_value <- slope / slope_se
      p_value <- 2 * pt(
        abs(t_value),
        df = residual_df,
        lower.tail = FALSE
      )
      critical_t <- qt(
        1 - (1 - CONFIDENCE_LEVEL) / 2,
        df = residual_df
      )
      lower_ci <- slope - critical_t * slope_se
      upper_ci <- slope + critical_t * slope_se
    }

    data.table(
      cluster_id = metadata$cluster_id,
      outcome_trait = metadata$outcome_trait,
      mediator_trait = metadata$mediator_trait,
      model_family = metadata$model_family,
      module_genotype = genotype_i,
      slope = slope,
      slope_se = slope_se,
      lower_ci = lower_ci,
      upper_ci = upper_ci,
      residual_df = residual_df,
      t_value = t_value,
      p_slope = p_value
    )
  })

  rbindlist(slope_rows, fill = TRUE)
}

make_prediction_grid <- function(fit, model_data) {
  genotype_levels <- levels(model_data$module_genotype)

  pred_list <- lapply(genotype_levels, function(genotype_i) {
    observed_x <- model_data[
      module_genotype == genotype_i,
      mediator_z
    ]

    observed_x <- observed_x[is.finite(observed_x)]

    if (length(observed_x) < 2 || diff(range(observed_x)) == 0) {
      return(NULL)
    }

    newdata <- data.frame(
      mediator_z = seq(
        min(observed_x),
        max(observed_x),
        length.out = 120
      ),
      module_genotype = factor(
        genotype_i,
        levels = genotype_levels
      )
    )

    prediction <- tryCatch(
      predict(
        fit,
        newdata = newdata,
        interval = "confidence",
        level = CONFIDENCE_LEVEL
      ),
      error = function(e) NULL
    )

    if (is.null(prediction)) {
      return(NULL)
    }

    data.table(
      mediator_z = newdata$mediator_z,
      module_genotype = newdata$module_genotype,
      fitted = prediction[, "fit"],
      lower_ci = prediction[, "lwr"],
      upper_ci = prediction[, "upr"]
    )
  })

  rbindlist(pred_list, fill = TRUE)
}

predict_genotype_means <- function(fit) {
  genotype_levels <- fit$xlevels$module_genotype

  if (is.null(genotype_levels)) {
    return(data.table(
      module_genotype = character(),
      predicted = numeric()
    ))
  }

  newdata <- data.frame(
    module_genotype = factor(
      genotype_levels,
      levels = genotype_levels
    )
  )

  if ("mediator_z" %in% all.vars(formula(fit))) {
    newdata$mediator_z <- 0
  }

  prediction <- tryCatch(
    predict(fit, newdata = newdata),
    error = function(e) rep(NA_real_, nrow(newdata))
  )

  data.table(
    module_genotype = genotype_levels,
    predicted = as.numeric(prediction)
  )
}

get_BB_minus_AA <- function(prediction_dt) {
  if (!all(c("AA", "BB") %in% prediction_dt$module_genotype)) {
    return(NA_real_)
  }

  prediction_dt[
    module_genotype == "BB",
    predicted
  ][1] -
    prediction_dt[
      module_genotype == "AA",
      predicted
    ][1]
}

safe_ggsave <- function(filename, plot, width, height, dpi = NULL) {
  extension <- tools::file_ext(filename)
  temporary_file <- tempfile(fileext = paste0(".", extension))

  save_ok <- tryCatch(
    {
      if (is.null(dpi)) {
        ggsave(
          filename = temporary_file,
          plot = plot,
          width = width,
          height = height,
          limitsize = FALSE
        )
      } else {
        ggsave(
          filename = temporary_file,
          plot = plot,
          width = width,
          height = height,
          dpi = dpi,
          limitsize = FALSE
        )
      }
      TRUE
    },
    error = function(e) {
      warning(
        "Could not render ",
        basename(filename),
        ": ",
        conditionMessage(e)
      )
      FALSE
    }
  )

  if (!save_ok) {
    unlink(temporary_file)
    return(invisible(FALSE))
  }

  copy_ok <- file.copy(
    temporary_file,
    filename,
    overwrite = TRUE
  )

  if (!copy_ok) {
    recovered_file <- file.path(
      dirname(filename),
      paste0(
        "_RECOVERED_",
        format(Sys.time(), "%Y%m%d_%H%M%S"),
        "_",
        basename(filename)
      )
    )

    copy_ok <- file.copy(
      temporary_file,
      recovered_file,
      overwrite = FALSE
    )

    warning(
      "The requested output file may be open or locked. ",
      "A recovered copy was attempted at: ",
      recovered_file
    )
  }

  unlink(temporary_file)
  invisible(copy_ok)
}

############################################################
# 4. Input file checks
############################################################

needed_files <- c(LONG_FILE, PRIORITY_FILE)

file_check <- data.table(
  file = needed_files,
  exists = file.exists(needed_files),
  size_bytes = ifelse(
    file.exists(needed_files),
    file.info(needed_files)$size,
    NA_real_
  )
)

file_check[, status := fifelse(
  exists & size_bytes > 0,
  "OK",
  fifelse(exists & size_bytes == 0, "EMPTY", "MISSING")
)]

fwrite(
  file_check,
  file.path(OUTDIR, "STEP9_file_check.csv")
)

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop(
    "Some Step 9 input files are missing or empty. ",
    "Check STEP9_file_check.csv"
  )
}

############################################################
# 5. Read and clean inputs
############################################################

dt_long <- fread(LONG_FILE)
priority <- fread(PRIORITY_FILE)

required_long_columns <- c(
  "genotypes_ids",
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "module_genotype",
  "raw_trait",
  "trait_class",
  "phenotype_z"
)

missing_long_columns <- setdiff(
  required_long_columns,
  names(dt_long)
)

if (length(missing_long_columns) > 0) {
  stop(
    "Missing columns in Step 3 long file: ",
    paste(missing_long_columns, collapse = ", ")
  )
}

dt_long[, genotypes_ids := as.character(genotypes_ids)]
dt_long[, cluster_id := as.character(cluster_id)]
dt_long[, chr := as.character(chr)]
dt_long[, raw_trait := as.character(raw_trait)]
dt_long[, trait_class := as.character(trait_class)]
dt_long[, module_type := as.character(module_type)]
dt_long[, module_genotype := as.character(module_genotype)]
dt_long[, phenotype_z := as.numeric(phenotype_z)]
dt_long[, region_start_cm := as.numeric(region_start_cm)]
dt_long[, region_end_cm := as.numeric(region_end_cm)]

dt_long <- dt_long[
  module_genotype %in% c("AA", "AB", "BB") &
    is.finite(phenotype_z)
]

dt_long[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]

priority[, cluster_id := as.character(cluster_id)]

############################################################
# 6. Build wide z-score database
############################################################

wide_z <- dcast(
  dt_long,
  genotypes_ids +
    cluster_id +
    chr +
    region_start_cm +
    region_end_cm +
    module_type +
    module_genotype ~ raw_trait,
  value.var = "phenotype_z",
  fun.aggregate = mean,
  fill = NA_real_
)

############################################################
# 7. Define the conditional-model plan
############################################################

model_plan <- rbindlist(
  list(
    data.table(
      cluster_id = "TOPREGION_5",
      outcome_trait = "dam4_logit",
      mediator_trait = "log1p_larva_ld_45",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Does TOPREGION_5 genotype remain associated with late",
        "damage after accounting for larval pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_5",
      outcome_trait = "dam4_logit",
      mediator_trait = "log1p_adult_ld_45",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Does TOPREGION_5 genotype remain associated with late",
        "damage after accounting for adult pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_5",
      outcome_trait = "damage_AUC_logit",
      mediator_trait = "log1p_larva_ld_45",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Does TOPREGION_5 genotype remain associated with cumulative",
        "damage after accounting for larval pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_5",
      outcome_trait = "damage_AUC_logit",
      mediator_trait = "log1p_adult_ld_45",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Does TOPREGION_5 genotype remain associated with cumulative",
        "damage after accounting for adult pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_23",
      outcome_trait = "dam1_logit",
      mediator_trait = "log1p_larva_ld_30",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Is the TOPREGION_23 association with early damage attenuated",
        "after accounting for larval pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_23",
      outcome_trait = "dam1_logit",
      mediator_trait = "herbivore_pressure_30_zmean",
      model_family = "damage_given_herbivores",
      biological_question = paste(
        "Is the TOPREGION_23 association with early damage attenuated",
        "after accounting for overall herbivore pressure?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_3",
      outcome_trait = "log1p_cluster_ld_30",
      mediator_trait =
        "log1p_ratio_3_hydroxy_6_tigloyloxytropane",
      model_family = "herbivores_given_chemistry",
      biological_question = paste(
        "Is the TOPREGION_3 association with herbivore clustering",
        "attenuated after accounting for",
        "3-hydroxy-6-tigloyloxytropane?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_3",
      outcome_trait = "log1p_cluster_ld_30",
      mediator_trait = "log1p_Ratio_anisodamine",
      model_family = "herbivores_given_chemistry",
      biological_question = paste(
        "Is the TOPREGION_3 association with herbivore clustering",
        "attenuated after accounting for anisodamine?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_8",
      outcome_trait = "log1p_adult_ts_30",
      mediator_trait = "alt2",
      model_family = "herbivores_given_growth",
      biological_question = paste(
        "Is the TOPREGION_8 association with adult herbivore pressure",
        "attenuated after accounting for plant size/growth alt2?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_8",
      outcome_trait = "log1p_adult_ts_30",
      mediator_trait = "alt3",
      model_family = "herbivores_given_growth",
      biological_question = paste(
        "Is the TOPREGION_8 association with adult herbivore pressure",
        "attenuated after accounting for plant size/growth alt3?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_12",
      outcome_trait = "wi_fitness",
      mediator_trait = "log1p_ratio_pyrroline",
      model_family = "fitness_given_chemistry",
      biological_question = paste(
        "Is the TOPREGION_12 association with fitness attenuated",
        "after accounting for pyrroline chemistry?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_20",
      outcome_trait = "log1p_adult_ld_15",
      mediator_trait = "log1p_ratio_atropine",
      model_family = "herbivores_given_chemistry",
      biological_question = paste(
        "Is the TOPREGION_20 association with adult herbivore pressure",
        "attenuated after accounting for atropine?"
      )
    ),
    data.table(
      cluster_id = "TOPREGION_20",
      outcome_trait = "log1p_adult_ts_15",
      mediator_trait = "log1p_ratio_atropine",
      model_family = "herbivores_given_chemistry",
      biological_question = paste(
        "Is the TOPREGION_20 association with time-series adult",
        "herbivore pressure attenuated after accounting for atropine?"
      )
    )
  ),
  fill = TRUE
)

############################################################
# 8. Identify models with available data
############################################################

model_plan[, outcome_available := outcome_trait %in% names(wide_z)]
model_plan[, mediator_available := mediator_trait %in% names(wide_z)]
model_plan[, module_available := cluster_id %in% unique(wide_z$cluster_id)]

fwrite(
  model_plan,
  file.path(OUTDIR, "STEP9_conditional_model_PLAN.csv")
)

model_plan_run <- model_plan[
  module_available &
    outcome_available &
    mediator_available
]

if (nrow(model_plan_run) == 0) {
  stop(
    "No conditional models can be run. ",
    "Check STEP9_conditional_model_PLAN.csv"
  )
}

############################################################
# 9. Prepare one model dataset
############################################################

prepare_model_data <- function(plan_row) {
  module_i <- plan_row$cluster_id
  outcome_i <- plan_row$outcome_trait
  mediator_i <- plan_row$mediator_trait

  sub <- wide_z[cluster_id == module_i]

  if (nrow(sub) == 0) {
    return(data.table())
  }

  model_data <- data.table(
    genotypes_ids = sub$genotypes_ids,
    cluster_id = sub$cluster_id,
    chr = sub$chr,
    region_start_cm = sub$region_start_cm,
    region_end_cm = sub$region_end_cm,
    module_type = sub$module_type,
    module_genotype = sub$module_genotype,
    y_z = sub[[outcome_i]],
    mediator_z = sub[[mediator_i]]
  )

  model_data <- model_data[
    is.finite(y_z) &
      is.finite(mediator_z) &
      !is.na(module_genotype)
  ]

  model_data[, module_genotype := droplevels(factor(
    module_genotype,
    levels = c("AA", "AB", "BB")
  ))]

  model_data
}

############################################################
# 10. Fit one conditional model
############################################################

run_one_conditional_model <- function(plan_row) {
  module_i <- plan_row$cluster_id
  outcome_i <- plan_row$outcome_trait
  mediator_i <- plan_row$mediator_trait

  model_data <- prepare_model_data(plan_row)

  n_total <- nrow(model_data)
  n_AA <- sum(model_data$module_genotype == "AA")
  n_AB <- sum(model_data$module_genotype == "AB")
  n_BB <- sum(model_data$module_genotype == "BB")
  n_genotype_classes <- uniqueN(model_data$module_genotype)

  common_metadata <- list(
    cluster_id = module_i,
    outcome_trait = outcome_i,
    mediator_trait = mediator_i,
    model_family = plan_row$model_family
  )

  status_row <- function(status) {
    data.table(
      cluster_id = module_i,
      outcome_trait = outcome_i,
      mediator_trait = mediator_i,
      model_family = plan_row$model_family,
      biological_question = plan_row$biological_question,
      model_status = status,
      n_complete = n_total,
      n_AA = n_AA,
      n_AB = n_AB,
      n_BB = n_BB,
      n_genotype_classes = n_genotype_classes,
      p_genotype_unadjusted = NA_real_,
      p_genotype_given_mediator = NA_real_,
      p_mediator_given_genotype = NA_real_,
      p_any_trend_given_genotype = NA_real_,
      p_interaction = NA_real_,
      r2_genotype_only = NA_real_,
      r2_mediator_only = NA_real_,
      r2_additive = NA_real_,
      r2_interaction = NA_real_,
      unadjusted_BB_minus_AA = NA_real_,
      adjusted_BB_minus_AA = NA_real_,
      attenuation_percent = NA_real_,
      interpretation = NA_character_
    )
  }

  if (n_total < MIN_N_MODEL) {
    return(list(
      summary = status_row("too_few_complete_observations"),
      slopes = data.table()
    ))
  }

  if (n_genotype_classes < MIN_GENOTYPE_CLASSES) {
    return(list(
      summary = status_row("too_few_genotype_classes"),
      slopes = data.table()
    ))
  }

  if (
    sd(model_data$y_z, na.rm = TRUE) == 0 ||
      sd(model_data$mediator_z, na.rm = TRUE) == 0
  ) {
    return(list(
      summary = status_row("zero_variance"),
      slopes = data.table()
    ))
  }

  # Nested linear models
  m_null <- lm(y_z ~ 1, data = model_data)
  m_genotype <- lm(y_z ~ module_genotype, data = model_data)
  m_mediator <- lm(y_z ~ mediator_z, data = model_data)
  m_additive <- lm(
    y_z ~ module_genotype + mediator_z,
    data = model_data
  )
  m_interaction <- lm(
    y_z ~ module_genotype * mediator_z,
    data = model_data
  )

  # Model-comparison P-values
  p_genotype_unadjusted <- safe_nested_p(
    m_null,
    m_genotype
  )

  p_genotype_given_mediator <- safe_nested_p(
    m_mediator,
    m_additive
  )

  p_mediator_given_genotype <- safe_nested_p(
    m_genotype,
    m_additive
  )

  # Does adding all mediator slopes improve the genotype-only model?
  p_any_trend_given_genotype <- safe_nested_p(
    m_genotype,
    m_interaction
  )

  # Do mediator-outcome slopes differ among genotypes?
  p_interaction <- safe_nested_p(
    m_additive,
    m_interaction
  )

  pred_unadjusted <- predict_genotype_means(m_genotype)
  pred_adjusted <- predict_genotype_means(m_additive)

  unadjusted_BB_minus_AA <- get_BB_minus_AA(pred_unadjusted)
  adjusted_BB_minus_AA <- get_BB_minus_AA(pred_adjusted)

  attenuation_percent <- NA_real_
  if (
    is.finite(unadjusted_BB_minus_AA) &&
      abs(unadjusted_BB_minus_AA) > 1e-8 &&
      is.finite(adjusted_BB_minus_AA)
  ) {
    attenuation_percent <- 100 * (
      abs(unadjusted_BB_minus_AA) -
        abs(adjusted_BB_minus_AA)
    ) / abs(unadjusted_BB_minus_AA)
  }

  interpretation <- c()

  if (
    is.finite(p_genotype_unadjusted) &&
      p_genotype_unadjusted < 0.05
  ) {
    interpretation <- c(
      interpretation,
      "genotype association detected before adjustment"
    )
  } else {
    interpretation <- c(
      interpretation,
      "weak or no unadjusted genotype association"
    )
  }

  if (
    is.finite(p_genotype_given_mediator) &&
      p_genotype_given_mediator < 0.05
  ) {
    interpretation <- c(
      interpretation,
      "genotype association retained after adjustment"
    )
  } else {
    interpretation <- c(
      interpretation,
      "genotype association not clearly retained after adjustment"
    )
  }

  if (
    is.finite(p_any_trend_given_genotype) &&
      p_any_trend_given_genotype < 0.05
  ) {
    interpretation <- c(
      interpretation,
      "at least one mediator-outcome trend detected after genotype"
    )
  }

  if (
    is.finite(p_interaction) &&
      p_interaction < 0.05
  ) {
    interpretation <- c(
      interpretation,
      "mediator-outcome slopes differ among genotypes"
    )
  }

  if (
    is.finite(attenuation_percent) &&
      attenuation_percent >= 50
  ) {
    interpretation <- c(
      interpretation,
      paste(
        "genotype contrast substantially attenuated after",
        "including mediator"
      )
    )
  }

  summary_row <- data.table(
    cluster_id = module_i,
    chr = unique(model_data$chr)[1],
    region_start_cm = unique(model_data$region_start_cm)[1],
    region_end_cm = unique(model_data$region_end_cm)[1],
    module_type = unique(model_data$module_type)[1],
    outcome_trait = outcome_i,
    mediator_trait = mediator_i,
    model_family = plan_row$model_family,
    biological_question = plan_row$biological_question,
    model_status = "ok",
    n_complete = n_total,
    n_AA = n_AA,
    n_AB = n_AB,
    n_BB = n_BB,
    n_genotype_classes = n_genotype_classes,
    p_genotype_unadjusted = p_genotype_unadjusted,
    p_genotype_given_mediator = p_genotype_given_mediator,
    p_mediator_given_genotype = p_mediator_given_genotype,
    p_any_trend_given_genotype = p_any_trend_given_genotype,
    p_interaction = p_interaction,
    r2_genotype_only = safe_r2(m_genotype),
    r2_mediator_only = safe_r2(m_mediator),
    r2_additive = safe_r2(m_additive),
    r2_interaction = safe_r2(m_interaction),
    unadjusted_BB_minus_AA = unadjusted_BB_minus_AA,
    adjusted_BB_minus_AA = adjusted_BB_minus_AA,
    attenuation_percent = attenuation_percent,
    interpretation = paste(
      unique(interpretation),
      collapse = "; "
    ),
    A_allele_origin = A_ALLELE_ORIGIN,
    B_allele_origin = B_ALLELE_ORIGIN
  )

  slope_table <- extract_simple_slopes(
    m_interaction,
    common_metadata
  )

  list(
    summary = summary_row,
    slopes = slope_table
  )
}

############################################################
# 11. Run all conditional models
############################################################

model_output <- lapply(
  seq_len(nrow(model_plan_run)),
  function(i) run_one_conditional_model(model_plan_run[i])
)

results <- rbindlist(
  lapply(model_output, `[[`, "summary"),
  fill = TRUE
)

simple_slopes <- rbindlist(
  lapply(model_output, `[[`, "slopes"),
  fill = TRUE
)

setorder(
  results,
  cluster_id,
  model_family,
  outcome_trait,
  mediator_trait
)

if (nrow(simple_slopes) > 0) {
  setorder(
    simple_slopes,
    cluster_id,
    outcome_trait,
    mediator_trait,
    module_genotype
  )
}

############################################################
# 12. Multiple-testing correction
############################################################

model_p_columns <- c(
  "p_genotype_unadjusted",
  "p_genotype_given_mediator",
  "p_mediator_given_genotype",
  "p_any_trend_given_genotype",
  "p_interaction"
)

for (p_column in model_p_columns) {
  adjusted_name <- paste0(p_column, "_BH_global")
  results[
    ,
    (adjusted_name) := safe_adjust(
      get(p_column),
      method = P_ADJUST_METHOD
    )
  ]
}

if (nrow(simple_slopes) > 0) {
  simple_slopes[
    ,
    p_slope_BH_global := safe_adjust(
      p_slope,
      method = P_ADJUST_METHOD
    )
  ]

  simple_slopes[
    ,
    p_slope_BH_within_model := safe_adjust(
      p_slope,
      method = P_ADJUST_METHOD
    ),
    by = .(
      cluster_id,
      outcome_trait,
      mediator_trait
    )
  ]
}

fwrite(
  results,
  file.path(OUTDIR, "STEP9_conditional_model_results.csv")
)

fwrite(
  simple_slopes,
  file.path(
    OUTDIR,
    "STEP9_genotype_specific_slope_tests.csv"
  )
)

############################################################
# 13. Interpretation table
############################################################

interpretation_table <- copy(results)

interpretation_table[, genotype_after_mediator := fifelse(
  model_status != "ok",
  paste0("Model not interpreted: ", model_status),
  fifelse(
    !is.na(p_genotype_given_mediator) &
      p_genotype_given_mediator < 0.05,
    paste(
      "Genotype association remains after accounting",
      "for the mediator"
    ),
    paste(
      "Genotype association is not clearly retained",
      "after accounting for the mediator"
    )
  )
)]

interpretation_table[, mediator_trend := fifelse(
  model_status != "ok",
  NA_character_,
  fifelse(
    !is.na(p_any_trend_given_genotype) &
      p_any_trend_given_genotype < 0.05,
    paste(
      "At least one mediator-outcome trend remains",
      "after accounting for genotype"
    ),
    paste(
      "No clear mediator-outcome trend remains",
      "after accounting for genotype"
    )
  )
)]

interpretation_table[, slope_heterogeneity := fifelse(
  model_status != "ok",
  NA_character_,
  fifelse(
    !is.na(p_interaction) &
      p_interaction < 0.05,
    "Mediator-outcome slopes differ among genotypes",
    "No clear evidence that slopes differ among genotypes"
  )
)]

interpretation_table[, causal_caution := paste(
  "Attenuation is an adjusted association and does not by itself",
  "demonstrate causal mediation."
)]

fwrite(
  interpretation_table,
  file.path(
    OUTDIR,
    "STEP9_conditional_model_interpretation_TABLE.csv"
  )
)

############################################################
# 14. Trend-only figures
############################################################

genotype_color <- c(
  "AA" = "#2166AC",
  "AB" = "#D6604D",
  "BB" = "#B2182B"
)

genotype_fill <- c(
  "AA" = "#2166AC",
  "AB" = "#F4A582",
  "BB" = "#B2182B"
)

choose_plot_p <- function(result_row, raw_name) {
  if (DISPLAY_ADJUSTED_P) {
    adjusted_name <- paste0(raw_name, "_BH_global")
    return(as.numeric(result_row[[adjusted_name]][1]))
  }
  as.numeric(result_row[[raw_name]][1])
}

make_slope_caption <- function(slope_rows) {
  if (nrow(slope_rows) == 0) {
    return("Genotype-specific slope tests unavailable.")
  }

  slope_rows <- copy(slope_rows)

  slope_rows[, p_to_show := if (DISPLAY_ADJUSTED_P) {
    p_slope_BH_global
  } else {
    p_slope
  }]

  slope_rows[, slope_label := vapply(
    slope,
    format_num,
    character(1),
    digits = 2
  )]

  slope_rows[, p_label := vapply(
    p_to_show,
    format_p,
    character(1)
  )]

  labels <- slope_rows[
    ,
    paste0(
      module_genotype,
      ": slope=",
      slope_label,
      " (P=",
      p_label,
      ")"
    )
  ]

  paste(
    paste(labels, collapse = "; "),
    paste0(
      "Bands are ",
      round(100 * CONFIDENCE_LEVEL),
      "% confidence intervals for the fitted mean."
    ),
    if (DISPLAY_ADJUSTED_P) {
      "Displayed P-values are globally BH-adjusted."
    } else {
      "Displayed P-values are raw; BH-adjusted values are in the CSV tables."
    },
    sep = "  "
  )
}

plot_one_model <- function(plan_row, result_row, slope_rows) {
  model_data <- prepare_model_data(plan_row)

  if (nrow(model_data) < MIN_N_MODEL) {
    return(NULL)
  }

  if (uniqueN(model_data$module_genotype) < MIN_GENOTYPE_CLASSES) {
    return(NULL)
  }

  interaction_fit <- lm(
    y_z ~ module_genotype * mediator_z,
    data = model_data
  )

  prediction_dt <- make_prediction_grid(
    interaction_fit,
    model_data
  )

  if (nrow(prediction_dt) == 0) {
    return(NULL)
  }

  module_i <- plan_row$cluster_id
  outcome_i <- plan_row$outcome_trait
  mediator_i <- plan_row$mediator_trait

  p_any_trend <- choose_plot_p(
    result_row,
    "p_any_trend_given_genotype"
  )

  p_interaction <- choose_plot_p(
    result_row,
    "p_interaction"
  )

  p_genotype_adjusted <- choose_plot_p(
    result_row,
    "p_genotype_given_mediator"
  )

  p_label <- if (DISPLAY_ADJUSTED_P) {
    "BH-adjusted P"
  } else {
    "P"
  }

  title_text <- paste0(
    module_i,
    " | Chr ",
    unique(model_data$chr)[1],
    ": ",
    round(unique(model_data$region_start_cm)[1], 1),
    "-",
    round(unique(model_data$region_end_cm)[1], 1),
    " cM"
  )

  subtitle_text <- paste0(
    p_label,
    "(any trend | genotype)=",
    format_p(p_any_trend),
    " | ",
    p_label,
    "(slope differences)=",
    format_p(p_interaction),
    " | ",
    p_label,
    "(genotype | mediator)=",
    format_p(p_genotype_adjusted)
  )

  p <- ggplot()

  if (SHOW_CONFIDENCE_BANDS) {
    p <- p +
      geom_ribbon(
        data = prediction_dt,
        aes(
          x = mediator_z,
          ymin = lower_ci,
          ymax = upper_ci,
          fill = module_genotype,
          group = module_genotype
        ),
        alpha = 0.18,
        color = NA
      )
  }

  if (SHOW_RAW_POINTS) {
    p <- p +
      geom_point(
        data = model_data,
        aes(
          x = mediator_z,
          y = y_z,
          color = module_genotype
        ),
        size = 1.7,
        alpha = 0.45
      )
  }

  p <- p +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey75",
      linewidth = 0.3
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey75",
      linewidth = 0.3
    ) +
    geom_line(
      data = prediction_dt,
      aes(
        x = mediator_z,
        y = fitted,
        color = module_genotype,
        group = module_genotype
      ),
      linewidth = 1.0
    ) +
    scale_color_manual(
      values = genotype_color,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = genotype_fill,
      drop = FALSE
    ) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      caption = make_slope_caption(slope_rows),
      x = paste0(mediator_i, " (z-score)"),
      y = paste0(outcome_i, " (z-score)"),
      color = "Module genotype",
      fill = "Module genotype"
    ) +
    guides(fill = "none") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      plot.subtitle = element_text(size = 9.5),
      plot.caption = element_text(
        size = 8.2,
        hjust = 0,
        color = "grey25"
      ),
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(
        color = "grey92",
        linewidth = 0.25
      ),
      panel.grid.minor = element_blank()
    )

  p
}

plot_list <- list()

for (i in seq_len(nrow(model_plan_run))) {
  plan_i <- model_plan_run[i]

  result_i <- results[
    cluster_id == plan_i$cluster_id &
      outcome_trait == plan_i$outcome_trait &
      mediator_trait == plan_i$mediator_trait
  ][1]

  if (
    nrow(result_i) == 0 ||
      is.na(result_i$model_status) ||
      result_i$model_status != "ok"
  ) {
    next
  }

  slope_i <- simple_slopes[
    cluster_id == plan_i$cluster_id &
      outcome_trait == plan_i$outcome_trait &
      mediator_trait == plan_i$mediator_trait
  ]

  plot_i <- plot_one_model(
    plan_i,
    result_i,
    slope_i
  )

  if (is.null(plot_i)) {
    next
  }

  output_prefix <- paste0(
    "STEP9_",
    safe_filename(plan_i$cluster_id),
    "_",
    safe_filename(plan_i$outcome_trait),
    "_given_",
    safe_filename(plan_i$mediator_trait)
  )

  plot_list[[output_prefix]] <- plot_i

  if (SAVE_INDIVIDUAL_PDF) {
    safe_ggsave(
      filename = file.path(
        PLOT_DIR,
        paste0(output_prefix, ".pdf")
      ),
      plot = plot_i,
      width = 9.0,
      height = 6.7
    )
  }

  if (SAVE_INDIVIDUAL_PNG) {
    safe_ggsave(
      filename = file.path(
        PLOT_DIR,
        paste0(output_prefix, ".png")
      ),
      plot = plot_i,
      width = 9.0,
      height = 6.7,
      dpi = 350
    )
  }
}

# Optional multipage PDF.
# This runs only after all individual files are closed.
if (SAVE_MULTIPAGE_PDF && length(plot_list) > 0) {
  multipage_file <- file.path(
    OUTDIR,
    "STEP9_conditional_model_trends_MULTIPAGE.pdf"
  )

  multipage_device_open <- FALSE

  multipage_ok <- tryCatch(
    {
      pdf(
        multipage_file,
        width = 9.0,
        height = 6.7,
        onefile = TRUE
      )
      multipage_device_open <- TRUE

      for (plot_i in plot_list) {
        print(plot_i)
      }

      dev.off()
      multipage_device_open <- FALSE
      TRUE
    },
    error = function(e) {
      if (multipage_device_open && dev.cur() > 1) {
        try(dev.off(), silent = TRUE)
        multipage_device_open <- FALSE
      }
      warning(
        "Multipage PDF could not be written: ",
        conditionMessage(e)
      )
      FALSE
    }
  )
}

############################################################
# 15. Human-readable summary
############################################################

summary_lines <- c(
  "STEP 9 CONDITIONAL MODEL SUMMARY",
  "================================",
  "",
  paste0("A allele: ", A_ALLELE_ORIGIN),
  paste0("B allele: ", B_ALLELE_ORIGIN),
  "",
  "PURPOSE",
  paste(
    "These models test adjusted associations: whether module genotype",
    "remains associated with an outcome after including a biologically",
    "related covariate."
  ),
  "",
  "CAUSAL CAUTION",
  paste(
    "Attenuation after adding a covariate is consistent with, but does",
    "not prove, causal mediation."
  ),
  "",
  "P-VALUE DEFINITIONS",
  paste(
    "p_genotype_unadjusted:",
    "outcome ~ genotype versus outcome ~ 1."
  ),
  paste(
    "p_genotype_given_mediator:",
    "does genotype add information after the mediator",
    "in an additive model?"
  ),
  paste(
    "p_mediator_given_genotype:",
    "does a common mediator slope add information after genotype?"
  ),
  paste(
    "p_any_trend_given_genotype:",
    "does allowing mediator slopes improve the genotype-only model?"
  ),
  paste(
    "p_interaction:",
    "do mediator-outcome slopes differ among AA, AB and BB?"
  ),
  paste(
    "p_slope:",
    "within each genotype, is its fitted slope different from zero?"
  ),
  "",
  "MODEL RESULTS",
  ""
)

for (i in seq_len(nrow(results))) {
  row_i <- results[i]

  summary_lines <- c(
    summary_lines,
    paste0(
      i,
      ". ",
      row_i$cluster_id,
      " | outcome: ",
      row_i$outcome_trait,
      " | mediator: ",
      row_i$mediator_trait
    ),
    paste0("   Question: ", row_i$biological_question),
    paste0(
      "   Status: ",
      row_i$model_status,
      " | n=",
      row_i$n_complete,
      " | AA=",
      row_i$n_AA,
      ", AB=",
      row_i$n_AB,
      ", BB=",
      row_i$n_BB
    ),
    paste0(
      "   P genotype unadjusted: ",
      format_p(row_i$p_genotype_unadjusted)
    ),
    paste0(
      "   P genotype given mediator: ",
      format_p(row_i$p_genotype_given_mediator)
    ),
    paste0(
      "   P mediator given genotype: ",
      format_p(row_i$p_mediator_given_genotype)
    ),
    paste0(
      "   P any trend given genotype: ",
      format_p(row_i$p_any_trend_given_genotype)
    ),
    paste0(
      "   P slope interaction: ",
      format_p(row_i$p_interaction)
    ),
    paste0(
      "   BB-AA unadjusted: ",
      format_num(row_i$unadjusted_BB_minus_AA, 3)
    ),
    paste0(
      "   BB-AA adjusted: ",
      format_num(row_i$adjusted_BB_minus_AA, 3)
    ),
    paste0(
      "   Attenuation percent: ",
      format_num(row_i$attenuation_percent, 1)
    ),
    paste0(
      "   Interpretation: ",
      row_i$interpretation
    ),
    ""
  )
}

writeLines(
  summary_lines,
  file.path(
    OUTDIR,
    "STEP9_conditional_model_SUMMARY.txt"
  )
)

############################################################
# 16. Final run summary
############################################################

step9_summary <- data.table(
  item = c(
    "n_models_planned",
    "n_models_available",
    "n_models_ok",
    "n_genotype_specific_slopes_tested",
    "n_raw_any_trend_p_lt_0_05",
    "n_raw_slope_interaction_p_lt_0_05",
    "n_BH_any_trend_p_lt_0_05",
    "n_BH_slope_interaction_p_lt_0_05",
    "raw_points_shown",
    "confidence_level",
    "output_folder"
  ),
  value = c(
    nrow(model_plan),
    nrow(model_plan_run),
    sum(results$model_status == "ok", na.rm = TRUE),
    nrow(simple_slopes),
    sum(
      results$p_any_trend_given_genotype < 0.05,
      na.rm = TRUE
    ),
    sum(
      results$p_interaction < 0.05,
      na.rm = TRUE
    ),
    sum(
      results$p_any_trend_given_genotype_BH_global < 0.05,
      na.rm = TRUE
    ),
    sum(
      results$p_interaction_BH_global < 0.05,
      na.rm = TRUE
    ),
    SHOW_RAW_POINTS,
    CONFIDENCE_LEVEL,
    OUTDIR
  )
)

fwrite(
  step9_summary,
  file.path(OUTDIR, "STEP9_summary.csv")
)

cat("\nSTEP 9 summary:\n")
print(step9_summary)

cat("\nConditional-model results:\n")
print(
  results[
    ,
    .(
      cluster_id,
      outcome_trait,
      mediator_trait,
      model_status,
      n_complete,
      p_genotype_unadjusted,
      p_genotype_given_mediator,
      p_mediator_given_genotype,
      p_any_trend_given_genotype,
      p_interaction,
      attenuation_percent,
      interpretation
    )
  ]
)

cat("\nGenotype-specific slope tests:\n")
print(simple_slopes)

cat("\n############################################################\n")
cat("STEP 9 FINISHED.\n")
cat("Conditional models and trend-only figures were created.\n")
cat("No QTL analyses were rerun.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")
