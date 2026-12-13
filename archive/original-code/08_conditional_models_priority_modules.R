############################################################
# STEP 9 ONLY:
# Conditional models for priority QTL modules
#
# This script does NOT rerun QTL analyses.
# It uses the Step 3 genotype-phenotype database and Step 7 priority table.
#
# Main question:
#   Does the module genotype effect remain after accounting for
#   a likely biological mediator?
#
# Examples:
#   damage ~ genotype + herbivore pressure
#   herbivore pressure ~ genotype + chemistry
#   herbivore pressure ~ genotype + growth
#   fitness ~ genotype + chemistry
############################################################

required_pkgs <- c("data.table", "ggplot2")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(data.table)
library(ggplot2)

############################################################
# 1. Paths
############################################################

ROOT_DIR <- getwd()

STEP3_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP3_module_genotypes")
STEP7_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP7_priority_interpretation")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP9_conditional_models")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

PLOT_DIR <- file.path(OUTDIR, "01_conditional_model_scatterplots")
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

A_ALLELE_ORIGIN <- "A = Teotihuacan allele, low tropane-alkaloid parent"
B_ALLELE_ORIGIN <- "B = Ticuman allele, high tropane-alkaloid parent"

############################################################
# 3. Helper functions
############################################################

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

safe_p <- function(x) {
  ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))
}

safe_num <- function(x, digits = 3) {
  ifelse(is.na(x), NA_character_, sprintf(paste0("%.", digits, "f"), x))
}

safe_compare_p <- function(reduced_fit, full_fit) {
  out <- tryCatch(
    anova(reduced_fit, full_fit),
    error = function(e) NULL
  )
  
  if (is.null(out)) return(NA_real_)
  if (nrow(out) < 2) return(NA_real_)
  
  as.numeric(out$`Pr(>F)`[2])
}

safe_r2 <- function(fit) {
  out <- tryCatch(summary(fit)$r.squared, error = function(e) NA_real_)
  as.numeric(out)
}

predict_genotype_means <- function(fit) {
  
  geno_levels <- fit$xlevels$module_genotype
  
  if (is.null(geno_levels)) {
    return(data.table(
      module_genotype = character(),
      predicted = numeric()
    ))
  }
  
  nd <- data.frame(
    module_genotype = factor(geno_levels, levels = geno_levels)
  )
  
  # For adjusted models, set mediator to its mean z-score = 0
  if ("mediator_z" %in% all.vars(formula(fit))) {
    nd$mediator_z <- 0
  }
  
  pred <- tryCatch(
    predict(fit, newdata = nd),
    error = function(e) rep(NA_real_, nrow(nd))
  )
  
  data.table(
    module_genotype = geno_levels,
    predicted = as.numeric(pred)
  )
}

get_BB_minus_AA_from_predictions <- function(pred_dt) {
  if (!all(c("AA", "BB") %in% pred_dt$module_genotype)) {
    return(NA_real_)
  }
  
  pred_dt[module_genotype == "BB", predicted][1] -
    pred_dt[module_genotype == "AA", predicted][1]
}

make_model_interpretation <- function(
    p_genotype_unadjusted,
    p_genotype_given_mediator,
    p_mediator_given_genotype,
    p_interaction,
    unadjusted_BB_minus_AA,
    adjusted_BB_minus_AA,
    attenuation_percent
) {
  
  interpretation <- character()
  
  if (is.finite(p_genotype_unadjusted) && p_genotype_unadjusted < 0.05) {
    interpretation <- c(interpretation, "genotype_effect_detected_before_mediator")
  } else {
    interpretation <- c(interpretation, "weak_or_no_unadjusted_genotype_effect")
  }
  
  if (is.finite(p_genotype_given_mediator) && p_genotype_given_mediator < 0.05) {
    interpretation <- c(interpretation, "genotype_effect_remains_after_mediator")
  } else {
    interpretation <- c(interpretation, "genotype_effect_weakened_after_mediator")
  }
  
  if (is.finite(p_mediator_given_genotype) && p_mediator_given_genotype < 0.05) {
    interpretation <- c(interpretation, "mediator_associated_with_outcome_after_genotype")
  }
  
  if (is.finite(p_interaction) && p_interaction < 0.05) {
    interpretation <- c(interpretation, "genotype_specific_trait_relationship")
  }
  
  if (is.finite(attenuation_percent) && attenuation_percent >= 50) {
    interpretation <- c(interpretation, "genotype_effect_substantially_attenuated_by_mediator")
  }
  
  if (is.finite(adjusted_BB_minus_AA)) {
    if (adjusted_BB_minus_AA > 0) {
      interpretation <- c(interpretation, "adjusted_BB_Ticuman_higher_than_AA_Teotihuacan")
    } else if (adjusted_BB_minus_AA < 0) {
      interpretation <- c(interpretation, "adjusted_BB_Ticuman_lower_than_AA_Teotihuacan")
    }
  }
  
  paste(unique(interpretation), collapse = "; ")
}

############################################################
# 4. File checks
############################################################

needed <- c(LONG_FILE, PRIORITY_FILE)

file_check <- data.table(
  file = needed,
  exists = file.exists(needed),
  size_bytes = ifelse(file.exists(needed), file.info(needed)$size, NA_real_)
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
  stop("Some Step 9 input files are missing or empty. Check STEP9_file_check.csv")
}

############################################################
# 5. Read inputs
############################################################

dt_long <- fread(LONG_FILE)
priority <- fread(PRIORITY_FILE)

############################################################
# 6. Clean long database
############################################################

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
# 7. Build wide z-score database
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
# 8. Define conditional model plan
############################################################

# model_family:
#   damage_given_herbivores:
#       Does genotype still affect damage after herbivore pressure?
#
#   herbivores_given_chemistry:
#       Does genotype still affect herbivore pressure after chemistry?
#
#   herbivores_given_growth:
#       Does genotype still affect herbivore pressure after growth/height?
#
#   fitness_given_chemistry:
#       Does genotype still affect fitness after chemistry?
#
#   chemistry_given_herbivores:
#       Does genotype still affect chemistry after herbivore pressure?

model_plan <- rbindlist(list(
  
  ##########################################################
  # TOPREGION_5:
  # BB/Ticuman has higher herbivore pressure but lower damage
  # and higher resistance.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_5",
    outcome_trait = "dam4_logit",
    mediator_trait = "log1p_larva_ld_45",
    model_family = "damage_given_herbivores",
    biological_question = "Does TOPREGION_5 genotype still affect late damage after accounting for larval pressure?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_5",
    outcome_trait = "dam4_logit",
    mediator_trait = "log1p_adult_ld_45",
    model_family = "damage_given_herbivores",
    biological_question = "Does TOPREGION_5 genotype still affect late damage after accounting for adult pressure?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_5",
    outcome_trait = "damage_AUC_logit",
    mediator_trait = "log1p_larva_ld_45",
    model_family = "damage_given_herbivores",
    biological_question = "Does TOPREGION_5 genotype still affect cumulative damage after accounting for larval pressure?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_5",
    outcome_trait = "damage_AUC_logit",
    mediator_trait = "log1p_adult_ld_45",
    model_family = "damage_given_herbivores",
    biological_question = "Does TOPREGION_5 genotype still affect cumulative damage after accounting for adult pressure?"
  ),
  
  ##########################################################
  # TOPREGION_23:
  # BB/Ticuman has higher larvae, higher early damage,
  # and lower resistance.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_23",
    outcome_trait = "dam1_logit",
    mediator_trait = "log1p_larva_ld_30",
    model_family = "damage_given_herbivores",
    biological_question = "Is higher early damage at TOPREGION_23 explained by larval pressure?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_23",
    outcome_trait = "dam1_logit",
    mediator_trait = "herbivore_pressure_30_zmean",
    model_family = "damage_given_herbivores",
    biological_question = "Is higher early damage at TOPREGION_23 explained by overall herbivore pressure?"
  ),
  
  ##########################################################
  # TOPREGION_3:
  # BB/Ticuman increases chemistry and decreases herbivore clustering.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_3",
    outcome_trait = "log1p_cluster_ld_30",
    mediator_trait = "log1p_ratio_3_hydroxy_6_tigloyloxytropane",
    model_family = "herbivores_given_chemistry",
    biological_question = "Is lower herbivore clustering at TOPREGION_3 explained by 3-hydroxy-6-tigloyloxytropane chemistry?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_3",
    outcome_trait = "log1p_cluster_ld_30",
    mediator_trait = "log1p_Ratio_anisodamine",
    model_family = "herbivores_given_chemistry",
    biological_question = "Is lower herbivore clustering at TOPREGION_3 explained by anisodamine?"
  ),
  
  ##########################################################
  # TOPREGION_8:
  # BB/Ticuman lowers growth/height and lowers herbivore pressure.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_8",
    outcome_trait = "log1p_adult_ts_30",
    mediator_trait = "alt2",
    model_family = "herbivores_given_growth",
    biological_question = "Is adult herbivore pressure at TOPREGION_8 explained by plant size/growth alt2?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_8",
    outcome_trait = "log1p_adult_ts_30",
    mediator_trait = "alt3",
    model_family = "herbivores_given_growth",
    biological_question = "Is adult herbivore pressure at TOPREGION_8 explained by plant size/growth alt3?"
  ),
  
  ##########################################################
  # TOPREGION_12:
  # BB/Ticuman increases pyrroline but lowers fitness.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_12",
    outcome_trait = "wi_fitness",
    mediator_trait = "log1p_ratio_pyrroline",
    model_family = "fitness_given_chemistry",
    biological_question = "Is lower fitness at TOPREGION_12 explained by pyrroline chemistry?"
  ),
  
  ##########################################################
  # TOPREGION_20:
  # Mixed but weaker; atropine and herbivore pressure.
  ##########################################################
  
  data.table(
    cluster_id = "TOPREGION_20",
    outcome_trait = "log1p_adult_ld_15",
    mediator_trait = "log1p_ratio_atropine",
    model_family = "herbivores_given_chemistry",
    biological_question = "Is adult herbivore pressure at TOPREGION_20 explained by atropine?"
  ),
  
  data.table(
    cluster_id = "TOPREGION_20",
    outcome_trait = "log1p_adult_ts_15",
    mediator_trait = "log1p_ratio_atropine",
    model_family = "herbivores_given_chemistry",
    biological_question = "Is adult time-series herbivore pressure at TOPREGION_20 explained by atropine?"
  )
  
), fill = TRUE)

############################################################
# 9. Keep only model-plan rows with available traits
############################################################

model_plan[, outcome_available := FALSE]
model_plan[, mediator_available := FALSE]
model_plan[, module_available := FALSE]

for (i in seq_len(nrow(model_plan))) {
  module_i <- model_plan$cluster_id[i]
  outcome_i <- model_plan$outcome_trait[i]
  mediator_i <- model_plan$mediator_trait[i]
  
  model_plan$module_available[i] <- module_i %in% unique(wide_z$cluster_id)
  model_plan$outcome_available[i] <- outcome_i %in% names(wide_z)
  model_plan$mediator_available[i] <- mediator_i %in% names(wide_z)
}

fwrite(
  model_plan,
  file.path(OUTDIR, "STEP9_conditional_model_PLAN.csv")
)

model_plan_run <- model_plan[
  module_available == TRUE &
    outcome_available == TRUE &
    mediator_available == TRUE
]

if (nrow(model_plan_run) == 0) {
  stop("No conditional models can be run. Check STEP9_conditional_model_PLAN.csv")
}

############################################################
# 10. Function to run one conditional model
############################################################

run_one_conditional_model <- function(plan_row) {
  
  module_i <- plan_row$cluster_id
  outcome_i <- plan_row$outcome_trait
  mediator_i <- plan_row$mediator_trait
  
  sub <- wide_z[cluster_id == module_i]
  
  if (nrow(sub) == 0) {
    return(data.table(
      cluster_id = module_i,
      outcome_trait = outcome_i,
      mediator_trait = mediator_i,
      model_status = "module_missing"
    ))
  }
  
  sub_model <- data.table(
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
  
  sub_model <- sub_model[
    is.finite(y_z) &
      is.finite(mediator_z) &
      !is.na(module_genotype)
  ]
  
  sub_model[, module_genotype := droplevels(factor(
    module_genotype,
    levels = c("AA", "AB", "BB")
  ))]
  
  n_total <- nrow(sub_model)
  n_AA <- sum(sub_model$module_genotype == "AA")
  n_AB <- sum(sub_model$module_genotype == "AB")
  n_BB <- sum(sub_model$module_genotype == "BB")
  n_genotype_classes <- uniqueN(sub_model$module_genotype)
  
  if (n_total < MIN_N_MODEL) {
    return(data.table(
      cluster_id = module_i,
      outcome_trait = outcome_i,
      mediator_trait = mediator_i,
      model_family = plan_row$model_family,
      biological_question = plan_row$biological_question,
      model_status = "too_few_complete_observations",
      n_complete = n_total,
      n_AA = n_AA,
      n_AB = n_AB,
      n_BB = n_BB,
      n_genotype_classes = n_genotype_classes
    ))
  }
  
  if (n_genotype_classes < MIN_GENOTYPE_CLASSES) {
    return(data.table(
      cluster_id = module_i,
      outcome_trait = outcome_i,
      mediator_trait = mediator_i,
      model_family = plan_row$model_family,
      biological_question = plan_row$biological_question,
      model_status = "too_few_genotype_classes",
      n_complete = n_total,
      n_AA = n_AA,
      n_AB = n_AB,
      n_BB = n_BB,
      n_genotype_classes = n_genotype_classes
    ))
  }
  
  if (sd(sub_model$y_z, na.rm = TRUE) == 0 ||
      sd(sub_model$mediator_z, na.rm = TRUE) == 0) {
    return(data.table(
      cluster_id = module_i,
      outcome_trait = outcome_i,
      mediator_trait = mediator_i,
      model_family = plan_row$model_family,
      biological_question = plan_row$biological_question,
      model_status = "zero_variance",
      n_complete = n_total,
      n_AA = n_AA,
      n_AB = n_AB,
      n_BB = n_BB,
      n_genotype_classes = n_genotype_classes
    ))
  }
  
  # Models:
  # m0      outcome ~ genotype
  # m_med   outcome ~ mediator
  # m_full  outcome ~ mediator + genotype
  # m_full2 outcome ~ genotype + mediator
  # m_int   outcome ~ mediator * genotype
  
  m_null <- lm(y_z ~ 1, data = sub_model)
  m0 <- lm(y_z ~ module_genotype, data = sub_model)
  m_med <- lm(y_z ~ mediator_z, data = sub_model)
  m_full <- lm(y_z ~ mediator_z + module_genotype, data = sub_model)
  m_full2 <- lm(y_z ~ module_genotype + mediator_z, data = sub_model)
  m_int <- lm(y_z ~ mediator_z * module_genotype, data = sub_model)
  
  p_genotype_unadjusted <- safe_compare_p(m_null, m0)
  p_genotype_given_mediator <- safe_compare_p(m_med, m_full)
  p_mediator_given_genotype <- safe_compare_p(m0, m_full2)
  p_interaction <- safe_compare_p(m_full, m_int)
  
  r2_genotype_only <- safe_r2(m0)
  r2_mediator_only <- safe_r2(m_med)
  r2_additive <- safe_r2(m_full)
  r2_interaction <- safe_r2(m_int)
  
  pred_unadj <- predict_genotype_means(m0)
  pred_adj <- predict_genotype_means(m_full)
  
  unadjusted_BB_minus_AA <- get_BB_minus_AA_from_predictions(pred_unadj)
  adjusted_BB_minus_AA <- get_BB_minus_AA_from_predictions(pred_adj)
  
  attenuation_percent <- NA_real_
  if (is.finite(unadjusted_BB_minus_AA) &&
      abs(unadjusted_BB_minus_AA) > 1e-8 &&
      is.finite(adjusted_BB_minus_AA)) {
    attenuation_percent <- 100 *
      (abs(unadjusted_BB_minus_AA) - abs(adjusted_BB_minus_AA)) /
      abs(unadjusted_BB_minus_AA)
  }
  
  interpretation <- make_model_interpretation(
    p_genotype_unadjusted = p_genotype_unadjusted,
    p_genotype_given_mediator = p_genotype_given_mediator,
    p_mediator_given_genotype = p_mediator_given_genotype,
    p_interaction = p_interaction,
    unadjusted_BB_minus_AA = unadjusted_BB_minus_AA,
    adjusted_BB_minus_AA = adjusted_BB_minus_AA,
    attenuation_percent = attenuation_percent
  )
  
  data.table(
    cluster_id = module_i,
    chr = unique(sub_model$chr)[1],
    region_start_cm = unique(sub_model$region_start_cm)[1],
    region_end_cm = unique(sub_model$region_end_cm)[1],
    module_type = unique(sub_model$module_type)[1],
    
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
    p_interaction = p_interaction,
    
    r2_genotype_only = r2_genotype_only,
    r2_mediator_only = r2_mediator_only,
    r2_additive = r2_additive,
    r2_interaction = r2_interaction,
    
    unadjusted_BB_minus_AA = unadjusted_BB_minus_AA,
    adjusted_BB_minus_AA = adjusted_BB_minus_AA,
    attenuation_percent = attenuation_percent,
    
    interpretation = interpretation,
    A_allele_origin = A_ALLELE_ORIGIN,
    B_allele_origin = B_ALLELE_ORIGIN
  )
}

############################################################
# 11. Run all conditional models
############################################################

results <- rbindlist(
  lapply(seq_len(nrow(model_plan_run)), function(i) {
    run_one_conditional_model(model_plan_run[i])
  }),
  fill = TRUE
)

setorder(
  results,
  cluster_id,
  model_family,
  outcome_trait,
  mediator_trait
)

fwrite(
  results,
  file.path(OUTDIR, "STEP9_conditional_model_results.csv")
)

############################################################
# 12. Create concise interpretation table
############################################################

interpretation_table <- copy(results)

interpretation_table[, concise_result := fifelse(
  model_status != "ok",
  paste0("Model not interpreted: ", model_status),
  fifelse(
    !is.na(p_genotype_given_mediator) & p_genotype_given_mediator < 0.05,
    "Genotype remains important after accounting for mediator",
    "Genotype effect weakens or is not clearly retained after mediator"
  )
)]

interpretation_table[, mediator_result := fifelse(
  model_status != "ok",
  NA_character_,
  fifelse(
    !is.na(p_mediator_given_genotype) & p_mediator_given_genotype < 0.05,
    "Mediator explains additional variation after genotype",
    "Mediator does not clearly explain additional variation after genotype"
  )
)]

interpretation_table[, interaction_result := fifelse(
  model_status != "ok",
  NA_character_,
  fifelse(
    !is.na(p_interaction) & p_interaction < 0.05,
    "Relationship differs among genotypes",
    "No clear genotype-specific slope"
  )
)]

interpretation_table[, parent_aware_adjusted_effect := fifelse(
  model_status != "ok" | is.na(adjusted_BB_minus_AA),
  NA_character_,
  fifelse(
    adjusted_BB_minus_AA > 0,
    paste0(
      "After accounting for mediator, BB/Ticuman remains higher than AA/Teotihuacan for ",
      outcome_trait,
      " by ",
      safe_num(adjusted_BB_minus_AA, 2),
      " SD"
    ),
    paste0(
      "After accounting for mediator, BB/Ticuman remains lower than AA/Teotihuacan for ",
      outcome_trait,
      " by ",
      safe_num(abs(adjusted_BB_minus_AA), 2),
      " SD"
    )
  )
)]

fwrite(
  interpretation_table,
  file.path(OUTDIR, "STEP9_conditional_model_interpretation_TABLE.csv")
)

############################################################
# 13. Plot conditional-model scatterplots
############################################################

geno_fill <- c(
  "AA" = "#2166AC",
  "AB" = "#F4A582",
  "BB" = "#B2182B"
)

geno_color <- c(
  "AA" = "#2166AC",
  "AB" = "#D6604D",
  "BB" = "#B2182B"
)

plot_one_model <- function(plan_row, result_row) {
  
  module_i <- plan_row$cluster_id
  outcome_i <- plan_row$outcome_trait
  mediator_i <- plan_row$mediator_trait
  
  sub <- wide_z[cluster_id == module_i]
  
  if (nrow(sub) == 0) return(NULL)
  
  plot_dt <- data.table(
    genotypes_ids = sub$genotypes_ids,
    cluster_id = sub$cluster_id,
    chr = sub$chr,
    region_start_cm = sub$region_start_cm,
    region_end_cm = sub$region_end_cm,
    module_type = sub$module_type,
    module_genotype = sub$module_genotype,
    outcome_z = sub[[outcome_i]],
    mediator_z = sub[[mediator_i]]
  )
  
  plot_dt <- plot_dt[
    is.finite(outcome_z) &
      is.finite(mediator_z) &
      !is.na(module_genotype)
  ]
  
  if (nrow(plot_dt) < MIN_N_MODEL) return(NULL)
  
  plot_dt[, module_genotype := factor(
    module_genotype,
    levels = c("AA", "AB", "BB")
  )]
  
  title_txt <- paste0(
    module_i,
    " | Chr ",
    unique(plot_dt$chr)[1],
    ": ",
    round(unique(plot_dt$region_start_cm)[1], 1),
    "-",
    round(unique(plot_dt$region_end_cm)[1], 1),
    " cM"
  )
  
  subtitle_txt <- paste0(
    outcome_i,
    " ~ genotype + ",
    mediator_i,
    " | p(genotype|mediator)=",
    safe_p(result_row$p_genotype_given_mediator),
    " | p(mediator|genotype)=",
    safe_p(result_row$p_mediator_given_genotype)
  )
  
  p <- ggplot(
    plot_dt,
    aes(
      x = mediator_z,
      y = outcome_z,
      color = module_genotype,
      fill = module_genotype
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.3
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.3
    ) +
    geom_point(
      shape = 21,
      size = 2.3,
      alpha = 0.72,
      stroke = 0.35
    ) +
    geom_smooth(
      method = "lm",
      se = FALSE,
      linewidth = 0.75
    ) +
    scale_color_manual(values = geno_color, drop = FALSE) +
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = paste0(mediator_i, " z-score"),
      y = paste0(outcome_i, " z-score"),
      color = "Genotype",
      fill = "Genotype"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5),
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )
  
  outprefix <- paste0(
    "STEP9_",
    safe_filename(module_i),
    "_",
    safe_filename(outcome_i),
    "_given_",
    safe_filename(mediator_i)
  )
  
  ggsave(
    filename = file.path(PLOT_DIR, paste0(outprefix, ".pdf")),
    plot = p,
    width = 8.5,
    height = 6.2,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(PLOT_DIR, paste0(outprefix, ".png")),
    plot = p,
    width = 8.5,
    height = 6.2,
    dpi = 400,
    limitsize = FALSE
  )
  
  return(p)
}

pdf(
  file.path(OUTDIR, "STEP9_conditional_model_scatterplots_MULTIPAGE.pdf"),
  width = 8.5,
  height = 6.2
)

for (i in seq_len(nrow(model_plan_run))) {
  
  plan_i <- model_plan_run[i]
  result_i <- results[
    cluster_id == plan_i$cluster_id &
      outcome_trait == plan_i$outcome_trait &
      mediator_trait == plan_i$mediator_trait
  ][1]
  
  if (nrow(result_i) == 0) next
  if (result_i$model_status != "ok") next
  
  p <- plot_one_model(plan_i, result_i)
  
  if (!is.null(p)) print(p)
}

dev.off()

############################################################
# 14. Human-readable summary
############################################################

summary_lines <- c(
  "STEP 9 CONDITIONAL MODEL SUMMARY",
  "================================",
  "",
  paste0("A allele: ", A_ALLELE_ORIGIN),
  paste0("B allele: ", B_ALLELE_ORIGIN),
  "",
  "Interpretation:",
  "p_genotype_unadjusted tests outcome ~ genotype.",
  "p_genotype_given_mediator tests whether genotype still matters after the mediator.",
  "p_mediator_given_genotype tests whether the mediator explains additional variation after genotype.",
  "attenuation_percent indicates how much the BB-AA genotype effect shrinks after including the mediator.",
  "",
  "Model results:",
  ""
)

for (i in seq_len(nrow(interpretation_table))) {
  
  row <- interpretation_table[i]
  
  summary_lines <- c(
    summary_lines,
    paste0(
      i, ". ", row$cluster_id,
      " | outcome: ", row$outcome_trait,
      " | mediator: ", row$mediator_trait
    ),
    paste0("   Question: ", row$biological_question),
    paste0("   Status: ", row$model_status,
           " | n=", row$n_complete,
           " | AA=", row$n_AA,
           ", AB=", row$n_AB,
           ", BB=", row$n_BB),
    paste0("   p genotype unadjusted: ", safe_p(row$p_genotype_unadjusted)),
    paste0("   p genotype given mediator: ", safe_p(row$p_genotype_given_mediator)),
    paste0("   p mediator given genotype: ", safe_p(row$p_mediator_given_genotype)),
    paste0("   p interaction: ", safe_p(row$p_interaction)),
    paste0("   BB-AA unadjusted: ", safe_num(row$unadjusted_BB_minus_AA, 3)),
    paste0("   BB-AA adjusted: ", safe_num(row$adjusted_BB_minus_AA, 3)),
    paste0("   attenuation percent: ", safe_num(row$attenuation_percent, 1)),
    paste0("   Interpretation: ", row$interpretation),
    ""
  )
}

writeLines(
  summary_lines,
  file.path(OUTDIR, "STEP9_conditional_model_SUMMARY.txt")
)

############################################################
# 15. Final summary
############################################################

step9_summary <- data.table(
  item = c(
    "n_models_planned",
    "n_models_available",
    "n_models_ok",
    "n_models_genotype_remains_after_mediator_p_lt_0_05",
    "n_models_mediator_given_genotype_p_lt_0_05",
    "n_models_interaction_p_lt_0_05",
    "output_folder"
  ),
  value = c(
    nrow(model_plan),
    nrow(model_plan_run),
    sum(results$model_status == "ok", na.rm = TRUE),
    sum(results$p_genotype_given_mediator < 0.05, na.rm = TRUE),
    sum(results$p_mediator_given_genotype < 0.05, na.rm = TRUE),
    sum(results$p_interaction < 0.05, na.rm = TRUE),
    OUTDIR
  )
)

fwrite(
  step9_summary,
  file.path(OUTDIR, "STEP9_summary.csv")
)

cat("\nSTEP 9 summary:\n")
print(step9_summary)

cat("\nConditional model results:\n")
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
      p_interaction,
      unadjusted_BB_minus_AA,
      adjusted_BB_minus_AA,
      attenuation_percent,
      interpretation
    )
  ]
)

cat("\n############################################################\n")
cat("STEP 9 FINISHED.\n")
cat("Conditional models were created.\n")
cat("No QTL analyses were rerun.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")