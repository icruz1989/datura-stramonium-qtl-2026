############################################################
# STEP 10 ONLY:
# Build final integrated manuscript-ready QTL-module evidence table
#
# This script does NOT rerun QTL analyses.
# This script does NOT recalculate genotype probabilities.
# This script does NOT remake exploratory plots.
#
# It integrates:
#   Step 4: effect-size table
#   Step 7: priority interpretation table
#   Step 9: conditional model table
#
# Outputs:
#   Module_effect_analysis_STEP10_integrated_evidence/
############################################################

required_pkgs <- c("data.table")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(data.table)

############################################################
# 1. Paths
############################################################

ROOT_DIR <- getwd()

STEP4_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP4_effect_sizes")
STEP7_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP7_priority_interpretation")
STEP9_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP9_conditional_models")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP10_integrated_evidence")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

EFFECT_FILE <- file.path(
  STEP4_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

PRIORITY_FILE <- file.path(
  STEP7_DIR,
  "STEP7_priority_interpretation_TABLE.csv"
)

COND_RESULTS_FILE <- file.path(
  STEP9_DIR,
  "STEP9_conditional_model_results.csv"
)

COND_INTERP_FILE <- file.path(
  STEP9_DIR,
  "STEP9_conditional_model_interpretation_TABLE.csv"
)

############################################################
# 2. User settings
############################################################

A_ALLELE_ORIGIN <- "A = Teotihuacan allele, low tropane-alkaloid parent"
B_ALLELE_ORIGIN <- "B = Ticuman allele, high tropane-alkaloid parent"

P_VALUE_CUTOFF <- 0.05

############################################################
# 3. Helper functions
############################################################

ensure_cols <- function(dt, cols, fill = NA) {
  for (cc in cols) {
    if (!cc %in% names(dt)) {
      dt[, (cc) := fill]
    }
  }
  invisible(dt)
}

to_numeric_cols <- function(dt, cols) {
  for (cc in cols) {
    if (cc %in% names(dt)) {
      dt[, (cc) := suppressWarnings(as.numeric(get(cc)))]
    }
  }
  invisible(dt)
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_paste <- function(x, sep = "; ") {
  x <- unique(as.character(x[!is.na(x) & x != ""]))
  if (length(x) == 0) return("")
  paste(sort(x), collapse = sep)
}

fmt_p <- function(x) {
  ifelse(
    is.na(x),
    "NA",
    formatC(x, format = "e", digits = 2)
  )
}

fmt_num <- function(x, digits = 2) {
  ifelse(
    is.na(x),
    "NA",
    sprintf(paste0("%.", digits, "f"), x)
  )
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

make_class_effect_summary <- function(row) {
  
  vals <- c(
    herbivore_pressure = as.numeric(row$mean_effect_herbivore_pressure),
    damage = as.numeric(row$mean_effect_damage),
    resistance = as.numeric(row$mean_effect_resistance),
    chemistry = as.numeric(row$mean_effect_chemistry),
    growth_height = as.numeric(row$mean_effect_growth_height),
    fitness = as.numeric(row$mean_effect_fitness)
  )
  
  vals <- vals[is.finite(vals)]
  
  if (length(vals) == 0) return("No class-level BB-AA effects available")
  
  paste0(
    names(vals),
    "=",
    sprintf("%+.2f", vals),
    collapse = "; "
  )
}

make_final_sentence <- function(row) {
  
  cluster <- as.character(row$cluster_id)
  interval <- paste0(
    "Chr ", row$chr,
    ": ", round(as.numeric(row$region_start_cm), 1),
    "-", round(as.numeric(row$region_end_cm), 1),
    " cM"
  )
  
  if (cluster == "TOPREGION_5") {
    return(paste0(
      cluster, " (", interval, ") is a strong resistance/damage-per-herbivore module: ",
      "the B/Ticuman allele remains associated with lower damage after accounting for herbivore pressure."
    ))
  }
  
  if (cluster == "TOPREGION_23") {
    return(paste0(
      cluster, " (", interval, ") is a strong susceptibility module: ",
      "the B/Ticuman allele remains associated with higher early damage after accounting for larval or overall herbivore pressure."
    ))
  }
  
  if (cluster == "TOPREGION_3") {
    return(paste0(
      cluster, " (", interval, ") is a candidate chemical-defense module: ",
      "the B/Ticuman allele increases specific chemistry traits and tends to reduce herbivore clustering, ",
      "although measured chemistry does not fully explain the herbivore pattern."
    ))
  }
  
  if (cluster == "TOPREGION_8") {
    return(paste0(
      cluster, " (", interval, ") is a growth-mediated apparency candidate: ",
      "the B/Ticuman allele is associated with lower growth/height and lower herbivore pressure."
    ))
  }
  
  if (cluster == "TOPREGION_12") {
    return(paste0(
      cluster, " (", interval, ") is a possible chemistry-fitness trade-off candidate, ",
      "but conditional models provide weak support for a direct chemistry-mediated fitness effect."
    ))
  }
  
  if (cluster == "TOPREGION_20") {
    return(paste0(
      cluster, " (", interval, ") is a weaker mixed herbivore-chemistry module and should be treated as secondary or exploratory."
    ))
  }
  
  paste0(
    cluster, " (", interval, ") shows ",
    row$biological_interpretation_tags,
    ". Strongest effect: ",
    row$strongest_abs_trait,
    " = ",
    fmt_num(as.numeric(row$strongest_abs_effect), 2),
    " SD."
  )
}

############################################################
# 4. File checks
############################################################

needed <- c(
  EFFECT_FILE,
  PRIORITY_FILE,
  COND_RESULTS_FILE,
  COND_INTERP_FILE
)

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
  file.path(OUTDIR, "STEP10_file_check.csv")
)

cat("\nFile check:\n")
print(file_check)

if (!file.exists(EFFECT_FILE) || file.info(EFFECT_FILE)$size == 0) {
  stop("Missing Step 4 effect table: ", EFFECT_FILE)
}

if (!file.exists(PRIORITY_FILE) || file.info(PRIORITY_FILE)$size == 0) {
  stop("Missing Step 7 priority table: ", PRIORITY_FILE)
}

if (!file.exists(COND_RESULTS_FILE) || file.info(COND_RESULTS_FILE)$size == 0) {
  stop("Missing Step 9 conditional model results: ", COND_RESULTS_FILE)
}

############################################################
# 5. Read inputs
############################################################

effects <- fread(EFFECT_FILE)
priority <- fread(PRIORITY_FILE)

# Prefer interpretation table if available; otherwise use model results.
if (file.exists(COND_INTERP_FILE) && file.info(COND_INTERP_FILE)$size > 0) {
  cond <- fread(COND_INTERP_FILE)
} else {
  cond <- fread(COND_RESULTS_FILE)
}

############################################################
# 6. Clean Step 4 trait-level effect table
############################################################

effect_required <- c(
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "raw_trait",
  "trait_class",
  "BB_minus_AA_z"
)

missing_effect_cols <- setdiff(effect_required, names(effects))
if (length(missing_effect_cols) > 0) {
  stop("Missing required Step 4 columns: ", paste(missing_effect_cols, collapse = ", "))
}

effects[, cluster_id := as.character(cluster_id)]
effects[, chr := as.character(chr)]
effects[, chr_num := suppressWarnings(as.numeric(chr))]
effects[, raw_trait := as.character(raw_trait)]
effects[, trait_class := as.character(trait_class)]
effects[, module_type := as.character(module_type)]

to_numeric_cols(
  effects,
  c(
    "region_start_cm",
    "region_end_cm",
    "BB_minus_AA_z",
    "mean_z_AA",
    "mean_z_AB",
    "mean_z_BB",
    "mean_raw_AA",
    "mean_raw_AB",
    "mean_raw_BB",
    "additive_effect_z",
    "dominance_deviation_z",
    "abs_BB_minus_AA_z",
    "n_AA",
    "n_AB",
    "n_BB"
  )
)

if (!"abs_BB_minus_AA_z" %in% names(effects)) {
  effects[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]
}

effects[, B_Ticuman_effect_direction := fifelse(
  is.na(BB_minus_AA_z),
  "missing_effect",
  fifelse(
    BB_minus_AA_z > 0,
    "B_Ticuman_higher_than_A_Teotihuacan",
    fifelse(
      BB_minus_AA_z < 0,
      "B_Ticuman_lower_than_A_Teotihuacan",
      "weak_or_zero_difference"
    )
  )
)]

effects[, parent_aware_trait_effect := fifelse(
  is.na(BB_minus_AA_z),
  paste0("Effect missing for ", raw_trait),
  fifelse(
    BB_minus_AA_z > 0,
    paste0("B/Ticuman increases ", raw_trait, " by ", fmt_num(abs(BB_minus_AA_z), 2), " SD relative to A/Teotihuacan"),
    fifelse(
      BB_minus_AA_z < 0,
      paste0("B/Ticuman decreases ", raw_trait, " by ", fmt_num(abs(BB_minus_AA_z), 2), " SD relative to A/Teotihuacan"),
      paste0("B/Ticuman and A/Teotihuacan are similar for ", raw_trait)
    )
  )
)]

############################################################
# 7. Clean Step 7 priority table
############################################################

priority_required <- c(
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "priority_level",
  "priority_score",
  "evidence_confidence",
  "traits_in_module",
  "trait_classes",
  "n_AA",
  "n_AB",
  "n_BB",
  "min_genotype_n",
  "call_rate",
  "max_abs_BB_minus_AA_z",
  "strongest_abs_trait",
  "strongest_abs_effect",
  "biological_interpretation_tags",
  "parent_aware_effect_sentence",
  "recommended_next_action"
)

ensure_cols(priority, priority_required)

priority[, cluster_id := as.character(cluster_id)]
priority[, chr := as.character(chr)]
priority[, chr_num := suppressWarnings(as.numeric(chr))]
priority[, module_type := as.character(module_type)]
priority[, priority_level := as.character(priority_level)]
priority[, evidence_confidence := as.character(evidence_confidence)]

to_numeric_cols(
  priority,
  c(
    "region_start_cm",
    "region_end_cm",
    "priority_score",
    "n_AA",
    "n_AB",
    "n_BB",
    "min_genotype_n",
    "call_rate",
    "max_abs_BB_minus_AA_z",
    "strongest_abs_effect",
    "mean_effect_herbivore_pressure",
    "mean_effect_damage",
    "mean_effect_resistance",
    "mean_effect_chemistry",
    "mean_effect_growth_height",
    "mean_effect_fitness",
    "min_p_genotype",
    "n_nominal_p_lt_0_05"
  )
)

mean_class_cols <- c(
  "mean_effect_herbivore_pressure",
  "mean_effect_damage",
  "mean_effect_resistance",
  "mean_effect_chemistry",
  "mean_effect_growth_height",
  "mean_effect_fitness"
)

strongest_class_cols <- c(
  "strongest_trait_herbivore_pressure",
  "strongest_trait_damage",
  "strongest_trait_resistance",
  "strongest_trait_chemistry",
  "strongest_trait_growth_height",
  "strongest_trait_fitness"
)

ensure_cols(priority, mean_class_cols, fill = NA_real_)
ensure_cols(priority, strongest_class_cols, fill = NA_character_)

############################################################
# 8. Clean Step 9 conditional model table
############################################################

cond_required <- c(
  "cluster_id",
  "outcome_trait",
  "mediator_trait",
  "model_family",
  "biological_question",
  "model_status",
  "n_complete",
  "n_AA",
  "n_AB",
  "n_BB",
  "p_genotype_unadjusted",
  "p_genotype_given_mediator",
  "p_mediator_given_genotype",
  "p_interaction",
  "unadjusted_BB_minus_AA",
  "adjusted_BB_minus_AA",
  "attenuation_percent",
  "interpretation"
)

ensure_cols(cond, cond_required)

cond[, cluster_id := as.character(cluster_id)]
cond[, outcome_trait := as.character(outcome_trait)]
cond[, mediator_trait := as.character(mediator_trait)]
cond[, model_family := as.character(model_family)]
cond[, model_status := as.character(model_status)]

to_numeric_cols(
  cond,
  c(
    "n_complete",
    "n_AA",
    "n_AB",
    "n_BB",
    "p_genotype_unadjusted",
    "p_genotype_given_mediator",
    "p_mediator_given_genotype",
    "p_interaction",
    "r2_genotype_only",
    "r2_mediator_only",
    "r2_additive",
    "r2_interaction",
    "unadjusted_BB_minus_AA",
    "adjusted_BB_minus_AA",
    "attenuation_percent"
  )
)

cond[, model_ok := model_status == "ok"]

cond[, genotype_remains_after_mediator := model_ok &
       is.finite(p_genotype_given_mediator) &
       p_genotype_given_mediator < P_VALUE_CUTOFF]

cond[, mediator_supported_after_genotype := model_ok &
       is.finite(p_mediator_given_genotype) &
       p_mediator_given_genotype < P_VALUE_CUTOFF]

cond[, genotype_specific_slope := model_ok &
       is.finite(p_interaction) &
       p_interaction < P_VALUE_CUTOFF]

cond[, model_short_summary := paste0(
  outcome_trait,
  " ~ genotype + ",
  mediator_trait,
  " | pG_adj=",
  fmt_p(p_genotype_given_mediator),
  " | pMed=",
  fmt_p(p_mediator_given_genotype),
  " | adj_BB-AA=",
  fmt_num(adjusted_BB_minus_AA, 2),
  " | ",
  interpretation
)]

############################################################
# 9. Create conditional-model module summary
############################################################

conditional_summary <- cond[
  ,
  .(
    n_conditional_models = .N,
    n_models_ok = sum(model_ok, na.rm = TRUE),
    
    n_genotype_remains_after_mediator = sum(genotype_remains_after_mediator, na.rm = TRUE),
    n_mediator_supported_after_genotype = sum(mediator_supported_after_genotype, na.rm = TRUE),
    n_genotype_specific_slopes = sum(genotype_specific_slope, na.rm = TRUE),
    
    min_p_genotype_given_mediator = safe_min(p_genotype_given_mediator),
    min_p_mediator_given_genotype = safe_min(p_mediator_given_genotype),
    min_p_interaction = safe_min(p_interaction),
    
    strongest_adjusted_abs_BB_minus_AA = safe_max(abs(adjusted_BB_minus_AA)),
    conditional_model_summaries = paste(model_short_summary, collapse = " || ")
  ),
  by = cluster_id
]

conditional_summary[, conditional_support_level := fifelse(
  n_models_ok == 0,
  "no_conditional_model_available",
  fifelse(
    n_genotype_remains_after_mediator > 0 & n_mediator_supported_after_genotype > 0,
    "genotype_effect_remains_and_mediator_also_supported",
    fifelse(
      n_genotype_remains_after_mediator > 0,
      "genotype_effect_remains_after_mediator",
      fifelse(
        n_mediator_supported_after_genotype > 0,
        "mediator_supported_but_genotype_not_retained",
        "weak_or_no_conditional_support"
      )
    )
  )
)]

conditional_summary[, conditional_take_home := fifelse(
  conditional_support_level == "genotype_effect_remains_and_mediator_also_supported",
  "The genotype effect remains after accounting for the mediator, and the mediator also explains additional variation.",
  fifelse(
    conditional_support_level == "genotype_effect_remains_after_mediator",
    "The genotype effect remains after accounting for the mediator.",
    fifelse(
      conditional_support_level == "mediator_supported_but_genotype_not_retained",
      "The mediator explains variation, but the genotype effect is not clearly retained after adjustment.",
      fifelse(
        conditional_support_level == "weak_or_no_conditional_support",
        "The conditional models provide weak support for either genotype or mediator effects.",
        "No conditional model was available for this module."
      )
    )
  )
)]

fwrite(
  cond,
  file.path(OUTDIR, "STEP10_conditional_models_TRAIT_LEVEL.csv")
)

fwrite(
  conditional_summary,
  file.path(OUTDIR, "STEP10_conditional_models_MODULE_SUMMARY.csv")
)

############################################################
# 10. Create trait-level supplemental evidence table
############################################################

priority_small <- priority[
  ,
  .(
    cluster_id,
    priority_level,
    priority_score,
    evidence_confidence,
    biological_interpretation_tags,
    recommended_next_action
  )
]

trait_level_supplement <- merge(
  effects,
  priority_small,
  by = "cluster_id",
  all.x = TRUE
)

setorder(
  trait_level_supplement,
  chr_num,
  region_start_cm,
  cluster_id,
  trait_class,
  -abs_BB_minus_AA_z
)

fwrite(
  trait_level_supplement,
  file.path(OUTDIR, "STEP10_trait_level_effects_SUPPLEMENT.csv")
)

############################################################
# 11. Integrate priority table + conditional model summary
############################################################

integrated <- merge(
  priority,
  conditional_summary,
  by = "cluster_id",
  all.x = TRUE
)

# Fill conditional columns for modules without Step 9 models
num_cond_cols <- c(
  "n_conditional_models",
  "n_models_ok",
  "n_genotype_remains_after_mediator",
  "n_mediator_supported_after_genotype",
  "n_genotype_specific_slopes"
)

for (cc in num_cond_cols) {
  if (!cc %in% names(integrated)) integrated[, (cc) := 0]
  integrated[is.na(get(cc)), (cc) := 0]
}

ensure_cols(
  integrated,
  c(
    "conditional_support_level",
    "conditional_take_home",
    "conditional_model_summaries"
  ),
  fill = "No conditional model run for this module."
)

integrated[
  is.na(conditional_support_level) | conditional_support_level == "",
  conditional_support_level := "no_conditional_model_available"
]

integrated[
  is.na(conditional_take_home) | conditional_take_home == "",
  conditional_take_home := "No conditional model run for this module."
]

integrated[
  is.na(conditional_model_summaries) | conditional_model_summaries == "",
  conditional_model_summaries := "No conditional model run for this module."
]

integrated[, module_interval := paste0(
  "Chr ",
  chr,
  ": ",
  round(region_start_cm, 1),
  "-",
  round(region_end_cm, 1),
  " cM"
)]

integrated[, class_effect_summary := vapply(
  seq_len(.N),
  function(i) make_class_effect_summary(integrated[i]),
  character(1)
)]

############################################################
# 12. Final manuscript priority rules
############################################################

integrated[, priority_base := gsub("_but.*$", "", priority_level)]

integrated[, final_manuscript_priority := fifelse(
  priority_base == "very_high" & n_genotype_remains_after_mediator > 0,
  "main_text_core_result",
  fifelse(
    priority_base == "very_high",
    "main_text_candidate_module",
    fifelse(
      priority_base == "high" & n_genotype_remains_after_mediator > 0,
      "main_text_secondary_result",
      fifelse(
        priority_base == "high",
        "supplementary_high_interest",
        fifelse(
          priority_base == "medium",
          "supplementary_secondary",
          "supplementary_low_priority"
        )
      )
    )
  )
)]

integrated[
  grepl("caution|low_confidence", priority_level, ignore.case = TRUE) |
    grepl("low_confidence", evidence_confidence, ignore.case = TRUE),
  final_manuscript_priority := paste0(final_manuscript_priority, "_with_genotype_count_caution")
]

integrated[, final_priority_rank := fifelse(
  grepl("^main_text_core_result", final_manuscript_priority),
  1,
  fifelse(
    grepl("^main_text_candidate_module", final_manuscript_priority),
    2,
    fifelse(
      grepl("^main_text_secondary_result", final_manuscript_priority),
      3,
      fifelse(
        grepl("^supplementary_high_interest", final_manuscript_priority),
        4,
        fifelse(
          grepl("^supplementary_secondary", final_manuscript_priority),
          5,
          6
        )
      )
    )
  )
)]

integrated[, manuscript_result_sentence := vapply(
  seq_len(.N),
  function(i) make_final_sentence(integrated[i]),
  character(1)
)]

############################################################
# 13. Main manuscript-ready evidence table
############################################################

main_table_cols <- c(
  "final_manuscript_priority",
  "priority_level",
  "priority_score",
  "evidence_confidence",
  
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_interval",
  "module_type",
  
  "n_AA",
  "n_AB",
  "n_BB",
  "min_genotype_n",
  "call_rate",
  
  "n_traits",
  "n_trait_classes",
  "trait_classes",
  "traits_in_module",
  
  "class_effect_summary",
  "max_abs_BB_minus_AA_z",
  "strongest_abs_trait",
  "strongest_abs_effect",
  
  "strongest_positive_trait",
  "strongest_negative_trait",
  
  "biological_interpretation_tags",
  "conditional_support_level",
  "conditional_take_home",
  "n_conditional_models",
  "n_models_ok",
  "n_genotype_remains_after_mediator",
  "n_mediator_supported_after_genotype",
  "n_genotype_specific_slopes",
  "min_p_genotype_given_mediator",
  "min_p_mediator_given_genotype",
  "conditional_model_summaries",
  
  "manuscript_result_sentence",
  "parent_aware_effect_sentence",
  "recommended_next_action",
  
  "A_allele_origin",
  "B_allele_origin"
)

ensure_cols(integrated, main_table_cols)

manuscript_table <- integrated[, ..main_table_cols]

# Add chr_num and rank temporarily for ordering
manuscript_table[, chr_num := suppressWarnings(as.numeric(chr))]
manuscript_table[, final_priority_rank := integrated$final_priority_rank]

setorder(
  manuscript_table,
  final_priority_rank,
  -priority_score,
  chr_num,
  region_start_cm
)

# Remove temporary ordering columns from CSV
manuscript_table_export <- copy(manuscript_table)
manuscript_table_export[, final_priority_rank := NULL]
manuscript_table_export[, chr_num := NULL]

fwrite(
  manuscript_table_export,
  file.path(OUTDIR, "STEP10_integrated_manuscript_ready_evidence_TABLE.csv")
)

############################################################
# 14. Short table for main text
############################################################

main_text_short <- manuscript_table_export[
  grepl("^main_text", final_manuscript_priority),
  .(
    final_manuscript_priority,
    cluster_id,
    module_interval,
    module_type,
    traits_in_module,
    n_AA,
    n_AB,
    n_BB,
    class_effect_summary,
    conditional_support_level,
    biological_interpretation_tags,
    manuscript_result_sentence
  )
]

fwrite(
  main_text_short,
  file.path(OUTDIR, "STEP10_MAIN_TEXT_short_evidence_table.csv")
)

############################################################
# 15. Supplementary table
############################################################

supplementary_table <- manuscript_table_export[
  !grepl("^main_text", final_manuscript_priority)
]

fwrite(
  supplementary_table,
  file.path(OUTDIR, "STEP10_SUPPLEMENTARY_module_evidence_table.csv")
)

############################################################
# 16. Create manuscript-style text summary
############################################################

summary_lines <- c(
  "STEP 10 INTEGRATED QTL-MODULE EVIDENCE SUMMARY",
  "==============================================",
  "",
  paste0("A allele: ", A_ALLELE_ORIGIN),
  paste0("B allele: ", B_ALLELE_ORIGIN),
  "",
  "Interpretation rule:",
  "Positive BB_minus_AA_z means BB/Ticuman is higher than AA/Teotihuacan.",
  "Negative BB_minus_AA_z means BB/Ticuman is lower than AA/Teotihuacan.",
  "",
  "Recommended main-text modules:",
  ""
)

main_n <- nrow(main_text_short)

if (main_n == 0) {
  summary_lines <- c(summary_lines, "No modules classified as main-text modules.")
} else {
  
  for (i in seq_len(main_n)) {
    
    row <- main_text_short[i]
    
    summary_lines <- c(
      summary_lines,
      paste0(
        i,
        ". ",
        row$cluster_id,
        " | ",
        row$module_interval,
        " | ",
        row$final_manuscript_priority
      ),
      paste0("   Traits: ", row$traits_in_module),
      paste0("   Genotypes: AA=", row$n_AA, ", AB=", row$n_AB, ", BB=", row$n_BB),
      paste0("   Class effects: ", row$class_effect_summary),
      paste0("   Conditional support: ", row$conditional_support_level),
      paste0("   Interpretation: ", row$biological_interpretation_tags),
      paste0("   Manuscript sentence: ", row$manuscript_result_sentence),
      ""
    )
  }
}

summary_lines <- c(
  summary_lines,
  "",
  "Suggested manuscript figure focus:",
  "",
  "Figure 1: Genomic QTL-module map.",
  "Figure 2: BB-AA effect-size heatmap.",
  "Figure 3: Phenotype-vs-genotype plots for TOPREGION_5 and TOPREGION_23.",
  "Figure 4: Conditional model plots for TOPREGION_5 and TOPREGION_23.",
  "Supplementary figures: TOPREGION_3, TOPREGION_8, TOPREGION_12, TOPREGION_20, and remaining secondary modules.",
  "",
  "Important technical note:",
  "Before final manuscript interpretation, explicitly confirm that AA = Teotihuacan homozygote and BB = Ticuman homozygote at the representative QTL markers."
)

writeLines(
  summary_lines,
  file.path(OUTDIR, "STEP10_integrated_evidence_SUMMARY.txt")
)

############################################################
# 17. Step 10 summary
############################################################

step10_summary <- data.table(
  item = c(
    "n_modules_total",
    "n_main_text_modules",
    "n_main_text_core_modules",
    "n_candidate_main_text_modules",
    "n_supplementary_modules",
    "n_trait_level_effect_rows",
    "n_conditional_model_rows",
    "output_folder"
  ),
  value = c(
    nrow(manuscript_table_export),
    nrow(main_text_short),
    sum(grepl("^main_text_core_result", manuscript_table_export$final_manuscript_priority)),
    sum(grepl("^main_text_candidate_module", manuscript_table_export$final_manuscript_priority)),
    nrow(supplementary_table),
    nrow(trait_level_supplement),
    nrow(cond),
    OUTDIR
  )
)

fwrite(
  step10_summary,
  file.path(OUTDIR, "STEP10_summary.csv")
)

cat("\nSTEP 10 summary:\n")
print(step10_summary)

cat("\nMain-text short evidence table:\n")
print(main_text_short)

cat("\n############################################################\n")
cat("STEP 10 FINISHED.\n")
cat("Integrated manuscript-ready evidence tables were created.\n")
cat("No QTL analyses were rerun.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")