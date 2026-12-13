############################################################
# Transform selected TEO phenotype traits for R/qtl2
#
# Input:
#   phenotypes_TEO_all_traits_matched_to_cov_order_Rqtl2.csv
#
# Output:
#   phenotypes_TEO_selected_traits_RAW.csv
#   phenotypes_TEO_selected_traits_TRANSFORMED_for_Rqtl2.csv
#   transformation_summary_TEO.csv
#
# Notes:
#   - seeds is a count variable, so the main QTL trait is log1p(seeds)
#   - survival is converted to 1/0 for binary QTL scan
#   - damage and resistance percentages are logit-transformed
#   - chemistry traits are log1p-transformed
############################################################

############################################################
# 1. Load libraries
############################################################

library(tidyverse)

############################################################
# 2. Input and output settings
############################################################

input_file <- "phenotypes_TEO_with_derived_traits.csv"

out_raw <- "phenotypes_TEO_selected_traits_RAW.csv"
out_transformed <- "phenotypes_TEO_selected_traits_TRANSFORMED_for_Rqtl2.csv"
out_summary <- "transformation_summary_TEO.csv"

############################################################
# 3. Read phenotype file
############################################################

pheno <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)

if (!"genotypes_ids" %in% names(pheno)) {
  stop("The phenotype file must contain a column named 'genotypes_ids'.")
}

############################################################
# 4. Define traits to keep
############################################################

height_traits <- c("alt1", "alt2", "alt3", "alt4")

growth_traits <- c("rgr", "height_slope")

damage_traits <- c("dam1", "dam2", "dam3", "dam4", "dam5")

resistance_traits <- c("r1", "r2", "r3", "r4", "r5")

chemistry_traits <- c(
  "ratio_3-hydroxy-6-tigloyloxytropane",
  "Ratio_anisodamine",
  "ratio_atropine",
  "ratio_triterpenoid",
  "ratio_scopolamine",
  "ratio_phenylacetaldehyde",
  "ratio_pyrroline",
  "tot_ratio_alkaloids"
)

fitness_traits <- c("survival", "seeds", "wi_fitness")

derived_traits <- c(
  "damage_AUC",
  "damage_slope",
  "resistance_AUC"
)

selected_traits <- c(
  height_traits,
  growth_traits,
  damage_traits,
  resistance_traits,
  chemistry_traits,
  fitness_traits,
  derived_traits
)

selected_traits <- intersect(selected_traits, names(pheno))

missing_selected_traits <- setdiff(
  c(height_traits, growth_traits, damage_traits, resistance_traits,
    chemistry_traits, fitness_traits, derived_traits),
  names(pheno)
)

if (length(missing_selected_traits) > 0) {
  warning(
    "The following expected traits were not found in the phenotype file:\n",
    paste(missing_selected_traits, collapse = ", ")
  )
}

############################################################
# 5. Create raw selected-trait database
############################################################

pheno_raw <- pheno[, c("genotypes_ids", selected_traits), drop = FALSE]

write.csv(
  pheno_raw,
  out_raw,
  row.names = FALSE,
  na = ""
)

############################################################
# 6. Helper functions
############################################################

# Convert character/numeric columns safely to numeric
to_numeric_safe <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

# Logit transformation for percentages from 0 to 100.
# The +0.5 and /101 adjustment avoids infinite values for 0 and 100.
logit_percent_0_100 <- function(x) {
  x <- to_numeric_safe(x)
  p <- (x + 0.5) / 101
  log(p / (1 - p))
}

# Logit transformation for proportions from 0 to 1.
# This is used for AUC traits after scaling them to a 0-1 range.
logit_proportion_0_1 <- function(p) {
  p <- to_numeric_safe(p)
  p <- pmin(pmax(p, 0), 1)
  p_adj <- (p * 100 + 0.5) / 101
  log(p_adj / (1 - p_adj))
}

# Z-score standardization
zscore <- function(x) {
  x <- to_numeric_safe(x)
  as.numeric(scale(x))
}

# Rank-based inverse normal transformation.
# Useful as a sensitivity transformation for strongly skewed traits.
rank_inverse_normal <- function(x) {
  x <- to_numeric_safe(x)
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)
  if (sum(ok) < 3) return(out)
  r <- rank(x[ok], ties.method = "average")
  out[ok] <- qnorm((r - 0.5) / sum(ok))
  out
}

# Safe names for transformed chemistry traits
safe_trait_name <- function(x) {
  x <- make.names(x)
  x <- gsub("\\.+", "_", x)
  x <- gsub("_$", "", x)
  x
}

############################################################
# 7. Start transformed database
############################################################

pheno_trans <- data.frame(
  genotypes_ids = pheno$genotypes_ids,
  stringsAsFactors = FALSE
)

############################################################
# 8. Height traits: raw and z-scaled
############################################################

for (tr in height_traits) {
  if (tr %in% names(pheno)) {
    x <- to_numeric_safe(pheno[[tr]])
    
    # Raw trait
    pheno_trans[[tr]] <- x
    
    # Z-scaled version
    pheno_trans[[paste0(tr, "_z")]] <- zscore(x)
  }
}

############################################################
# 9. RGR and height_slope: raw and z-scaled
############################################################

for (tr in growth_traits) {
  if (tr %in% names(pheno)) {
    x <- to_numeric_safe(pheno[[tr]])
    
    # Raw trait
    pheno_trans[[tr]] <- x
    
    # Z-scaled version
    pheno_trans[[paste0(tr, "_z")]] <- zscore(x)
  }
}

############################################################
# 10. Damage percentages: logit-transformed
############################################################

for (tr in damage_traits) {
  if (tr %in% names(pheno)) {
    x <- to_numeric_safe(pheno[[tr]])
    
    # Keep raw percentage for reference
    pheno_trans[[tr]] <- x
    
    # Main QTL trait
    pheno_trans[[paste0(tr, "_logit")]] <- logit_percent_0_100(x)
  }
}

############################################################
# 11. Resistance percentages: logit-transformed
############################################################

for (tr in resistance_traits) {
  if (tr %in% names(pheno)) {
    x <- to_numeric_safe(pheno[[tr]])
    
    # Keep raw percentage for reference
    pheno_trans[[tr]] <- x
    
    # Main QTL trait
    pheno_trans[[paste0(tr, "_logit")]] <- logit_percent_0_100(x)
  }
}

############################################################
# 12. Damage AUC and resistance AUC
############################################################

# If damage_AUC and resistance_AUC were calculated from five
# equally spaced percentage measurements, then the maximum possible
# AUC is 100 * 4 = 400.
#
# If your AUC was calculated differently, change max_auc accordingly.

max_auc <- 400

if ("damage_AUC" %in% names(pheno)) {
  x <- to_numeric_safe(pheno$damage_AUC)
  
  pheno_trans$damage_AUC <- x
  pheno_trans$damage_AUC_z <- zscore(x)
  
  pheno_trans$damage_AUC_prop <- x / max_auc
  pheno_trans$damage_AUC_logit <- logit_proportion_0_1(pheno_trans$damage_AUC_prop)
}

if ("resistance_AUC" %in% names(pheno)) {
  x <- to_numeric_safe(pheno$resistance_AUC)
  
  pheno_trans$resistance_AUC <- x
  pheno_trans$resistance_AUC_z <- zscore(x)
  
  pheno_trans$resistance_AUC_prop <- x / max_auc
  pheno_trans$resistance_AUC_logit <- logit_proportion_0_1(pheno_trans$resistance_AUC_prop)
}

############################################################
# 13. Damage slope: raw and z-scaled
############################################################

if ("damage_slope" %in% names(pheno)) {
  x <- to_numeric_safe(pheno$damage_slope)
  
  pheno_trans$damage_slope <- x
  pheno_trans$damage_slope_z <- zscore(x)
}

############################################################
# 14. Chemistry traits: log1p transformation
############################################################

for (tr in chemistry_traits) {
  if (tr %in% names(pheno)) {
    x <- to_numeric_safe(pheno[[tr]])
    
    safe_name <- safe_trait_name(tr)
    
    # Keep raw chemistry value for reference
    pheno_trans[[safe_name]] <- x
    
    # Main QTL trait
    pheno_trans[[paste0("log1p_", safe_name)]] <- log1p(x)
    
    # Z-scaled log1p trait
    pheno_trans[[paste0("log1p_", safe_name, "_z")]] <- zscore(log1p(x))
  }
}

############################################################
# 15. Seeds: count trait
############################################################

# Important:
# seeds is a count variable.
# R/qtl2 scan1() does not fit a Poisson or negative-binomial model
# directly for count phenotypes.
#
# Therefore, the recommended main QTL phenotype is:
#   seeds_log1p = log(1 + seeds)
#
# This keeps the trait quantitative while reducing skew caused by
# large counts and many zeros.

if ("seeds" %in% names(pheno)) {
  x <- to_numeric_safe(pheno$seeds)
  
  # Raw count, retained for reference
  pheno_trans$seeds <- x
  
  # Main count-derived QTL phenotype
  pheno_trans$seeds_log1p <- log1p(x)
  
  # Z-scaled log count
  pheno_trans$seeds_log1p_z <- zscore(log1p(x))
  
  # Optional sensitivity transformation
  pheno_trans$seeds_rankINT <- rank_inverse_normal(x)
  
  # Optional binary reproduction trait.
  # This is NOT the main seeds trait.
  # It asks only whether the plant produced any seed.
  pheno_trans$seeded_binary_optional <- ifelse(
    is.na(x),
    NA,
    ifelse(x > 0, 1, 0)
  )
}

############################################################
# 16. Survival: alive/dead to 1/0
############################################################

if ("survival" %in% names(pheno)) {
  
  surv <- tolower(trimws(as.character(pheno$survival)))
  
  pheno_trans$survival_binary <- case_when(
    surv %in% c("alive", "live", "living", "1", "yes") ~ 1,
    surv %in% c("dead", "0", "no") ~ 0,
    TRUE ~ NA_real_
  )
}

############################################################
# 17. Relative fitness
############################################################

if ("wi_fitness" %in% names(pheno)) {
  x <- to_numeric_safe(pheno$wi_fitness)
  
  # Raw relative fitness
  pheno_trans$wi_fitness <- x
  
  # Main transformed version
  pheno_trans$wi_fitness_log1p <- log1p(x)
  
  # Z-scaled transformed version
  pheno_trans$wi_fitness_log1p_z <- zscore(log1p(x))
  
  # Optional rank-normalized sensitivity version
  pheno_trans$wi_fitness_rankINT <- rank_inverse_normal(x)
}

############################################################
# 18. Create a reduced QTL-ready database
############################################################

# This contains only the recommended primary QTL phenotypes.
# Raw columns are not included except for height/growth traits,
# because those can be mapped directly.

recommended_qtl_traits <- c(
  # Height and growth
  "alt1",
  "alt2",
  "alt3",
  "alt4",
  "rgr",
  "height_slope",
  
  # Optional standardized growth traits
  "alt1_z",
  "alt2_z",
  "alt3_z",
  "alt4_z",
  "rgr_z",
  "height_slope_z",
  
  # Damage logit traits
  paste0(damage_traits, "_logit"),
  
  # Resistance logit traits
  paste0(resistance_traits, "_logit"),
  
  # Damage and resistance AUC
  "damage_AUC_logit",
  "resistance_AUC_logit",
  
  # Damage slope
  "damage_slope",
  "damage_slope_z",
  
  # Chemistry log1p traits
  paste0("log1p_", safe_trait_name(chemistry_traits)),
  paste0("log1p_", safe_trait_name(chemistry_traits), "_z"),
  
  # Seeds as count-derived trait
  "seeds_log1p",
  "seeds_log1p_z",
  "seeds_rankINT",
  
  # Optional binary reproduction trait
  "seeded_binary_optional",
  
  # Survival
  "survival_binary",
  
  # Relative fitness
  "wi_fitness",
  "wi_fitness_log1p",
  "wi_fitness_log1p_z",
  "wi_fitness_rankINT"
)

recommended_qtl_traits <- intersect(recommended_qtl_traits, names(pheno_trans))

pheno_qtl_ready <- pheno_trans[, c("genotypes_ids", recommended_qtl_traits), drop = FALSE]

############################################################
# 19. Export transformed databases
############################################################

write.csv(
  pheno_trans,
  "phenotypes_TEO_all_selected_traits_with_raw_and_transformations.csv",
  row.names = FALSE,
  na = ""
)

write.csv(
  pheno_qtl_ready,
  out_transformed,
  row.names = FALSE,
  na = ""
)

############################################################
# 20. Export one CSV per transformed trait
############################################################

dir.create("per_transformed_trait_csv", showWarnings = FALSE)

for (tr in recommended_qtl_traits) {
  out <- pheno_qtl_ready[, c("genotypes_ids", tr), drop = FALSE]
  
  write.csv(
    out,
    file = file.path("per_transformed_trait_csv", paste0(tr, ".csv")),
    row.names = FALSE,
    na = ""
  )
}

############################################################
# 21. Create transformation summary
############################################################

summary_df <- tibble(
  trait = recommended_qtl_traits,
  n_non_missing = sapply(pheno_qtl_ready[recommended_qtl_traits], function(x) sum(!is.na(x))),
  mean = sapply(pheno_qtl_ready[recommended_qtl_traits], function(x) mean(x, na.rm = TRUE)),
  sd = sapply(pheno_qtl_ready[recommended_qtl_traits], function(x) sd(x, na.rm = TRUE)),
  min = sapply(pheno_qtl_ready[recommended_qtl_traits], function(x) min(x, na.rm = TRUE)),
  max = sapply(pheno_qtl_ready[recommended_qtl_traits], function(x) max(x, na.rm = TRUE))
)

write.csv(
  summary_df,
  out_summary,
  row.names = FALSE,
  na = ""
)

############################################################
# 22. Print final message
############################################################

cat("\nDone.\n")
cat("Raw selected-trait file written to:\n  ", out_raw, "\n")
cat("Full transformed file written to:\n  phenotypes_TEO_all_selected_traits_with_raw_and_transformations.csv\n")
cat("Recommended R/qtl2 transformed phenotype file written to:\n  ", out_transformed, "\n")
cat("One CSV per transformed trait written to:\n  per_transformed_trait_csv/\n")
cat("Transformation summary written to:\n  ", out_summary, "\n\n")

cat("Important QTL interpretation notes:\n")
cat("- Use seeds_log1p or seeds_log1p_z as the main seed-count phenotype.\n")
cat("- seeded_binary_optional is only an optional reproduction/no-reproduction trait.\n")
cat("- Use survival_binary with model = 'binary' in R/qtl2.\n")
cat("- Use normal model for the other transformed quantitative traits.\n")
