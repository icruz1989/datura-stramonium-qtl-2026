############################################################
# STEP 4 ONLY:
# Calculate module-level genotype effects
#
# This script:
#   1. Calculates phenotype means for AA / AB / BB
#   2. Calculates BB - AA raw effects
#   3. Calculates BB - AA standardized effects
#   4. Calculates additive-like and dominance-like effects
#   5. Runs simple lm tests: phenotype_z ~ module_genotype
#
# This script does NOT make plots yet.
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

STEP3_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP3_module_genotypes")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP4_effect_sizes")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

############################################################
# 2. File check
############################################################

if (!file.exists(LONG_FILE)) {
  stop("Missing Step 3 long database: ", LONG_FILE)
}

if (file.info(LONG_FILE)$size == 0) {
  stop("Step 3 long database exists but is empty: ", LONG_FILE)
}

############################################################
# 3. Read Step 3 database
############################################################

dt <- fread(LONG_FILE)

cat("\nRead Step 3 long database:\n")
cat("Rows:", nrow(dt), "\n")
cat("Columns:", ncol(dt), "\n")

required_cols <- c(
  "genotypes_ids",
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "module_genotype",
  "raw_trait",
  "trait_class",
  "phenotype",
  "phenotype_z"
)

missing_cols <- setdiff(required_cols, names(dt))
if (length(missing_cols) > 0) {
  stop("Missing required columns in Step 3 long database: ",
       paste(missing_cols, collapse = ", "))
}

############################################################
# 4. Clean variables
############################################################

dt[, cluster_id := as.character(cluster_id)]
dt[, chr := as.character(chr)]
dt[, raw_trait := as.character(raw_trait)]
dt[, trait_class := as.character(trait_class)]
dt[, module_type := as.character(module_type)]
dt[, module_genotype := as.character(module_genotype)]

dt[, phenotype := as.numeric(phenotype)]
dt[, phenotype_z := as.numeric(phenotype_z)]

# Keep only standard genotype classes
dt <- dt[module_genotype %in% c("AA", "AB", "BB")]

dt[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]

############################################################
# 5. Genotype group means
############################################################

group_means <- dt[
  !is.na(phenotype) & !is.na(module_genotype),
  .(
    n = .N,
    
    mean_raw = mean(phenotype, na.rm = TRUE),
    sd_raw = sd(phenotype, na.rm = TRUE),
    se_raw = sd(phenotype, na.rm = TRUE) / sqrt(.N),
    
    mean_z = mean(phenotype_z, na.rm = TRUE),
    sd_z = sd(phenotype_z, na.rm = TRUE),
    se_z = sd(phenotype_z, na.rm = TRUE) / sqrt(.N)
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

setorder(
  group_means,
  chr,
  region_start_cm,
  cluster_id,
  trait_class,
  raw_trait,
  module_genotype
)

fwrite(
  group_means,
  file.path(OUTDIR, "STEP4_genotype_group_means_LONG.csv")
)

############################################################
# 6. Wide effect-size table
############################################################

effect_wide <- dcast(
  group_means,
  cluster_id +
    chr +
    region_start_cm +
    region_end_cm +
    module_type +
    raw_trait +
    trait_class ~ module_genotype,
  value.var = c(
    "n",
    "mean_raw",
    "sd_raw",
    "se_raw",
    "mean_z",
    "sd_z",
    "se_z"
  )
)

# Add missing columns if one genotype class is absent in some datasets
needed_wide_cols <- c(
  "n_AA", "n_AB", "n_BB",
  "mean_raw_AA", "mean_raw_AB", "mean_raw_BB",
  "mean_z_AA", "mean_z_AB", "mean_z_BB"
)

for (cc in needed_wide_cols) {
  if (!cc %in% names(effect_wide)) {
    effect_wide[, (cc) := NA_real_]
  }
}

############################################################
# 7. Calculate effect sizes
############################################################

effect_wide[, BB_minus_AA_raw := mean_raw_BB - mean_raw_AA]
effect_wide[, AB_minus_AA_raw := mean_raw_AB - mean_raw_AA]
effect_wide[, BB_minus_AB_raw := mean_raw_BB - mean_raw_AB]

effect_wide[, BB_minus_AA_z := mean_z_BB - mean_z_AA]
effect_wide[, AB_minus_AA_z := mean_z_AB - mean_z_AA]
effect_wide[, BB_minus_AB_z := mean_z_BB - mean_z_AB]

# Additive-like effect:
# Half the difference between BB and AA.
effect_wide[, additive_effect_z := BB_minus_AA_z / 2]

# Dominance deviation:
# How far AB is from the midpoint between AA and BB.
effect_wide[, midparent_z := (mean_z_AA + mean_z_BB) / 2]
effect_wide[, dominance_deviation_z := mean_z_AB - midparent_z]

# Direction
effect_wide[, direction_BB_vs_AA := fifelse(
  is.na(BB_minus_AA_z),
  NA_character_,
  fifelse(BB_minus_AA_z > 0,
          "BB_higher_than_AA",
          fifelse(BB_minus_AA_z < 0,
                  "BB_lower_than_AA",
                  "BB_equal_AA"))
)]

effect_wide[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]

# Genotype pattern label
effect_wide[, genotype_pattern_z := fifelse(
  is.na(mean_z_AA) | is.na(mean_z_AB) | is.na(mean_z_BB),
  "incomplete_genotype_classes",
  fifelse(mean_z_AA < mean_z_AB & mean_z_AB < mean_z_BB,
          "AA_low_AB_mid_BB_high",
          fifelse(mean_z_AA > mean_z_AB & mean_z_AB > mean_z_BB,
                  "AA_high_AB_mid_BB_low",
                  fifelse(mean_z_AB > mean_z_AA & mean_z_AB > mean_z_BB,
                          "AB_highest",
                          fifelse(mean_z_AB < mean_z_AA & mean_z_AB < mean_z_BB,
                                  "AB_lowest",
                                  "non_monotonic_or_flat"))))
)]

setorder(
  effect_wide,
  chr,
  region_start_cm,
  cluster_id,
  trait_class,
  raw_trait
)

fwrite(
  effect_wide,
  file.path(OUTDIR, "STEP4_module_trait_effect_size_summary.csv")
)

############################################################
# 8. Simple genotype-effect tests
############################################################

run_lm_test <- function(subdt) {
  
  subdt <- subdt[
    !is.na(phenotype_z) &
      !is.na(module_genotype)
  ]
  
  if (nrow(subdt) < 10) {
    return(data.table(
      n = nrow(subdt),
      p_genotype = NA_real_,
      r2 = NA_real_,
      note = "too_few_observations"
    ))
  }
  
  if (uniqueN(subdt$module_genotype) < 2) {
    return(data.table(
      n = nrow(subdt),
      p_genotype = NA_real_,
      r2 = NA_real_,
      note = "fewer_than_two_genotype_classes"
    ))
  }
  
  fit <- tryCatch(
    lm(phenotype_z ~ module_genotype, data = subdt),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(data.table(
      n = nrow(subdt),
      p_genotype = NA_real_,
      r2 = NA_real_,
      note = "lm_failed"
    ))
  }
  
  a <- tryCatch(
    anova(fit),
    error = function(e) NULL
  )
  
  if (is.null(a)) {
    return(data.table(
      n = nrow(subdt),
      p_genotype = NA_real_,
      r2 = summary(fit)$r.squared,
      note = "anova_failed"
    ))
  }
  
  data.table(
    n = nrow(subdt),
    p_genotype = a["module_genotype", "Pr(>F)"],
    r2 = summary(fit)$r.squared,
    note = "ok"
  )
}

lm_tests <- dt[
  ,
  run_lm_test(.SD),
  by = .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type,
    raw_trait,
    trait_class
  )
]

setorder(
  lm_tests,
  chr,
  region_start_cm,
  cluster_id,
  trait_class,
  raw_trait
)

fwrite(
  lm_tests,
  file.path(OUTDIR, "STEP4_lm_genotype_effect_tests.csv")
)

############################################################
# 9. Heatmap-ready effect-size matrix
############################################################

heatmap_ready <- effect_wide[
  ,
  .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type,
    raw_trait,
    trait_class,
    BB_minus_AA_z
  )
]

heatmap_matrix <- dcast(
  heatmap_ready,
  cluster_id + chr + region_start_cm + region_end_cm + module_type ~ raw_trait,
  value.var = "BB_minus_AA_z"
)

setorder(
  heatmap_matrix,
  chr,
  region_start_cm,
  cluster_id
)

fwrite(
  heatmap_matrix,
  file.path(OUTDIR, "STEP4_effect_size_heatmap_ready_BB_minus_AA_z.csv")
)

############################################################
# 10. Direction summary by module
############################################################

direction_summary <- effect_wide[
  ,
  .(
    n_traits = .N,
    n_BB_higher_than_AA = sum(direction_BB_vs_AA == "BB_higher_than_AA", na.rm = TRUE),
    n_BB_lower_than_AA = sum(direction_BB_vs_AA == "BB_lower_than_AA", na.rm = TRUE),
    strongest_trait_by_abs_effect = raw_trait[which.max(abs_BB_minus_AA_z)],
    strongest_trait_class = trait_class[which.max(abs_BB_minus_AA_z)],
    strongest_abs_BB_minus_AA_z = max(abs_BB_minus_AA_z, na.rm = TRUE)
  ),
  by = .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type
  )
]

setorder(
  direction_summary,
  chr,
  region_start_cm,
  cluster_id
)

fwrite(
  direction_summary,
  file.path(OUTDIR, "STEP4_trait_effect_direction_summary.csv")
)

############################################################
# 11. Summary
############################################################

step4_summary <- data.table(
  item = c(
    "n_rows_step3_long_used",
    "n_genotype_group_mean_rows",
    "n_module_trait_effect_rows",
    "n_lm_tests",
    "n_modules",
    "n_unique_traits",
    "largest_abs_BB_minus_AA_z"
  ),
  value = c(
    nrow(dt),
    nrow(group_means),
    nrow(effect_wide),
    nrow(lm_tests),
    uniqueN(effect_wide$cluster_id),
    uniqueN(effect_wide$raw_trait),
    max(effect_wide$abs_BB_minus_AA_z, na.rm = TRUE)
  )
)

fwrite(
  step4_summary,
  file.path(OUTDIR, "STEP4_summary.csv")
)

cat("\nSTEP 4 summary:\n")
print(step4_summary)

cat("\n############################################################\n")
cat("STEP 4 FINISHED.\n")
cat("Effect-size tables were created.\n")
cat("No plots were created yet.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")