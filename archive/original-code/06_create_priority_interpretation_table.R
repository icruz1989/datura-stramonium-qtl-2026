############################################################
# STEP 7 ONLY:
# Create priority interpretation table for QTL modules
#
# Uses:
#   Step 3:
#     STEP3_module_genotype_call_QC.csv
#     STEP3_module_genotype_phenotype_LONG.csv
#
#   Step 4:
#     STEP4_module_trait_effect_size_summary.csv
#     STEP4_lm_genotype_effect_tests.csv
#
# Outputs:
#   Module_effect_analysis_STEP7_priority_interpretation/
#
# This script does NOT rerun QTLs.
# This script does NOT recalculate genotype probabilities.
# This script does NOT make phenotype plots.
############################################################

required_pkgs <- c("data.table")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(data.table)

############################################################
# 1. User settings
############################################################

ROOT_DIR <- getwd()

STEP3_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP3_module_genotypes")
STEP4_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP4_effect_sizes")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP7_priority_interpretation")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Parent interpretation.
# According to your cross:
#   A = Teotihuacan grandparent allele, low tropane alkaloids
#   B = Ticuman grandparent allele, high tropane alkaloids
A_ALLELE_ORIGIN <- "A = Teotihuacan allele, low tropane-alkaloid parent"
B_ALLELE_ORIGIN <- "B = Ticuman allele, high tropane-alkaloid parent"

# Effect interpretation:
#   BB_minus_AA_z > 0 means the Ticuman homozygote has higher phenotype
#   BB_minus_AA_z < 0 means the Ticuman homozygote has lower phenotype
EFFECT_WEAK_THRESHOLD <- 0.20
EFFECT_STRONG_THRESHOLD <- 0.70
EFFECT_VERY_STRONG_THRESHOLD <- 1.00

# Genotype-count interpretation
MIN_N_GOOD <- 10
MIN_N_MODERATE <- 5
MIN_CALL_RATE_GOOD <- 0.80

############################################################
# 2. Input files
############################################################

GENO_QC_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_call_QC.csv"
)

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

EFFECT_FILE <- file.path(
  STEP4_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

LM_FILE <- file.path(
  STEP4_DIR,
  "STEP4_lm_genotype_effect_tests.csv"
)

############################################################
# 3. Helper functions
############################################################

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

safe_paste <- function(x) {
  x <- unique(as.character(x[!is.na(x) & x != ""]))
  if (length(x) == 0) return("")
  paste(sort(x), collapse = "; ")
}

safe_strongest_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  as.character(trait[ok][which.max(abs(effect[ok]))])
}

safe_strongest_effect <- function(effect) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_real_)
  effect[ok][which.max(abs(effect[ok]))]
}

safe_positive_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  if (!any(effect[ok] > 0)) return(NA_character_)
  as.character(trait[ok][which.max(effect[ok])])
}

safe_negative_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  if (!any(effect[ok] < 0)) return(NA_character_)
  as.character(trait[ok][which.min(effect[ok])])
}

effect_direction_label <- function(x, weak_threshold = EFFECT_WEAK_THRESHOLD) {
  out <- rep("effect_missing", length(x))
  out[is.finite(x) & x > weak_threshold] <- "B_Ticuman_higher_than_A_Teotihuacan"
  out[is.finite(x) & x < -weak_threshold] <- "B_Ticuman_lower_than_A_Teotihuacan"
  out[is.finite(x) & abs(x) <= weak_threshold] <- "weak_or_no_difference"
  out
}

class_direction_label <- function(x, weak_threshold = EFFECT_WEAK_THRESHOLD) {
  if (!is.finite(x)) return("missing")
  if (x > weak_threshold) return("B_higher")
  if (x < -weak_threshold) return("B_lower")
  "weak_or_mixed"
}

make_count_flag <- function(n_AA, n_AB, n_BB, call_rate) {
  
  counts <- c(n_AA, n_AB, n_BB)
  counts[is.na(counts)] <- 0
  
  n_classes <- sum(counts > 0)
  min_n <- min(counts)
  
  if (n_classes < 3) {
    return("low_confidence_missing_genotype_class")
  }
  
  if (min_n < MIN_N_MODERATE) {
    return("low_confidence_small_genotype_class")
  }
  
  if (min_n < MIN_N_GOOD) {
    return("moderate_confidence_small_genotype_class")
  }
  
  if (!is.na(call_rate) && call_rate < MIN_CALL_RATE_GOOD) {
    return("moderate_confidence_low_call_rate")
  }
  
  "good_genotype_balance"
}

############################################################
# 4. File checks
############################################################

needed <- c(GENO_QC_FILE, LONG_FILE, EFFECT_FILE, LM_FILE)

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
  file.path(OUTDIR, "STEP7_file_check.csv")
)

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop("Some required Step 7 input files are missing or empty. Check STEP7_file_check.csv")
}

############################################################
# 5. Read input tables
############################################################

geno_qc <- fread(GENO_QC_FILE)
long_dt <- fread(LONG_FILE)
effects <- fread(EFFECT_FILE)
lm_tests <- fread(LM_FILE)

############################################################
# 6. Clean effect table
############################################################

required_effect_cols <- c(
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "raw_trait",
  "trait_class",
  "BB_minus_AA_z"
)

missing_effect_cols <- setdiff(required_effect_cols, names(effects))
if (length(missing_effect_cols) > 0) {
  stop("Missing required columns in effect table: ",
       paste(missing_effect_cols, collapse = ", "))
}

effects[, cluster_id := as.character(cluster_id)]
effects[, chr := as.character(chr)]
effects[, chr_num := suppressWarnings(as.numeric(chr))]
effects[, region_start_cm := as.numeric(region_start_cm)]
effects[, region_end_cm := as.numeric(region_end_cm)]
effects[, module_type := as.character(module_type)]
effects[, raw_trait := as.character(raw_trait)]
effects[, trait_class := as.character(trait_class)]
effects[, BB_minus_AA_z := as.numeric(BB_minus_AA_z)]
effects[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]

effects[, B_vs_A_direction := effect_direction_label(BB_minus_AA_z)]

effects[, allele_effect_plain_english := fifelse(
  B_vs_A_direction == "B_Ticuman_higher_than_A_Teotihuacan",
  paste0("B/Ticuman allele increases ", raw_trait),
  fifelse(
    B_vs_A_direction == "B_Ticuman_lower_than_A_Teotihuacan",
    paste0("B/Ticuman allele decreases ", raw_trait),
    fifelse(
      B_vs_A_direction == "weak_or_no_difference",
      paste0("B/Ticuman allele has weak or no effect on ", raw_trait),
      paste0("Effect missing for ", raw_trait)
    )
  )
)]

############################################################
# 7. Add lm test information
############################################################

lm_tests[, cluster_id := as.character(cluster_id)]
lm_tests[, raw_trait := as.character(raw_trait)]

lm_keep <- lm_tests[
  ,
  .(
    cluster_id,
    raw_trait,
    lm_n = n,
    p_genotype,
    r2_genotype = r2,
    lm_note = note
  )
]

effects <- merge(
  effects,
  lm_keep,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

############################################################
# 8. Clean genotype QC table
############################################################

geno_qc[, cluster_id := as.character(cluster_id)]

needed_geno_cols <- c("n_AA", "n_AB", "n_BB", "call_rate", "n_called")
for (cc in needed_geno_cols) {
  if (!cc %in% names(geno_qc)) {
    geno_qc[, (cc) := NA_real_]
  }
}

geno_qc[, n_AA := as.numeric(n_AA)]
geno_qc[, n_AB := as.numeric(n_AB)]
geno_qc[, n_BB := as.numeric(n_BB)]
geno_qc[, call_rate := as.numeric(call_rate)]
geno_qc[, n_called := as.numeric(n_called)]

geno_qc[, n_genotype_classes_present :=
          as.integer(n_AA > 0) + as.integer(n_AB > 0) + as.integer(n_BB > 0)]

geno_qc[, min_genotype_n := pmin(
  fifelse(is.na(n_AA), 0, n_AA),
  fifelse(is.na(n_AB), 0, n_AB),
  fifelse(is.na(n_BB), 0, n_BB)
)]

geno_qc[, genotype_count_flag := mapply(
  make_count_flag,
  n_AA,
  n_AB,
  n_BB,
  call_rate
)]

geno_qc_keep <- geno_qc[
  ,
  .(
    cluster_id,
    n_called,
    call_rate,
    n_AA,
    n_AB,
    n_BB,
    n_genotype_classes_present,
    min_genotype_n,
    genotype_count_flag
  )
]

############################################################
# 9. Trait-level table with genotype count information
############################################################

trait_effects_with_counts <- merge(
  effects,
  geno_qc_keep,
  by = "cluster_id",
  all.x = TRUE
)

trait_effects_with_counts[, A_allele_origin := A_ALLELE_ORIGIN]
trait_effects_with_counts[, B_allele_origin := B_ALLELE_ORIGIN]

setorder(
  trait_effects_with_counts,
  chr_num,
  region_start_cm,
  cluster_id,
  trait_class,
  -abs_BB_minus_AA_z
)

fwrite(
  trait_effects_with_counts,
  file.path(OUTDIR, "STEP7_trait_effects_with_genotype_counts.csv")
)

############################################################
# 10. Summarize effects by module and trait class
############################################################

class_effect_summary <- trait_effects_with_counts[
  ,
  .(
    n_traits_in_class = .N,
    n_nonmissing_effects = sum(is.finite(BB_minus_AA_z)),
    mean_BB_minus_AA_z = safe_mean(BB_minus_AA_z),
    median_BB_minus_AA_z = safe_median(BB_minus_AA_z),
    max_abs_BB_minus_AA_z = safe_max(abs_BB_minus_AA_z),
    strongest_trait_in_class = safe_strongest_trait(BB_minus_AA_z, raw_trait),
    strongest_effect_in_class = safe_strongest_effect(BB_minus_AA_z),
    traits_in_class = safe_paste(raw_trait),
    traits_B_higher = safe_paste(raw_trait[BB_minus_AA_z > EFFECT_WEAK_THRESHOLD]),
    traits_B_lower = safe_paste(raw_trait[BB_minus_AA_z < -EFFECT_WEAK_THRESHOLD])
  ),
  by = .(
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    module_type,
    trait_class
  )
]

class_effect_summary[, class_direction := vapply(
  mean_BB_minus_AA_z,
  class_direction_label,
  character(1)
)]

setorder(
  class_effect_summary,
  chr_num,
  region_start_cm,
  cluster_id,
  trait_class
)

fwrite(
  class_effect_summary,
  file.path(OUTDIR, "STEP7_module_trait_class_effect_summary_LONG.csv")
)

############################################################
# 11. Make wide trait-class summary
############################################################

class_mean_wide <- dcast(
  class_effect_summary,
  cluster_id + chr + chr_num + region_start_cm + region_end_cm + module_type ~ trait_class,
  value.var = "mean_BB_minus_AA_z"
)

class_maxabs_wide <- dcast(
  class_effect_summary,
  cluster_id ~ trait_class,
  value.var = "max_abs_BB_minus_AA_z"
)

class_strongest_wide <- dcast(
  class_effect_summary,
  cluster_id ~ trait_class,
  value.var = "strongest_trait_in_class"
)

# Rename columns safely
class_cols <- c(
  "herbivore_pressure",
  "damage",
  "resistance",
  "chemistry",
  "growth_height",
  "fitness",
  "other"
)

for (cc in class_cols) {
  if (cc %in% names(class_mean_wide)) {
    setnames(class_mean_wide, cc, paste0("mean_effect_", cc))
  }
  if (cc %in% names(class_maxabs_wide)) {
    setnames(class_maxabs_wide, cc, paste0("max_abs_effect_", cc))
  }
  if (cc %in% names(class_strongest_wide)) {
    setnames(class_strongest_wide, cc, paste0("strongest_trait_", cc))
  }
}

class_wide <- merge(
  class_mean_wide,
  class_maxabs_wide,
  by = "cluster_id",
  all.x = TRUE
)

class_wide <- merge(
  class_wide,
  class_strongest_wide,
  by = "cluster_id",
  all.x = TRUE
)

# Add missing mean columns as NA so downstream code is stable
for (cc in class_cols) {
  mean_col <- paste0("mean_effect_", cc)
  max_col <- paste0("max_abs_effect_", cc)
  strong_col <- paste0("strongest_trait_", cc)
  
  if (!mean_col %in% names(class_wide)) class_wide[, (mean_col) := NA_real_]
  if (!max_col %in% names(class_wide)) class_wide[, (max_col) := NA_real_]
  if (!strong_col %in% names(class_wide)) class_wide[, (strong_col) := NA_character_]
}

############################################################
# 12. Module-level summary
############################################################

module_summary <- trait_effects_with_counts[
  ,
  .(
    n_traits = .N,
    n_trait_classes = uniqueN(trait_class),
    trait_classes = safe_paste(trait_class),
    traits_in_module = safe_paste(raw_trait),
    n_nonmissing_effects = sum(is.finite(BB_minus_AA_z)),
    n_B_higher_traits = sum(BB_minus_AA_z > EFFECT_WEAK_THRESHOLD, na.rm = TRUE),
    n_B_lower_traits = sum(BB_minus_AA_z < -EFFECT_WEAK_THRESHOLD, na.rm = TRUE),
    max_abs_BB_minus_AA_z = safe_max(abs_BB_minus_AA_z),
    strongest_abs_trait = safe_strongest_trait(BB_minus_AA_z, raw_trait),
    strongest_abs_effect = safe_strongest_effect(BB_minus_AA_z),
    strongest_positive_trait = safe_positive_trait(BB_minus_AA_z, raw_trait),
    strongest_negative_trait = safe_negative_trait(BB_minus_AA_z, raw_trait),
    min_p_genotype = safe_min(p_genotype),
    n_nominal_p_lt_0_05 = sum(p_genotype < 0.05, na.rm = TRUE)
  ),
  by = .(
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    module_type
  )
]

module_summary <- merge(
  module_summary,
  class_wide,
  by = c("cluster_id", "chr", "chr_num", "region_start_cm", "region_end_cm", "module_type"),
  all.x = TRUE
)

module_summary <- merge(
  module_summary,
  geno_qc_keep,
  by = "cluster_id",
  all.x = TRUE
)

############################################################
# 13. Biological interpretation tags
############################################################

make_biological_tags <- function(i, dt) {
  
  herb <- dt$mean_effect_herbivore_pressure[i]
  dmg  <- dt$mean_effect_damage[i]
  res  <- dt$mean_effect_resistance[i]
  chem <- dt$mean_effect_chemistry[i]
  grow <- dt$mean_effect_growth_height[i]
  fit  <- dt$mean_effect_fitness[i]
  
  tags <- character()
  
  herb_pos <- is.finite(herb) && herb > EFFECT_WEAK_THRESHOLD
  herb_neg <- is.finite(herb) && herb < -EFFECT_WEAK_THRESHOLD
  
  dmg_pos <- is.finite(dmg) && dmg > EFFECT_WEAK_THRESHOLD
  dmg_neg <- is.finite(dmg) && dmg < -EFFECT_WEAK_THRESHOLD
  
  res_pos <- is.finite(res) && res > EFFECT_WEAK_THRESHOLD
  res_neg <- is.finite(res) && res < -EFFECT_WEAK_THRESHOLD
  
  chem_pos <- is.finite(chem) && chem > EFFECT_WEAK_THRESHOLD
  chem_neg <- is.finite(chem) && chem < -EFFECT_WEAK_THRESHOLD
  
  grow_pos <- is.finite(grow) && grow > EFFECT_WEAK_THRESHOLD
  grow_neg <- is.finite(grow) && grow < -EFFECT_WEAK_THRESHOLD
  
  fit_pos <- is.finite(fit) && fit > EFFECT_WEAK_THRESHOLD
  fit_neg <- is.finite(fit) && fit < -EFFECT_WEAK_THRESHOLD
  
  if (herb_pos && dmg_neg && res_pos) {
    tags <- c(tags, "B/Ticuman resistance despite higher herbivore pressure")
  }
  
  if (herb_pos && dmg_pos && res_neg) {
    tags <- c(tags, "B/Ticuman susceptibility: higher herbivores, higher damage, lower resistance")
  }
  
  if (dmg_neg && res_pos) {
    tags <- c(tags, "B/Ticuman defensive damage-resistance pattern")
  }
  
  if (dmg_pos && res_neg) {
    tags <- c(tags, "B/Ticuman susceptible damage-resistance pattern")
  }
  
  if (chem_pos && (herb_neg || dmg_neg || res_pos)) {
    tags <- c(tags, "candidate chemical-defense module")
  }
  
  if (chem_pos && fit_neg) {
    tags <- c(tags, "possible chemistry-fitness trade-off")
  }
  
  if (chem_neg && fit_pos) {
    tags <- c(tags, "possible inverse chemistry-fitness pattern")
  }
  
  if ((grow_pos && herb_pos) || (grow_neg && herb_neg)) {
    tags <- c(tags, "growth-mediated apparency candidate")
  }
  
  if ((grow_pos && fit_pos) || (grow_neg && fit_neg)) {
    tags <- c(tags, "growth-fitness aligned pattern")
  }
  
  if (grepl("herbivore", dt$module_type[i], ignore.case = TRUE) &&
      !grepl("mixed", dt$module_type[i], ignore.case = TRUE) &&
      is.finite(herb) &&
      abs(herb) > EFFECT_STRONG_THRESHOLD) {
    tags <- c(tags, "strong herbivore-pressure module")
  }
  
  if (length(tags) == 0) {
    tags <- "trait-specific or weak/moderate module; inspect plots"
  }
  
  paste(unique(tags), collapse = "; ")
}

module_summary[, biological_interpretation_tags := vapply(
  seq_len(.N),
  make_biological_tags,
  character(1),
  dt = module_summary
)]

############################################################
# 14. Parent-aware interpretation sentence
############################################################

make_parent_sentence <- function(i, dt) {
  
  strongest_trait <- dt$strongest_abs_trait[i]
  strongest_effect <- dt$strongest_abs_effect[i]
  
  if (!is.finite(strongest_effect) || is.na(strongest_trait)) {
    return("No interpretable BB-AA effect because effect estimates are missing.")
  }
  
  direction <- ifelse(
    strongest_effect > 0,
    "higher",
    "lower"
  )
  
  paste0(
    "The B/Ticuman allele has its strongest effect on ",
    strongest_trait,
    ", where BB is ",
    direction,
    " than AA by ",
    sprintf("%.2f", strongest_effect),
    " standard deviations. Positive values mean the high-alkaloid Ticumán allele increases the phenotype relative to the low-alkaloid Teotihuacán allele."
  )
}

module_summary[, parent_aware_effect_sentence := vapply(
  seq_len(.N),
  make_parent_sentence,
  character(1),
  dt = module_summary
)]

############################################################
# 15. Priority scoring
############################################################

module_summary[, is_mixed_module := grepl("mixed", module_type, ignore.case = TRUE)]

module_summary[, priority_score := 0]

# Biological complexity / interest
module_summary[is_mixed_module == TRUE, priority_score := priority_score + 2]
module_summary[n_trait_classes >= 2, priority_score := priority_score + 1]
module_summary[n_traits >= 3, priority_score := priority_score + 1]

# Effect magnitude
module_summary[max_abs_BB_minus_AA_z >= EFFECT_VERY_STRONG_THRESHOLD,
               priority_score := priority_score + 3]

module_summary[
  max_abs_BB_minus_AA_z >= EFFECT_STRONG_THRESHOLD &
    max_abs_BB_minus_AA_z < EFFECT_VERY_STRONG_THRESHOLD,
  priority_score := priority_score + 2
]

module_summary[
  max_abs_BB_minus_AA_z >= 0.40 &
    max_abs_BB_minus_AA_z < EFFECT_STRONG_THRESHOLD,
  priority_score := priority_score + 1
]

# Statistical support from simple lm tests
module_summary[n_nominal_p_lt_0_05 >= 1, priority_score := priority_score + 1]
module_summary[n_nominal_p_lt_0_05 >= 2, priority_score := priority_score + 1]

# Biological interpretation tags
module_summary[
  grepl(
    "resistance despite|susceptibility|chemical-defense|trade-off|growth-mediated",
    biological_interpretation_tags,
    ignore.case = TRUE
  ),
  priority_score := priority_score + 2
]

module_summary[
  grepl("strong herbivore-pressure module", biological_interpretation_tags, ignore.case = TRUE),
  priority_score := priority_score + 1
]

# Penalize low-confidence genotype structures
module_summary[n_genotype_classes_present < 3, priority_score := priority_score - 3]
module_summary[min_genotype_n < MIN_N_MODERATE, priority_score := priority_score - 2]
module_summary[min_genotype_n >= MIN_N_MODERATE & min_genotype_n < MIN_N_GOOD,
               priority_score := priority_score - 1]
module_summary[!is.na(call_rate) & call_rate < MIN_CALL_RATE_GOOD,
               priority_score := priority_score - 1]

# Confidence label
module_summary[, evidence_confidence := fifelse(
  n_genotype_classes_present < 3,
  "low_confidence_missing_genotype_class",
  fifelse(
    min_genotype_n < MIN_N_MODERATE,
    "low_confidence_small_genotype_class",
    fifelse(
      min_genotype_n < MIN_N_GOOD,
      "moderate_confidence_small_genotype_class",
      fifelse(
        !is.na(call_rate) & call_rate < MIN_CALL_RATE_GOOD,
        "moderate_confidence_low_call_rate",
        "high_confidence_genotype_counts"
      )
    )
  )
)]

# Priority level
module_summary[, priority_level := fifelse(
  priority_score >= 8,
  "very_high",
  fifelse(
    priority_score >= 5,
    "high",
    fifelse(
      priority_score >= 3,
      "medium",
      "low"
    )
  )
)]

# Priority level with caution
module_summary[
  grepl("low_confidence", evidence_confidence),
  priority_level := paste0(priority_level, "_but_genotype_count_caution")
]

############################################################
# 16. Recommended next action
############################################################

make_next_action <- function(i, dt) {
  
  tags <- dt$biological_interpretation_tags[i]
  confidence <- dt$evidence_confidence[i]
  module_type <- dt$module_type[i]
  
  actions <- character()
  
  if (grepl("low_confidence", confidence)) {
    actions <- c(actions, "Check genotype counts and representative QTL position before strong biological interpretation")
  }
  
  if (grepl("mixed", module_type, ignore.case = TRUE)) {
    actions <- c(actions, "Make trait-trait scatterplots colored by module genotype")
  }
  
  if (grepl("resistance despite higher herbivore pressure", tags, ignore.case = TRUE)) {
    actions <- c(actions, "Run conditional damage model: damage ~ genotype + herbivore pressure")
  }
  
  if (grepl("susceptibility", tags, ignore.case = TRUE)) {
    actions <- c(actions, "Test whether herbivore pressure explains damage: damage ~ genotype + herbivore pressure")
  }
  
  if (grepl("chemical-defense", tags, ignore.case = TRUE)) {
    actions <- c(actions, "Plot chemistry vs herbivore pressure and chemistry vs damage")
  }
  
  if (grepl("trade-off", tags, ignore.case = TRUE)) {
    actions <- c(actions, "Plot fitness vs chemistry/resistance and test fitness ~ genotype + chemistry")
  }
  
  if (grepl("growth-mediated", tags, ignore.case = TRUE)) {
    actions <- c(actions, "Plot herbivore pressure vs growth/height colored by genotype")
  }
  
  if (length(actions) == 0) {
    actions <- "Keep as secondary module; inspect phenotype-vs-genotype plot"
  }
  
  paste(unique(actions), collapse = "; ")
}

module_summary[, recommended_next_action := vapply(
  seq_len(.N),
  make_next_action,
  character(1),
  dt = module_summary
)]

############################################################
# 17. Final ranked priority table
############################################################

############################################################
# 17. Final ranked priority table - FIXED
############################################################

priority_table <- module_summary[
  ,
  .(
    priority_level,
    priority_score,
    evidence_confidence,
    genotype_count_flag,
    
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    module_type,
    
    n_traits,
    n_trait_classes,
    trait_classes,
    traits_in_module,
    
    n_AA,
    n_AB,
    n_BB,
    min_genotype_n,
    call_rate,
    
    max_abs_BB_minus_AA_z,
    strongest_abs_trait,
    strongest_abs_effect,
    strongest_positive_trait,
    strongest_negative_trait,
    
    mean_effect_herbivore_pressure,
    mean_effect_damage,
    mean_effect_resistance,
    mean_effect_chemistry,
    mean_effect_growth_height,
    mean_effect_fitness,
    
    strongest_trait_herbivore_pressure,
    strongest_trait_damage,
    strongest_trait_resistance,
    strongest_trait_chemistry,
    strongest_trait_growth_height,
    strongest_trait_fitness,
    
    min_p_genotype,
    n_nominal_p_lt_0_05,
    
    biological_interpretation_tags,
    parent_aware_effect_sentence,
    recommended_next_action,
    
    A_allele_origin = A_ALLELE_ORIGIN,
    B_allele_origin = B_ALLELE_ORIGIN
  )
]

# FIXED: chr_num is now included in priority_table
setorder(
  priority_table,
  -priority_score,
  priority_level,
  chr_num,
  region_start_cm
)

fwrite(
  priority_table,
  file.path(OUTDIR, "STEP7_priority_interpretation_TABLE.csv")
)

############################################################
# 18. Additional focused output tables
############################################################

mixed_modules <- priority_table[
  grepl("mixed", module_type, ignore.case = TRUE)
]

fwrite(
  mixed_modules,
  file.path(OUTDIR, "STEP7_MIXED_modules_priority_table.csv")
)

low_confidence_modules <- priority_table[
  grepl("low_confidence|moderate_confidence", evidence_confidence)
]

fwrite(
  low_confidence_modules,
  file.path(OUTDIR, "STEP7_modules_with_genotype_count_caution.csv")
)

high_priority_modules <- priority_table[
  grepl("very_high|high", priority_level)
]

fwrite(
  high_priority_modules,
  file.path(OUTDIR, "STEP7_high_priority_modules.csv")
)

############################################################
# 19. Human-readable text summary
############################################################

summary_lines <- c(
  "STEP 7 PRIORITY INTERPRETATION SUMMARY",
  "======================================",
  "",
  paste0("A allele: ", A_ALLELE_ORIGIN),
  paste0("B allele: ", B_ALLELE_ORIGIN),
  "",
  "Interpretation rule:",
  "Positive BB_minus_AA_z means BB/Ticuman is higher than AA/Teotihuacan.",
  "Negative BB_minus_AA_z means BB/Ticuman is lower than AA/Teotihuacan.",
  "",
  "Top ranked modules:",
  ""
)

top_n <- min(15, nrow(priority_table))

for (i in seq_len(top_n)) {
  row <- priority_table[i]
  
  summary_lines <- c(
    summary_lines,
    paste0(
      i, ". ", row$cluster_id,
      " | Chr ", row$chr,
      ": ", round(row$region_start_cm, 1),
      "-", round(row$region_end_cm, 1), " cM",
      " | priority: ", row$priority_level,
      " | score: ", row$priority_score
    ),
    paste0("   Traits: ", row$traits_in_module),
    paste0(
      "   Genotypes: AA=", row$n_AA,
      ", AB=", row$n_AB,
      ", BB=", row$n_BB,
      " | confidence: ", row$evidence_confidence
    ),
    paste0("   Pattern: ", row$biological_interpretation_tags),
    paste0(
      "   Strongest effect: ", row$strongest_abs_trait,
      " = ", sprintf("%.2f", row$strongest_abs_effect), " SD"
    ),
    paste0("   Next action: ", row$recommended_next_action),
    ""
  )
}

writeLines(
  summary_lines,
  file.path(OUTDIR, "STEP7_priority_interpretation_SUMMARY.txt")
)

############################################################
# 20. Step 7 summary table
############################################################

step7_summary <- data.table(
  item = c(
    "n_modules_total",
    "n_mixed_modules",
    "n_high_or_very_high_priority_modules",
    "n_modules_with_genotype_count_caution",
    "output_folder"
  ),
  value = c(
    nrow(priority_table),
    nrow(mixed_modules),
    nrow(high_priority_modules),
    nrow(low_confidence_modules),
    OUTDIR
  )
)

fwrite(
  step7_summary,
  file.path(OUTDIR, "STEP7_summary.csv")
)

cat("\nSTEP 7 summary:\n")
print(step7_summary)

cat("\nTop priority modules:\n")

top_print_n <- min(10, nrow(priority_table))

print(
  priority_table[
    seq_len(top_print_n),
    .(
      priority_level,
      priority_score,
      evidence_confidence,
      cluster_id,
      chr,
      region_start_cm,
      region_end_cm,
      module_type,
      max_abs_BB_minus_AA_z,
      strongest_abs_trait,
      biological_interpretation_tags
    )
  ]
)

cat("\n############################################################\n")
cat("STEP 7 FINISHED.\n")
cat("Priority interpretation tables were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")

############################################################
# 18. Additional focused output tables
############################################################

mixed_modules <- priority_table[
  grepl("mixed", module_type, ignore.case = TRUE)
]

fwrite(
  mixed_modules,
  file.path(OUTDIR, "STEP7_MIXED_modules_priority_table.csv")
)

low_confidence_modules <- priority_table[
  grepl("low_confidence|moderate_confidence", evidence_confidence)
]

fwrite(
  low_confidence_modules,
  file.path(OUTDIR, "STEP7_modules_with_genotype_count_caution.csv")
)

high_priority_modules <- priority_table[
  grepl("very_high|high", priority_level)
]

fwrite(
  high_priority_modules,
  file.path(OUTDIR, "STEP7_high_priority_modules.csv")
)

############################################################
# 19. Human-readable text summary
############################################################

summary_lines <- c(
  "STEP 7 PRIORITY INTERPRETATION SUMMARY",
  "======================================",
  "",
  paste0("A allele: ", A_ALLELE_ORIGIN),
  paste0("B allele: ", B_ALLELE_ORIGIN),
  "",
  "Interpretation rule:",
  "Positive BB_minus_AA_z means BB/Ticuman is higher than AA/Teotihuacan.",
  "Negative BB_minus_AA_z means BB/Ticuman is lower than AA/Teotihuacan.",
  "",
  "Top ranked modules:",
  ""
)

top_n <- min(15, nrow(priority_table))

for (i in seq_len(top_n)) {
  row <- priority_table[i]
  
  summary_lines <- c(
    summary_lines,
    paste0(
      i, ". ", row$cluster_id,
      " | Chr ", row$chr,
      ": ", round(row$region_start_cm, 1),
      "-", round(row$region_end_cm, 1), " cM",
      " | priority: ", row$priority_level,
      " | score: ", row$priority_score
    ),
    paste0("   Traits: ", row$traits_in_module),
    paste0("   Genotypes: AA=", row$n_AA, ", AB=", row$n_AB, ", BB=", row$n_BB,
           " | confidence: ", row$evidence_confidence),
    paste0("   Pattern: ", row$biological_interpretation_tags),
    paste0("   Strongest effect: ", row$strongest_abs_trait,
           " = ", sprintf("%.2f", row$strongest_abs_effect), " SD"),
    paste0("   Next action: ", row$recommended_next_action),
    ""
  )
}

writeLines(
  summary_lines,
  file.path(OUTDIR, "STEP7_priority_interpretation_SUMMARY.txt")
)

############################################################
# 20. Step 7 summary table
############################################################

step7_summary <- data.table(
  item = c(
    "n_modules_total",
    "n_mixed_modules",
    "n_high_or_very_high_priority_modules",
    "n_modules_with_genotype_count_caution",
    "output_folder"
  ),
  value = c(
    nrow(priority_table),
    nrow(mixed_modules),
    nrow(high_priority_modules),
    nrow(low_confidence_modules),
    OUTDIR
  )
)

fwrite(
  step7_summary,
  file.path(OUTDIR, "STEP7_summary.csv")
)

cat("\nSTEP 7 summary:\n")
print(step7_summary)

cat("\nTop priority modules:\n")
print(
  priority_table[
    1:min(10, .N),
    .(
      priority_level,
      priority_score,
      evidence_confidence,
      cluster_id,
      chr,
      region_start_cm,
      region_end_cm,
      module_type,
      max_abs_BB_minus_AA_z,
      strongest_abs_trait,
      biological_interpretation_tags
    )
  ]
)

cat("\n############################################################\n")
cat("STEP 7 FINISHED.\n")
cat("Priority interpretation tables were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")