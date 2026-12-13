############################################################
# Create derived phenotypes for TEO-only QTL analysis
# Author: Ivan / ChatGPT
#
# Input:
#   phenotypes_TEO_all_traits_matched_to_cov_order_Rqtl2.csv
#
# Output:
#   phenotypes_TEO_with_derived_traits.csv
#   derived_traits_TEO_only.csv
#   per-derived-trait CSV files
############################################################

library(tidyverse)

############################################################
# 1. Input file
############################################################

pheno_file <- "phenotypes_TEO_all_traits_matched_to_cov_order_Rqtl2.csv"

pheno <- read.csv(pheno_file, check.names = FALSE)

# Check ID column
stopifnot("genotypes_ids" %in% names(pheno))

############################################################
# 2. Helper functions
############################################################

# Individual-level linear slope
# y = vector of repeated measurements
# x = time points
get_slope <- function(y, x) {
  ok <- is.finite(y) & is.finite(x)
  if (sum(ok) < 2) return(NA_real_)
  coef(lm(y[ok] ~ x[ok]))[2]
}

# Individual-level trapezoidal AUC
# This works even if some time points are missing.
get_auc <- function(y, x) {
  ok <- is.finite(y) & is.finite(x)
  y <- y[ok]
  x <- x[ok]
  
  if (length(y) < 2) return(NA_real_)
  
  ord <- order(x)
  y <- y[ord]
  x <- x[ord]
  
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
}

# Safe PCA function
# It standardizes variables before PCA.
# Missing values are replaced by trait means after scaling.
run_safe_pca <- function(df, vars, prefix) {
  
  pca_df <- df[, vars, drop = FALSE]
  
  # Convert all columns to numeric
  pca_df <- as.data.frame(lapply(pca_df, function(x) as.numeric(as.character(x))))
  
  # Keep rows with at least two observed values
  n_obs <- rowSums(!is.na(pca_df))
  
  # Scale variables
  scaled <- scale(pca_df)
  scaled <- as.data.frame(scaled)
  
  # Replace missing scaled values with 0.
  # Because after scaling, 0 is the trait mean.
  scaled[is.na(scaled)] <- 0
  
  # Run PCA
  pca <- prcomp(scaled, center = FALSE, scale. = FALSE)
  
  scores <- as.data.frame(pca$x[, 1:2, drop = FALSE])
  names(scores) <- paste0(prefix, c("_PC1", "_PC2"))
  
  # For rows with too little information, set PCA scores to NA
  scores[n_obs < 2, ] <- NA
  
  return(list(scores = scores, pca = pca))
}

############################################################
# 3. Define trait groups
############################################################

height_traits <- c("alt0", "alt1", "alt2", "alt3", "alt4")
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

growth_traits <- c("alt0", "alt1", "alt2", "alt3", "alt4", "rgr")

# Check that all columns exist
all_required <- c(height_traits, damage_traits, resistance_traits,
                  chemistry_traits, growth_traits)

missing_cols <- setdiff(all_required, names(pheno))

if (length(missing_cols) > 0) {
  warning("These expected columns are missing from the phenotype file:\n",
          paste(missing_cols, collapse = ", "))
}

# Keep only columns that actually exist
height_traits <- intersect(height_traits, names(pheno))
damage_traits <- intersect(damage_traits, names(pheno))
resistance_traits <- intersect(resistance_traits, names(pheno))
chemistry_traits <- intersect(chemistry_traits, names(pheno))
growth_traits <- intersect(growth_traits, names(pheno))

############################################################
# 4. Convert relevant traits to numeric
############################################################

numeric_cols <- unique(c(height_traits, damage_traits, resistance_traits,
                         chemistry_traits, growth_traits))

pheno[numeric_cols] <- lapply(pheno[numeric_cols], function(x) {
  as.numeric(as.character(x))
})

############################################################
# 5. Time points
############################################################

# Use these if the repeated measurements are equally spaced.
# If you have real sampling dates, replace these with days after planting.
time_height <- seq_along(height_traits) - 1
time_damage <- seq_along(damage_traits)
time_resistance <- seq_along(resistance_traits)

############################################################
# 6. Height-derived traits
############################################################

pheno$height_slope <- apply(
  pheno[, height_traits, drop = FALSE],
  1,
  function(y) get_slope(as.numeric(y), time_height)
)

# Final height = last observed height trait, normally alt4.
# If alt4 is missing but earlier measurements exist, this keeps alt4 as the formal final time point.
pheno$final_height <- pheno$alt4

# Optional: last observed height, useful if some alt4 values are missing.
pheno$last_observed_height <- apply(
  pheno[, height_traits, drop = FALSE],
  1,
  function(y) {
    y <- as.numeric(y)
    if (all(is.na(y))) return(NA_real_)
    tail(y[!is.na(y)], 1)
  }
)

############################################################
# 7. Damage-derived traits
############################################################

pheno$damage_AUC <- apply(
  pheno[, damage_traits, drop = FALSE],
  1,
  function(y) get_auc(as.numeric(y), time_damage)
)

pheno$damage_slope <- apply(
  pheno[, damage_traits, drop = FALSE],
  1,
  function(y) get_slope(as.numeric(y), time_damage)
)

############################################################
# 8. Resistance-derived traits
############################################################

pheno$resistance_AUC <- apply(
  pheno[, resistance_traits, drop = FALSE],
  1,
  function(y) get_auc(as.numeric(y), time_resistance)
)

pheno$resistance_slope <- apply(
  pheno[, resistance_traits, drop = FALSE],
  1,
  function(y) get_slope(as.numeric(y), time_resistance)
)

############################################################
# 9. Chemistry PCA
############################################################

chem_pca <- run_safe_pca(
  df = pheno,
  vars = chemistry_traits,
  prefix = "chemistry"
)

pheno$chemistry_PC1 <- chem_pca$scores$chemistry_PC1
pheno$chemistry_PC2 <- chem_pca$scores$chemistry_PC2

# Print variance explained
chem_var <- summary(chem_pca$pca)$importance[2, 1:2]
print("Chemistry PCA variance explained:")
print(chem_var)

############################################################
# 10. Growth PCA
############################################################

growth_pca <- run_safe_pca(
  df = pheno,
  vars = growth_traits,
  prefix = "growth"
)

pheno$growth_PC1 <- growth_pca$scores$growth_PC1
pheno$growth_PC2 <- growth_pca$scores$growth_PC2

growth_var <- summary(growth_pca$pca)$importance[2, 1:2]
print("Growth PCA variance explained:")
print(growth_var)

############################################################
# 11. Defense PCA
############################################################

# Important:
# Damage and resistance are mathematically related.
# Therefore, do not include both full damage and full resistance series
# unless you explicitly want a composite axis of realized herbivory.
#
# Here I recommend a defense axis based on:
#   - resistance traits
#   - chemistry traits
#
# This makes high values generally correspond to stronger defense,
# depending on PCA sign.

defense_traits <- c(resistance_traits, chemistry_traits)

defense_pca <- run_safe_pca(
  df = pheno,
  vars = defense_traits,
  prefix = "defense"
)

pheno$defense_PC1 <- defense_pca$scores$defense_PC1
pheno$defense_PC2 <- defense_pca$scores$defense_PC2

defense_var <- summary(defense_pca$pca)$importance[2, 1:2]
print("Defense PCA variance explained:")
print(defense_var)

############################################################
# 12. Optional: make PCA signs biologically intuitive
############################################################

# PCA signs are arbitrary.
# This step makes chemistry_PC1 positively associated with total alkaloids,
# if tot_ratio_alkaloids exists.

if ("tot_ratio_alkaloids" %in% names(pheno)) {
  cor_chem <- cor(pheno$chemistry_PC1, pheno$tot_ratio_alkaloids,
                  use = "pairwise.complete.obs")
  
  if (is.finite(cor_chem) && cor_chem < 0) {
    pheno$chemistry_PC1 <- -pheno$chemistry_PC1
  }
}

# Make growth_PC1 positively associated with final height.
if ("final_height" %in% names(pheno)) {
  cor_growth <- cor(pheno$growth_PC1, pheno$final_height,
                    use = "pairwise.complete.obs")
  
  if (is.finite(cor_growth) && cor_growth < 0) {
    pheno$growth_PC1 <- -pheno$growth_PC1
  }
}

# Make defense_PC1 positively associated with mean resistance.
if ("mean_resistance_2_3_4" %in% names(pheno)) {
  cor_def <- cor(pheno$defense_PC1, pheno$mean_resistance_2_3_4,
                 use = "pairwise.complete.obs")
  
  if (is.finite(cor_def) && cor_def < 0) {
    pheno$defense_PC1 <- -pheno$defense_PC1
  }
}

############################################################
# 13. Export derived traits
############################################################

derived_traits <- c(
  "height_slope",
  "final_height",
  "last_observed_height",
  "damage_AUC",
  "damage_slope",
  "resistance_AUC",
  "resistance_slope",
  "chemistry_PC1",
  "chemistry_PC2",
  "growth_PC1",
  "growth_PC2",
  "defense_PC1",
  "defense_PC2"
)

derived_df <- pheno[, c("genotypes_ids", derived_traits)]

write.csv(
  pheno,
  "phenotypes_TEO_with_derived_traits.csv",
  row.names = FALSE,
  na = ""
)

write.csv(
  derived_df,
  "derived_traits_TEO_only.csv",
  row.names = FALSE,
  na = ""
)

############################################################
# 14. Export one CSV per derived trait
############################################################

dir.create("per_derived_trait_csv", showWarnings = FALSE)

for (tr in derived_traits) {
  out <- pheno[, c("genotypes_ids", tr)]
  write.csv(
    out,
    file = file.path("per_derived_trait_csv", paste0(tr, ".csv")),
    row.names = FALSE,
    na = ""
  )
}

############################################################
# 15. Export PCA loadings
############################################################

write.csv(
  chem_pca$pca$rotation,
  "chemistry_PCA_loadings.csv",
  row.names = TRUE
)

write.csv(
  growth_pca$pca$rotation,
  "growth_PCA_loadings.csv",
  row.names = TRUE
)

write.csv(
  defense_pca$pca$rotation,
  "defense_PCA_loadings.csv",
  row.names = TRUE
)

############################################################
# Done
############################################################

print("Done. Derived traits exported.")
