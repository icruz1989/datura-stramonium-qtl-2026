############################################################
# STEP 3 ONLY:
# Extract AA / AB / BB genotypes at each TOPREGION module
# and build individual-level genotype-phenotype databases.
#
# This script does NOT calculate effect sizes yet.
# This script does NOT make plots yet.
#
# Inputs from Step 2:
#   Module_effect_analysis_STEP2_inputs/
#
# Outputs:
#   Module_effect_analysis_STEP3_module_genotypes/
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

STEP2_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP2_inputs")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP3_module_genotypes")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Use one genotype-probability object consistently.
# Recommended first choice: full-trait QTL object.
FULL_QTL_DIR <- file.path(
  ROOT_DIR,
  "QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED"
)

HERB_QTL_DIR <- file.path(
  ROOT_DIR,
  "QTL2_TEO_HERBIVORE_PRESSURE_SELECTED_LMM_LOCO"
)

USE_OBJECT_SET <- "full"  # options: "full" or "herbivore"

PXG_MINPROB <- 0.70

############################################################
# 2. Input files from Step 2
############################################################

MODULE_SUMMARY_FILE <- file.path(
  STEP2_DIR,
  "STEP2_clean_module_summary.csv"
)

MODULE_MEMBERS_FILE <- file.path(
  STEP2_DIR,
  "STEP2_clean_module_members.csv"
)

COMBINED_PHENO_FILE <- file.path(
  STEP2_DIR,
  "STEP2_combined_plant_herbivore_phenotypes.csv"
)

if (USE_OBJECT_SET == "full") {
  PROBS_FILE <- file.path(
    FULL_QTL_DIR,
    "03_R_objects",
    "genotype_probabilities.rds"
  )
  
  MAP_FILE <- file.path(
    FULL_QTL_DIR,
    "03_R_objects",
    "map_with_pseudomarkers.rds"
  )
  
} else if (USE_OBJECT_SET == "herbivore") {
  PROBS_FILE <- file.path(
    HERB_QTL_DIR,
    "03_R_objects",
    "genotype_probabilities.rds"
  )
  
  MAP_FILE <- file.path(
    HERB_QTL_DIR,
    "03_R_objects",
    "map_with_pseudomarkers.rds"
  )
  
} else {
  stop("USE_OBJECT_SET must be either 'full' or 'herbivore'.")
}

############################################################
# 3. Helper functions
############################################################

classify_trait <- function(x) {
  x2 <- tolower(x)
  out <- rep("other", length(x2))
  
  out[grepl("adult|larva|cluster|herbivore", x2)] <- "herbivore_pressure"
  out[grepl("^dam|damage", x2)] <- "damage"
  out[grepl("^r[0-9]|resistance", x2)] <- "resistance"
  out[grepl("atropine|scopolamine|anisodamine|alkaloid|tropane|pyrroline|phenylacetaldehyde|triterpenoid|hydroxy|tigloyloxy", x2)] <- "chemistry"
  out[grepl("alt|height|rgr", x2)] <- "growth_height"
  out[grepl("fitness|seed|wi_", x2)] <- "fitness"
  
  out
}

standardize_genotype_labels <- function(g) {
  g <- as.character(g)
  
  g[g %in% c("1", "AA", "A")] <- "AA"
  g[g %in% c("2", "AB", "H", "het", "Het")] <- "AB"
  g[g %in% c("3", "BB", "B")] <- "BB"
  
  g
}

extract_module_genotype <- function(probs, map, chr, target_pos_cm, cluster_id, minprob = 0.70) {
  
  chr <- as.character(chr)
  
  if (!chr %in% names(probs)) {
    stop("Chromosome ", chr, " not found in genotype probabilities.")
  }
  
  if (!chr %in% names(map)) {
    stop("Chromosome ", chr, " not found in map.")
  }
  
  map_chr <- map[[chr]]
  map_chr_pos <- as.numeric(map_chr)
  
  if (length(map_chr_pos) == 0) {
    stop("No positions found in map for chromosome ", chr)
  }
  
  nearest_index <- which.min(abs(map_chr_pos - target_pos_cm))
  nearest_pos <- map_chr_pos[nearest_index]
  nearest_position_id <- names(map_chr)[nearest_index]
  
  prob_chr <- probs[[chr]]
  
  if (length(dim(prob_chr)) != 3) {
    stop("Expected genotype probabilities for chr ", chr, " to be a 3D array.")
  }
  
  if (dim(prob_chr)[3] != length(map_chr_pos)) {
    stop(
      "Dimension mismatch for chr ", chr, ": probs has ",
      dim(prob_chr)[3], " positions but map has ",
      length(map_chr_pos), " positions."
    )
  }
  
  # R/qtl2 genotype probabilities are expected as:
  # individuals x genotypes x positions
  prob_slice <- prob_chr[, , nearest_index, drop = FALSE]
  prob_mat <- prob_slice[, , 1, drop = FALSE]
  prob_mat <- matrix(
    prob_mat,
    nrow = dim(prob_chr)[1],
    ncol = dim(prob_chr)[2],
    dimnames = list(
      dimnames(prob_chr)[[1]],
      dimnames(prob_chr)[[2]]
    )
  )
  
  max_prob <- apply(prob_mat, 1, max, na.rm = TRUE)
  max_index <- apply(prob_mat, 1, which.max)
  genotype_call <- colnames(prob_mat)[max_index]
  genotype_call <- standardize_genotype_labels(genotype_call)
  
  genotype_call[max_prob < minprob] <- NA_character_
  
  data.table(
    genotypes_ids = rownames(prob_mat),
    cluster_id = cluster_id,
    chr = chr,
    requested_pos_cm = target_pos_cm,
    nearest_pos_cm = nearest_pos,
    nearest_position_id = nearest_position_id,
    module_genotype = genotype_call,
    max_genotype_probability = max_prob,
    genotype_call_pass_minprob = max_prob >= minprob
  )
}

############################################################
# 4. File checks
############################################################

needed <- c(
  MODULE_SUMMARY_FILE,
  MODULE_MEMBERS_FILE,
  COMBINED_PHENO_FILE,
  PROBS_FILE,
  MAP_FILE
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

fwrite(file_check, file.path(OUTDIR, "STEP3_file_check.csv"))

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop("Some required files are missing or empty. Check STEP3_file_check.csv")
}

############################################################
# 5. Read Step 2 inputs and R objects
############################################################

modules <- fread(MODULE_SUMMARY_FILE)
members <- fread(MODULE_MEMBERS_FILE)
combined_pheno <- fread(COMBINED_PHENO_FILE)

probs <- readRDS(PROBS_FILE)
map <- readRDS(MAP_FILE)

cat("\nUsing genotype-probability object set:", USE_OBJECT_SET, "\n")
cat("Probability file:", PROBS_FILE, "\n")
cat("Map file:", MAP_FILE, "\n")

############################################################
# 6. Standardize phenotype IDs
############################################################

setnames(combined_pheno, names(combined_pheno)[1], "genotypes_ids")
combined_pheno[, genotypes_ids := trimws(as.character(genotypes_ids))]

############################################################
# 7. Choose one representative position per module
############################################################

# Best choice:
#   Use the position of the trait with maximum LOD inside the module.
#   If LOD is unavailable, use the module midpoint.

members[, lod := as.numeric(lod)]
members[, pos_cm := as.numeric(pos_cm)]
members[, chr := as.character(chr)]
members[, cluster_id := as.character(cluster_id)]

modules[, cluster_id := as.character(cluster_id)]
modules[, chr := as.character(chr)]
modules[, region_mid_cm := as.numeric(region_mid_cm)]
modules[, representative_pos_cm := as.numeric(representative_pos_cm)]

best_member_pos <- members[
  is.finite(lod) & is.finite(pos_cm),
  .SD[which.max(lod)],
  by = cluster_id
]

best_member_pos <- best_member_pos[
  ,
  .(
    cluster_id,
    representative_chr_from_member = chr,
    representative_pos_from_max_lod_trait = pos_cm,
    representative_trait_from_max_lod = raw_trait,
    representative_trait_class_from_max_lod = trait_class,
    representative_lod_from_max_lod = lod
  )
]

modules_rep <- merge(
  modules,
  best_member_pos,
  by = "cluster_id",
  all.x = TRUE
)

modules_rep[, module_chr_for_genotype := fifelse(
  !is.na(representative_chr_from_member),
  representative_chr_from_member,
  chr
)]

modules_rep[, module_pos_for_genotype := fifelse(
  is.finite(representative_pos_from_max_lod_trait),
  representative_pos_from_max_lod_trait,
  representative_pos_cm
)]

modules_rep[, module_position_rule := fifelse(
  is.finite(representative_pos_from_max_lod_trait),
  "max_lod_member_trait_position",
  "module_midpoint"
)]

modules_rep <- modules_rep[
  !is.na(module_chr_for_genotype) &
    is.finite(module_pos_for_genotype)
]

setorder(modules_rep, chr_num, region_start_cm, region_end_cm)

fwrite(
  modules_rep,
  file.path(OUTDIR, "STEP3_module_representative_positions.csv")
)

cat("\nRepresentative module positions:\n")
print(
  modules_rep[
    ,
    .(
      cluster_id,
      chr = module_chr_for_genotype,
      module_pos_for_genotype,
      module_position_rule,
      representative_trait_from_max_lod
    )
  ]
)

############################################################
# 8. Extract module genotypes for all individuals
############################################################

geno_long <- rbindlist(lapply(seq_len(nrow(modules_rep)), function(i) {
  
  extract_module_genotype(
    probs = probs,
    map = map,
    chr = modules_rep$module_chr_for_genotype[i],
    target_pos_cm = modules_rep$module_pos_for_genotype[i],
    cluster_id = modules_rep$cluster_id[i],
    minprob = PXG_MINPROB
  )
  
}), fill = TRUE)

fwrite(
  geno_long,
  file.path(OUTDIR, "STEP3_individual_module_genotypes.csv")
)

############################################################
# 9. Genotype-call QC
############################################################

geno_qc <- geno_long[
  ,
  .(
    n_individuals = .N,
    n_called = sum(!is.na(module_genotype)),
    n_uncalled = sum(is.na(module_genotype)),
    call_rate = mean(!is.na(module_genotype)),
    mean_max_probability = mean(max_genotype_probability, na.rm = TRUE),
    n_AA = sum(module_genotype == "AA", na.rm = TRUE),
    n_AB = sum(module_genotype == "AB", na.rm = TRUE),
    n_BB = sum(module_genotype == "BB", na.rm = TRUE)
  ),
  by = cluster_id
]

geno_qc <- merge(
  geno_qc,
  modules_rep[
    ,
    .(
      cluster_id,
      chr = module_chr_for_genotype,
      module_pos_for_genotype,
      nearest_rule = module_position_rule,
      representative_trait_from_max_lod
    )
  ],
  by = "cluster_id",
  all.x = TRUE
)

setorder(geno_qc, chr, module_pos_for_genotype)

fwrite(
  geno_qc,
  file.path(OUTDIR, "STEP3_module_genotype_call_QC.csv")
)

cat("\nGenotype call QC:\n")
print(geno_qc)

############################################################
# 10. Build LONG genotype-phenotype database
############################################################

# Keep only module traits present in phenotype table
pheno_traits <- setdiff(names(combined_pheno), "genotypes_ids")
module_traits <- sort(unique(members$raw_trait))
module_traits_present <- intersect(module_traits, pheno_traits)

if (length(module_traits_present) == 0) {
  stop("No module traits were found in the combined phenotype table.")
}

# Melt phenotype table to long format
pheno_long <- melt(
  combined_pheno,
  id.vars = "genotypes_ids",
  measure.vars = module_traits_present,
  variable.name = "raw_trait",
  value.name = "phenotype"
)

pheno_long[, raw_trait := as.character(raw_trait)]
pheno_long[, phenotype := as.numeric(phenotype)]

# Add z-scored phenotype per trait
pheno_long[
  ,
  phenotype_z := as.numeric(scale(phenotype)),
  by = raw_trait
]

# Add module membership
members_for_merge <- unique(
  members[
    raw_trait %in% module_traits_present,
    .(
      cluster_id,
      chr,
      chr_num,
      region_start_cm,
      region_end_cm,
      region_mid_cm,
      module_type,
      raw_trait,
      trait_class,
      trait_peak_pos_cm = pos_cm,
      trait_lod = lod
    )
  ]
)

module_pheno_long <- merge(
  members_for_merge,
  pheno_long,
  by = "raw_trait",
  allow.cartesian = TRUE
)

# Add module genotype by individual and module
module_pheno_long <- merge(
  module_pheno_long,
  geno_long[
    ,
    .(
      genotypes_ids,
      cluster_id,
      module_genotype,
      max_genotype_probability,
      genotype_call_pass_minprob,
      requested_pos_cm,
      nearest_pos_cm,
      nearest_position_id
    )
  ],
  by = c("genotypes_ids", "cluster_id"),
  all.x = TRUE
)

setorder(
  module_pheno_long,
  chr_num,
  region_start_cm,
  cluster_id,
  trait_class,
  raw_trait,
  genotypes_ids
)

fwrite(
  module_pheno_long,
  file.path(OUTDIR, "STEP3_module_genotype_phenotype_LONG.csv")
)

############################################################
# 11. Build WIDE genotype-phenotype database
############################################################

# One row per individual per module.
# Contains module genotype + all traits in that module as columns.

module_pheno_wide <- dcast(
  module_pheno_long,
  genotypes_ids +
    cluster_id +
    chr +
    chr_num +
    region_start_cm +
    region_end_cm +
    region_mid_cm +
    module_type +
    module_genotype +
    max_genotype_probability +
    nearest_pos_cm +
    nearest_position_id ~ raw_trait,
  value.var = "phenotype"
)

setorder(
  module_pheno_wide,
  chr_num,
  region_start_cm,
  cluster_id,
  genotypes_ids
)

fwrite(
  module_pheno_wide,
  file.path(OUTDIR, "STEP3_module_genotype_phenotype_WIDE.csv")
)

############################################################
# 12. Summary
############################################################

step3_summary <- data.table(
  item = c(
    "object_set_used",
    "PXG_MINPROB",
    "n_modules",
    "n_module_genotype_rows",
    "n_module_traits_present",
    "n_long_rows",
    "n_wide_rows"
  ),
  value = c(
    USE_OBJECT_SET,
    PXG_MINPROB,
    nrow(modules_rep),
    nrow(geno_long),
    length(module_traits_present),
    nrow(module_pheno_long),
    nrow(module_pheno_wide)
  )
)

fwrite(
  step3_summary,
  file.path(OUTDIR, "STEP3_summary.csv")
)

cat("\nSTEP 3 summary:\n")
print(step3_summary)

cat("\n############################################################\n")
cat("STEP 3 FINISHED.\n")
cat("No effect sizes or plots were created yet.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")