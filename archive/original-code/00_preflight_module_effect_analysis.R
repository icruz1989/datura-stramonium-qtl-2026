############################################################
# STEP 1 ONLY:
# Preflight check for module-level effect-size analysis
#
# This script does NOT run effect-size analysis.
# It only checks files, IDs, columns, and R objects.
############################################################

required_pkgs <- c("data.table")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(data.table)

############################################################
# 1. Define paths
############################################################

ROOT_DIR <- getwd()

SHARED_DIR <- file.path(ROOT_DIR, "Sharedtoppeaks")

FULL_QTL_DIR <- file.path(
  ROOT_DIR,
  "QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED"
)

HERB_QTL_DIR <- file.path(
  ROOT_DIR,
  "QTL2_TEO_HERBIVORE_PRESSURE_SELECTED_LMM_LOCO"
)

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP1_preflight")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

############################################################
# 2. Required files
############################################################

required_files <- c(
  # Module tables
  module_summary = file.path(
    SHARED_DIR,
    "TEO_topLOD_combined_trait_herbivore_clusters_window10cM.csv"
  ),
  module_members = file.path(
    SHARED_DIR,
    "TEO_topLOD_combined_cluster_members_window10cM.csv"
  ),
  
  # Phenotype files
  plant_pheno = file.path(
    SHARED_DIR,
    "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv"
  ),
  herb_pheno = file.path(
    SHARED_DIR,
    "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv"
  ),
  
  # Genetic map
  genetic_map = file.path(
    SHARED_DIR,
    "gen_map_markerNames_SAFE_for_Rqtl2.csv"
  ),
  
  # Full-trait R/qtl2 objects
  full_probs = file.path(
    FULL_QTL_DIR,
    "03_R_objects",
    "genotype_probabilities.rds"
  ),
  full_map = file.path(
    FULL_QTL_DIR,
    "03_R_objects",
    "map_with_pseudomarkers.rds"
  ),
  full_cross = file.path(
    FULL_QTL_DIR,
    "03_R_objects",
    "cross_TEO_markerQC_duplicatePolicy_applied.rds"
  ),
  
  # Herbivore R/qtl2 objects
  herb_probs = file.path(
    HERB_QTL_DIR,
    "03_R_objects",
    "genotype_probabilities.rds"
  ),
  herb_map = file.path(
    HERB_QTL_DIR,
    "03_R_objects",
    "map_with_pseudomarkers.rds"
  ),
  herb_cross = file.path(
    HERB_QTL_DIR,
    "03_R_objects",
    "cross_TEO_HERBIVORE_markerQC_duplicatePolicy_applied.rds"
  )
)

############################################################
# 3. Check file existence and size
############################################################

file_check <- data.table(
  file_key = names(required_files),
  path = unname(required_files),
  exists = file.exists(required_files),
  size_bytes = ifelse(
    file.exists(required_files),
    file.info(required_files)$size,
    NA_real_
  )
)

file_check[, status := fifelse(
  exists & size_bytes > 0,
  "OK",
  fifelse(exists & size_bytes == 0, "EMPTY_FILE", "MISSING")
)]

fwrite(
  file_check,
  file.path(OUTDIR, "STEP1_required_file_check.csv")
)

cat("\nRequired file check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  cat("\nSome files are missing or empty. Check this file:\n")
  cat(file.path(OUTDIR, "STEP1_required_file_check.csv"), "\n")
  stop("Stopping preflight because at least one required file is missing or empty.")
}

############################################################
# 4. Read module and phenotype files
############################################################

modules <- fread(required_files["module_summary"])
members <- fread(required_files["module_members"])
plant_pheno <- fread(required_files["plant_pheno"])
herb_pheno <- fread(required_files["herb_pheno"])

############################################################
# 5. Check required module columns
############################################################

required_module_cols <- c(
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "n_total_traits"
)

required_member_cols_any <- list(
  cluster_id = c("cluster_id", "top_region_id", "region_id"),
  chr        = c("chr", "chromosome"),
  trait      = c("trait", "raw_trait", "lodcolumn", "trait_name"),
  pos        = c("pos_cm", "peak_pos_cm", "pos", "position", "position_cm")
)

module_col_check <- data.table(
  required_column = required_module_cols,
  present = required_module_cols %in% names(modules)
)

member_col_check <- rbindlist(lapply(names(required_member_cols_any), function(x) {
  candidates <- required_member_cols_any[[x]]
  data.table(
    required_field = x,
    acceptable_names = paste(candidates, collapse = "; "),
    detected_name = candidates[candidates %in% names(members)][1],
    present = any(candidates %in% names(members))
  )
}))

fwrite(
  module_col_check,
  file.path(OUTDIR, "STEP1_module_summary_column_check.csv")
)

fwrite(
  member_col_check,
  file.path(OUTDIR, "STEP1_module_members_column_check.csv")
)

cat("\nModule summary column check:\n")
print(module_col_check)

cat("\nModule member column check:\n")
print(member_col_check)

if (any(!module_col_check$present) || any(!member_col_check$present)) {
  stop("Some required module/member columns are missing. Check STEP1 column check outputs.")
}

############################################################
# 6. Check phenotype IDs
############################################################

setnames(plant_pheno, names(plant_pheno)[1], "genotypes_ids")
setnames(herb_pheno, names(herb_pheno)[1], "genotypes_ids")

plant_pheno[, genotypes_ids := trimws(as.character(genotypes_ids))]
herb_pheno[, genotypes_ids := trimws(as.character(genotypes_ids))]

id_check <- data.table(
  category = c(
    "n_plant_pheno_ids",
    "n_herbivore_pheno_ids",
    "n_common_ids",
    "n_plant_not_in_herbivore",
    "n_herbivore_not_in_plant"
  ),
  n = c(
    nrow(plant_pheno),
    nrow(herb_pheno),
    length(intersect(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)),
    length(setdiff(herb_pheno$genotypes_ids, plant_pheno$genotypes_ids))
  )
)

fwrite(
  id_check,
  file.path(OUTDIR, "STEP1_phenotype_ID_overlap_check.csv")
)

fwrite(
  data.table(plant_not_in_herbivore = setdiff(
    plant_pheno$genotypes_ids,
    herb_pheno$genotypes_ids
  )),
  file.path(OUTDIR, "STEP1_IDs_plant_not_in_herbivore.csv")
)

fwrite(
  data.table(herbivore_not_in_plant = setdiff(
    herb_pheno$genotypes_ids,
    plant_pheno$genotypes_ids
  )),
  file.path(OUTDIR, "STEP1_IDs_herbivore_not_in_plant.csv")
)

cat("\nPhenotype ID overlap check:\n")
print(id_check)

############################################################
# 7. Check which traits in module table exist in phenotypes
############################################################

# Detect trait column in members table
trait_col_candidates <- c("trait", "raw_trait", "lodcolumn", "trait_name")
trait_col <- trait_col_candidates[trait_col_candidates %in% names(members)][1]

members[, module_trait := as.character(get(trait_col))]

all_module_traits <- sort(unique(members$module_trait))
all_pheno_traits <- setdiff(
  unique(c(names(plant_pheno), names(herb_pheno))),
  "genotypes_ids"
)

trait_presence <- data.table(
  module_trait = all_module_traits,
  present_in_plant_pheno = all_module_traits %in% names(plant_pheno),
  present_in_herbivore_pheno = all_module_traits %in% names(herb_pheno)
)

trait_presence[, present_anywhere := present_in_plant_pheno | present_in_herbivore_pheno]

fwrite(
  trait_presence,
  file.path(OUTDIR, "STEP1_module_traits_present_in_phenotypes.csv")
)

cat("\nModule traits present in phenotype files:\n")
print(trait_presence)

if (any(!trait_presence$present_anywhere)) {
  cat("\nWARNING: Some module traits are missing from both phenotype files.\n")
  cat("Check:\n")
  cat(file.path(OUTDIR, "STEP1_module_traits_present_in_phenotypes.csv"), "\n")
}

############################################################
# 8. Check RDS objects can be read
############################################################

cat("\nTesting RDS objects...\n")

full_probs <- readRDS(required_files["full_probs"])
full_map <- readRDS(required_files["full_map"])
full_cross <- readRDS(required_files["full_cross"])

herb_probs <- readRDS(required_files["herb_probs"])
herb_map <- readRDS(required_files["herb_map"])
herb_cross <- readRDS(required_files["herb_cross"])

rds_summary <- data.table(
  object = c(
    "full_probs",
    "full_map",
    "full_cross",
    "herb_probs",
    "herb_map",
    "herb_cross"
  ),
  class = c(
    paste(class(full_probs), collapse = ";"),
    paste(class(full_map), collapse = ";"),
    paste(class(full_cross), collapse = ";"),
    paste(class(herb_probs), collapse = ";"),
    paste(class(herb_map), collapse = ";"),
    paste(class(herb_cross), collapse = ";")
  ),
  chromosomes = c(
    paste(names(full_probs), collapse = ";"),
    paste(names(full_map), collapse = ";"),
    paste(names(full_cross$geno), collapse = ";"),
    paste(names(herb_probs), collapse = ";"),
    paste(names(herb_map), collapse = ";"),
    paste(names(herb_cross$geno), collapse = ";")
  )
)

fwrite(
  rds_summary,
  file.path(OUTDIR, "STEP1_RDS_object_summary.csv")
)

cat("\nRDS object summary:\n")
print(rds_summary)

############################################################
# 9. Final message
############################################################

cat("\n############################################################\n")
cat("STEP 1 PREFLIGHT FINISHED.\n")
cat("No effect-size analysis was run.\n")
cat("Check output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")