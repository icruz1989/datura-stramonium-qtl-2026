############################################################
# STEP 2 ONLY:
# Build clean input tables for module-level effect analysis
#
# This script does NOT extract QTL genotypes yet.
# This script does NOT calculate effect sizes yet.
#
# It only:
#   1. merges plant + herbivore phenotype tables,
#   2. cleans the module summary table,
#   3. cleans the module member table,
#   4. checks which module traits exist in the merged phenotype table.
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

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP2_inputs")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

MODULE_SUMMARY_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_trait_herbivore_clusters_window10cM.csv"
)

MODULE_MEMBERS_FILE <- file.path(
  SHARED_DIR,
  "TEO_topLOD_combined_cluster_members_window10cM.csv"
)

PLANT_PHENO_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_TRANSFORMED_QC_for_Rqtl2.csv"
)

HERB_PHENO_FILE <- file.path(
  SHARED_DIR,
  "phenotypes_TEO_SELECTED_HERBIVORE_QC_for_Rqtl2.csv"
)

############################################################
# 2. Helper functions
############################################################

pick_col <- function(dt, candidates, required = TRUE) {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) == 0) {
    if (required) {
      stop("None of these columns were found: ", paste(candidates, collapse = ", "))
    } else {
      return(NA_character_)
    }
  }
  hit[1]
}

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

############################################################
# 3. Check files
############################################################

needed <- c(
  MODULE_SUMMARY_FILE,
  MODULE_MEMBERS_FILE,
  PLANT_PHENO_FILE,
  HERB_PHENO_FILE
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

fwrite(file_check, file.path(OUTDIR, "STEP2_file_check.csv"))

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop("Some required files are missing or empty. Check STEP2_file_check.csv")
}

############################################################
# 4. Read files
############################################################

modules <- fread(MODULE_SUMMARY_FILE)
members <- fread(MODULE_MEMBERS_FILE)
plant_pheno <- fread(PLANT_PHENO_FILE)
herb_pheno <- fread(HERB_PHENO_FILE)

############################################################
# 5. Standardize phenotype ID columns
############################################################

setnames(plant_pheno, names(plant_pheno)[1], "genotypes_ids")
setnames(herb_pheno, names(herb_pheno)[1], "genotypes_ids")

plant_pheno[, genotypes_ids := trimws(as.character(genotypes_ids))]
herb_pheno[, genotypes_ids := trimws(as.character(genotypes_ids))]

############################################################
# 6. Merge plant and herbivore phenotypes
############################################################

plant_traits <- setdiff(names(plant_pheno), "genotypes_ids")
herb_traits <- setdiff(names(herb_pheno), "genotypes_ids")

duplicate_traits <- intersect(plant_traits, herb_traits)

if (length(duplicate_traits) > 0) {
  cat("\nDuplicate traits found in plant and herbivore phenotype tables:\n")
  print(duplicate_traits)
  
  # Keep plant version and remove duplicate herbivore version
  herb_pheno[, (duplicate_traits) := NULL]
  herb_traits <- setdiff(names(herb_pheno), "genotypes_ids")
}

common_ids <- intersect(plant_pheno$genotypes_ids, herb_pheno$genotypes_ids)

cat("\nPhenotype ID summary:\n")
cat("Plant phenotype IDs:", nrow(plant_pheno), "\n")
cat("Herbivore phenotype IDs:", nrow(herb_pheno), "\n")
cat("Common IDs:", length(common_ids), "\n")

# Use common IDs only
plant_common <- plant_pheno[genotypes_ids %in% common_ids]
herb_common <- herb_pheno[genotypes_ids %in% common_ids]

# Reorder herbivore table to plant order
setkey(plant_common, genotypes_ids)
setkey(herb_common, genotypes_ids)

combined_pheno <- merge(
  plant_common,
  herb_common,
  by = "genotypes_ids",
  all = FALSE
)

# Convert all phenotype columns to numeric
all_pheno_traits <- setdiff(names(combined_pheno), "genotypes_ids")
for (tr in all_pheno_traits) {
  combined_pheno[[tr]] <- suppressWarnings(as.numeric(as.character(combined_pheno[[tr]])))
}

fwrite(
  combined_pheno,
  file.path(OUTDIR, "STEP2_combined_plant_herbivore_phenotypes.csv")
)

############################################################
# 7. Clean module summary table
############################################################

cluster_col <- pick_col(modules, c("cluster_id", "top_region_id", "region_id"))
chr_col     <- pick_col(modules, c("chr", "chromosome"))
start_col   <- pick_col(modules, c("region_start_cm", "start_cm", "start", "region_start"))
end_col     <- pick_col(modules, c("region_end_cm", "end_cm", "end", "region_end"))

setnames(modules, cluster_col, "cluster_id")
setnames(modules, chr_col, "chr")
setnames(modules, start_col, "region_start_cm")
setnames(modules, end_col, "region_end_cm")

if (!"n_total_traits" %in% names(modules)) modules[, n_total_traits := NA_real_]
if (!"n_herbivore_traits" %in% names(modules)) modules[, n_herbivore_traits := NA_real_]
if (!"n_plant_traits" %in% names(modules)) modules[, n_plant_traits := NA_real_]
if (!"max_lod" %in% names(modules)) modules[, max_lod := NA_real_]
if (!"trait_with_max_lod" %in% names(modules)) modules[, trait_with_max_lod := NA_character_]

modules[, chr := as.character(chr)]
modules[, chr_num := suppressWarnings(as.numeric(chr))]
modules[, region_start_cm := as.numeric(region_start_cm)]
modules[, region_end_cm := as.numeric(region_end_cm)]
modules[, region_mid_cm := (region_start_cm + region_end_cm) / 2]
modules[, n_total_traits := as.numeric(n_total_traits)]
modules[, n_herbivore_traits := as.numeric(n_herbivore_traits)]
modules[, n_plant_traits := as.numeric(n_plant_traits)]
modules[, max_lod := as.numeric(max_lod)]

modules[, module_type := fifelse(
  !is.na(n_herbivore_traits) & !is.na(n_plant_traits) &
    n_herbivore_traits > 0 & n_plant_traits > 0,
  "mixed_herbivore_plant",
  fifelse(!is.na(n_herbivore_traits) & n_herbivore_traits > 0 &
            (is.na(n_plant_traits) | n_plant_traits == 0),
          "herbivore_only",
          "plant_only")
)]

# Proposed representative position for next step:
# Use the midpoint for now. In Step 3 we can optionally use trait_with_max_lod position.
modules[, representative_pos_cm := region_mid_cm]

setorder(modules, chr_num, region_start_cm, region_end_cm)

fwrite(
  modules,
  file.path(OUTDIR, "STEP2_clean_module_summary.csv")
)

############################################################
# 8. Clean module member table
############################################################

cluster_col_m <- pick_col(members, c("cluster_id", "top_region_id", "region_id"))
chr_col_m     <- pick_col(members, c("chr", "chromosome"))
trait_col_m   <- pick_col(members, c("trait", "raw_trait", "lodcolumn", "trait_name"))
pos_col_m     <- pick_col(members, c("pos_cm", "peak_pos_cm", "pos", "position", "position_cm"))
lod_col_m     <- pick_col(members, c("lod", "max_lod", "LOD"), required = FALSE)

setnames(members, cluster_col_m, "cluster_id")
setnames(members, chr_col_m, "chr")
setnames(members, trait_col_m, "raw_trait")
setnames(members, pos_col_m, "pos_cm")

if (!is.na(lod_col_m)) {
  setnames(members, lod_col_m, "lod")
} else {
  members[, lod := NA_real_]
}

members[, cluster_id := as.character(cluster_id)]
members[, chr := as.character(chr)]
members[, chr_num := suppressWarnings(as.numeric(chr))]
members[, raw_trait := as.character(raw_trait)]
members[, pos_cm := as.numeric(pos_cm)]
members[, lod := as.numeric(lod)]
members[, trait_class := classify_trait(raw_trait)]

# Keep only members that are in the module summary
members <- members[cluster_id %in% modules$cluster_id]

# Remove duplicated rows
members <- unique(
  members[, .(
    cluster_id,
    chr,
    chr_num,
    raw_trait,
    trait_class,
    pos_cm,
    lod
  )]
)

# Add module coordinates
members <- merge(
  members,
  modules[, .(
    cluster_id,
    region_start_cm,
    region_end_cm,
    region_mid_cm,
    representative_pos_cm,
    module_type
  )],
  by = "cluster_id",
  all.x = TRUE
)

setorder(members, chr_num, region_start_cm, trait_class, raw_trait)

fwrite(
  members,
  file.path(OUTDIR, "STEP2_clean_module_members.csv")
)

############################################################
# 9. Check module traits are present in combined phenotype table
############################################################

pheno_trait_names <- setdiff(names(combined_pheno), "genotypes_ids")
module_trait_names <- sort(unique(members$raw_trait))

trait_check <- data.table(
  raw_trait = module_trait_names,
  trait_class = classify_trait(module_trait_names),
  present_in_combined_phenotypes = module_trait_names %in% pheno_trait_names
)

fwrite(
  trait_check,
  file.path(OUTDIR, "STEP2_traits_to_analyze.csv")
)

missing_traits <- trait_check[present_in_combined_phenotypes == FALSE]

fwrite(
  missing_traits,
  file.path(OUTDIR, "STEP2_missing_module_traits_from_phenotypes.csv")
)

cat("\nTrait presence check:\n")
print(trait_check)

if (nrow(missing_traits) > 0) {
  cat("\nWARNING: Some module traits are missing from combined phenotype table:\n")
  print(missing_traits)
  
  cat("\nThe next step should not be run until these are resolved.\n")
} else {
  cat("\nOK: all module traits are present in the combined phenotype table.\n")
}

############################################################
# 10. Summary table
############################################################

step2_summary <- data.table(
  item = c(
    "n_individuals_combined_phenotypes",
    "n_total_phenotype_traits",
    "n_modules",
    "n_module_member_rows",
    "n_unique_module_traits",
    "n_missing_module_traits"
  ),
  value = c(
    nrow(combined_pheno),
    length(pheno_trait_names),
    nrow(modules),
    nrow(members),
    length(module_trait_names),
    nrow(missing_traits)
  )
)

fwrite(
  step2_summary,
  file.path(OUTDIR, "STEP2_summary.csv")
)

cat("\nSTEP 2 summary:\n")
print(step2_summary)

cat("\n############################################################\n")
cat("STEP 2 FINISHED.\n")
cat("No genotype extraction or effect-size analysis was run.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")