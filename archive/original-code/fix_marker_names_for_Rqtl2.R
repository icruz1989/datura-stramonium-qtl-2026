############################################################
# Fix marker names for R/qtl2
# Problem solved:
#   Numeric marker IDs such as 3059 can be converted by R into X3059
#   in genotype column names, while the map keeps 3059. This causes
#   zero marker overlap.
#
# Run this script inside your QTL_2026 folder before the QTL pipeline.
############################################################

library(data.table)

geno_in <- "genotypes_t_qtls_TEO_only_same_orientation_as_uploaded.csv"
map_in  <- "gen_map.csv"

geno_out <- "genotypes_TEO_markerNames_SAFE_for_Rqtl2.csv"
map_out  <- "gen_map_markerNames_SAFE_for_Rqtl2.csv"
key_out  <- "marker_name_key_original_to_safe.csv"
control_out <- "controlFile_RQTL_TEO_SAFE_noCovar.yaml"

geno <- fread(geno_in, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))
gmap <- fread(map_in, data.table = TRUE, check.names = FALSE, na.strings = c("-", "NA", ""))

# Standardize map column names
names(gmap) <- trimws(names(gmap))
if (!all(c("marker", "chr", "pos") %in% names(gmap))) {
  stop("gen_map.csv must contain columns named: marker, chr, pos")
}

# The first genotype column is the individual ID.
id_col <- names(geno)[1]
marker_cols <- setdiff(names(geno), id_col)

# Convert all marker names to character and remove any R-added leading X.
# Example: X3059 -> 3059
clean_marker_name <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^X(?=[0-9])", "", x, perl = TRUE)
  x
}

marker_cols_clean <- clean_marker_name(marker_cols)
gmap[, marker := clean_marker_name(marker)]

# Check overlap before creating safe names
n_common <- length(intersect(marker_cols_clean, gmap$marker))
cat("Markers in genotype file:", length(marker_cols_clean), "\n")
cat("Markers in map file:", nrow(gmap), "\n")
cat("Markers common after cleaning:", n_common, "\n")

if (n_common == 0) {
  stop("Still zero marker overlap after cleaning. Inspect marker names manually.")
}

# Create safe marker names that do not start with a number
# This avoids R changing marker names later.
safe_names <- paste0("m_", gmap$marker)
if (anyDuplicated(safe_names)) {
  stop("Safe marker names are not unique.")
}

key <- data.table(
  marker_original = gmap$marker,
  marker_safe = safe_names
)

# Rename genotype marker columns
name_map <- setNames(key$marker_safe, key$marker_original)
new_geno_names <- names(geno)
new_geno_names[-1] <- name_map[marker_cols_clean]

if (any(is.na(new_geno_names[-1]))) {
  stop("Some genotype markers were not found in the map.")
}

setnames(geno, old = names(geno), new = new_geno_names)

# Rename map markers
gmap[, marker := safe_names]

# Export files
fwrite(geno, geno_out, na = "")
fwrite(gmap[, .(marker, chr, pos)], map_out, na = "")
fwrite(key, key_out, na = "")

# Write updated control file without covariate file
control_lines <- c(
  "# QTL detection for plant resistance Datura TEO-only metadata",
  "crosstype: f2",
  paste0("geno: ", geno_out),
  "pheno: phenotypes_TEO_selected_traits_TRANSFORMED_for_Rqtl2.csv",
  paste0("gmap: ", map_out),
  "alleles:",
  "- A",
  "- B",
  "genotypes:",
  "  AA: 1",
  "  AB: 2",
  "  BB: 3",
  "na.strings:",
  "- '-'",
  "- NA",
  "- ''"
)

writeLines(control_lines, control_out)

cat("\nDone. Safe R/qtl2 marker-name files written:\n")
cat("  ", geno_out, "\n")
cat("  ", map_out, "\n")
cat("  ", key_out, "\n")
cat("  ", control_out, "\n")
