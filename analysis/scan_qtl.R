# Re-run the two manuscript R/qtl2 LOCO scans from prepared inputs.
# Usage: Rscript analysis/scan_qtl.R <input-dir> <output-dir> <permutations> <cores>
# <permutations> may be zero for a deterministic scan check.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(4L, 5L)) stop("Expected input directory, output directory, permutations, cores, and optional permutation scope")
input <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
permutations <- as.integer(args[3])
cores <- as.integer(args[4])
permutation_scope <- if (length(args) == 5L) match.arg(args[5], c("all", "primary-qtl")) else "all"
stopifnot(!is.na(permutations), permutations >= 0L, !is.na(cores), cores >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, mustWork = TRUE)

suppressPackageStartupMessages({
  library(qtl2)
  library(data.table)
})
if (packageVersion("qtl2") != "0.46") stop("Install qtl2 0.46 using analysis/install_r_dependencies.R")
writeLines(trimws(capture.output(sessionInfo()), which = "right"), file.path(out, "R_session_info.txt"))
cat("Preparing F2 genotype probabilities\n")
manifest <- file.path(input, "cross.yaml")
writeLines(c(
  "crosstype: f2",
  "geno: genotypes.csv",
  "pheno: plant_traits.csv",
  "gmap: linkage_map.csv",
  "alleles: [A, B]",
  "genotypes: {AA: 1, AB: 2, BB: 3}",
  "na.strings: ['-', 'NA', '']"
), manifest)
cross <- read_cross2(manifest)
stopifnot(check_cross2(cross))
chromosomes <- as.character(seq_len(12L))
stopifnot(setequal(names(cross$gmap), chromosomes))
cross$gmap <- cross$gmap[chromosomes]
cross$geno <- cross$geno[chromosomes]
map <- insert_pseudomarkers(cross$gmap, step = 1)
probabilities <- clean(calc_genoprob(cross, map, error_prob = 0.002, cores = cores))
grid <- calc_grid(cross$gmap, step = 1)
kinship <- calc_kinship(probs_to_grid(probabilities, grid), type = "loco", cores = cores)
map_frame <- rbindlist(lapply(chromosomes, function(chromosome) data.table(
  chr = as.integer(chromosome),
  position_id = names(map[[chromosome]]),
  pos_cm = as.numeric(map[[chromosome]]),
  is_marker = names(map[[chromosome]]) %in% names(cross$gmap[[chromosome]])
)))
fwrite(map_frame, file.path(out, "scan_positions.csv"))
saveRDS(map, file.path(out, "map_with_pseudomarkers.rds"))

analysis_matrix <- function(file) {
  data <- fread(file.path(input, file), na.strings = c("", "NA"))
  phenotype <- as.matrix(data[, setdiff(names(data), "genotypes_ids"), with = FALSE])
  rownames(phenotype) <- data$genotypes_ids
  phenotype[rownames(cross$pheno), , drop = FALSE]
}

qtl_table <- function(scan, phenotype, dataset) {
  lod <- as.data.table(as.data.frame(scan), keep.rownames = "position_id")
  annotated <- merge(map_frame, lod, by = "position_id")
  # The source scripts resolved tied maxima by the first position ID after the join.
  setorder(annotated, position_id)
  rbindlist(lapply(colnames(phenotype), function(trait) {
    hit <- annotated[which.max(get(trait))]
    data.table(dataset = dataset, trait = trait, chr = hit$chr, pos_cm = hit$pos_cm,
               lod = hit[[trait]], position_id = hit$position_id)
  }))
}

run_scan <- function(source, dataset, seed) {
  phenotype <- analysis_matrix(source)
  enough <- colSums(is.finite(phenotype)) >= 30
  variable <- vapply(seq_len(ncol(phenotype)), function(i) {
    v <- var(phenotype[, i], na.rm = TRUE)
    is.finite(v) && v > 0
  }, logical(1))
  eligible <- enough & variable & colnames(phenotype) != "survival_binary"
  phenotype <- phenotype[, eligible, drop = FALSE]
  cat("Scanning", ncol(phenotype), dataset, "phenotypes\n")
  scan <- scan1(probabilities, phenotype, kinship = kinship, cores = cores)
  top <- qtl_table(scan, phenotype, dataset)
  saveRDS(scan, file.path(out, paste0(dataset, "_lod.rds")))
  fwrite(top, file.path(out, paste0(dataset, "_maxima.csv")))
  profile <- as.data.table(as.data.frame(scan), keep.rownames = "position_id")
  fwrite(profile, file.path(out, paste0(dataset, "_lod.csv.gz")))

  if (permutations > 0) {
    cat("Running", permutations, "permutations for", dataset, "\n")
    permutation_traits <- phenotype
    scan_for_peaks <- scan
    if (permutation_scope == "primary-qtl") {
      target <- if (dataset == "plant_trait") "dam1_logit" else "herbivore_pressure_45_zmean"
      permutation_traits <- phenotype[, target, drop = FALSE]
      scan_for_peaks <- scan[, target, drop = FALSE]
      class(scan_for_peaks) <- class(scan)
    }
    set.seed(seed)
    perm <- scan1perm(probabilities, permutation_traits, kinship = kinship,
                      n_perm = permutations, cores = cores)
    saveRDS(perm, file.path(out, paste0(dataset, "_permutation_maxima.rds")))
    fwrite(as.data.table(as.data.frame(perm)), file.path(out, paste0(dataset, "_permutation_maxima.csv.gz")))
    for (alpha in c(0.05, 0.20)) {
      thresholds <- as.numeric(summary(perm, alpha = alpha))
      stopifnot(length(thresholds) == ncol(permutation_traits))
      names(thresholds) <- colnames(permutation_traits)
      suffix <- sprintf("%02d", round(100 * alpha))
      fwrite(data.table(trait = names(thresholds), lod_threshold = thresholds),
             file.path(out, paste0(dataset, "_thresholds_alpha_", suffix, ".csv")))
      peaks <- find_peaks(scan_for_peaks, map, threshold = thresholds, drop = 1.5, expand2markers = TRUE)
      fwrite(as.data.table(peaks), file.path(out, paste0(dataset, "_peaks_alpha_", suffix, ".csv")))
    }
  }

  # Export fixed-position effects for the trait maxima. The interval widths use
  # the same approximation as the manuscript, coefficient +/- two SE.
  export_effects <- function(record) {
    chromosome <- as.character(record$chr)
    pr <- pull_genoprobpos(probabilities, marker = record$position_id)
    y <- phenotype[, record$trait, drop = FALSE]
    kin <- kinship[[chromosome]]
    fit <- fit1(pr, y, kinship = kin, se = TRUE)
    chr_prob <- probabilities[, chromosome]
    j <- match(record$position_id, dimnames(chr_prob[[chromosome]])[[3]])
    chr_prob[[chromosome]] <- chr_prob[[chromosome]][, , j, drop = FALSE]
    genotype_means <- scan1coef(chr_prob, y, kinship = kin)
    blup <- scan1blup(chr_prob, y, kinship = kin)
    genotype <- names(fit$coef)
    data.table(dataset = dataset, trait = record$trait, position_id = record$position_id,
               genotype = genotype, estimate = as.numeric(fit$coef), se = as.numeric(fit$SE),
               ci_lo = as.numeric(fit$coef - 2 * fit$SE), ci_hi = as.numeric(fit$coef + 2 * fit$SE),
               scan1coef_mean = as.numeric(genotype_means[1, genotype]),
               scan1blup = as.numeric(blup[1, genotype]))
  }
  fixed_effects <- rbindlist(lapply(seq_len(nrow(top)), function(i) export_effects(top[i])))
  fwrite(fixed_effects, file.path(out, paste0(dataset, "_fixed_effects.csv")))
  top
}

plant <- run_scan("plant_traits.csv", "plant_trait", 260804L)
herbivores <- run_scan("herbivore_traits.csv", "herbivore", 260805L)
fwrite(rbind(plant, herbivores), file.path(out, "top_lod_maxima.csv"))
cat("Finished QTL scans.\n")
if (permutations == 0L) cat("No permutation thresholds were calculated in this run.\n")

# Carry forward the original TOPREGION numbering when a rebuilt scan has
# the same clustered positions. Use the numerical maximum for each region.
# Sorting chromosome labels as text reproduces the original region IDs.
maxima <- rbind(plant, herbivores)
maxima[, chr_label := as.character(chr)]
setorder(maxima, chr_label, pos_cm, position_id, trait)
maxima[, region_start := seq_len(.N) == 1L | c(FALSE, diff(pos_cm) > 10), by = chr_label]
maxima[, cluster_id := paste0("TOPREGION_", cumsum(region_start))]
maxima[, c("chr_label", "region_start") := NULL]
fwrite(maxima, file.path(out, "top_lod_regions.csv"))
anchors <- maxima[order(-lod, trait), .SD[1L], by = cluster_id]
regional_calls <- rbindlist(lapply(seq_len(nrow(anchors)), function(i) {
  row <- anchors[i]
  chromosome <- as.character(row$chr)
  j <- which.min(abs(map[[chromosome]] - row$pos_cm))
  array <- probabilities[[chromosome]]
  probabilities_at_position <- matrix(array[, , j, drop = FALSE],
     nrow = dim(array)[1], dimnames = dimnames(array)[1:2])
  genotype <- max.col(probabilities_at_position, ties.method = "first")
  maximum <- probabilities_at_position[cbind(seq_along(genotype), genotype)]
  data.table(genotypes_ids = rownames(probabilities_at_position),
             cluster_id = row$cluster_id, chr = row$chr,
             requested_pos_cm = row$pos_cm, nearest_pos_cm = as.numeric(map[[chromosome]][j]),
             nearest_position_id = names(map[[chromosome]])[j],
             module_genotype = ifelse(maximum >= 0.70, colnames(probabilities_at_position)[genotype], NA),
             max_genotype_probability = maximum, genotype_call_pass_minprob = maximum >= 0.70)
}))
fwrite(regional_calls, file.path(out, "regional_genotypes.csv"))
