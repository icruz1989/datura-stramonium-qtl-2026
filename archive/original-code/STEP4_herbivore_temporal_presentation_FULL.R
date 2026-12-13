############################################################
# STEP 4: TEMPORAL PRESENTATION OF HERBIVORE TOP-LOD MAXIMA
# Datura stramonium F2: Teotihuacan (AA) x Ticuman (BB)
#
# HOW TO RUN
# 1. Set ROOT_DIR below to your QTL_2026 project directory,
#    or set that directory as the working directory in RStudio.
# 2. Run this entire file, or source("path/to/this_script.R").
#
# REQUIRED INPUT: either of these existing result tables:
#   Herbivore_specificity_STEP4/
#     TableS2_trait_level_QTL_effects_annotated.csv
#   Sharedtoppeaks/
#     TEO_topLOD_combined_cluster_members_window10cM.csv
# The annotated table is preferred if both are present.
#
# OPTIONAL INPUTS:
#   Module_effect_analysis_STEP4_effect_sizes/
#     STEP4_module_trait_effect_size_summary.csv
#     STEP4_genotype_group_means_LONG.csv
#   A table of trait-specific permutation LOD thresholds;
#     set THRESHOLD_FILE below if thresholds are in a separate file.
#
# OUTPUTS: a NEW directory, Herbivore_specificity_STEP4_temporal/
#   Figure2A_temporal_topLOD_matrix.pdf
#   FigureS4_temporal_herbivore_damage_matrix.pdf
#   Figure2B_focal_genotype_profiles_by_period.pdf (if means available)
#   Figure2_temporal_MAIN.pdf (if panel B available)
#   Table0_trait_annotation_audit.csv
#   Table1_temporal_trait_region_records.csv
#   Table2_region_channel_period_counts.csv
#   Table3_temporal_region_summary.csv
#   Table4_focal_trait_records.csv
#   Optional_trait_thresholds_template.csv
#   Plotting_notes.txt, Input_files.csv, Session_info.txt
#
# INTERPRETATION
# - No raw insect counts are read, summed, or averaged.
# - No QTL scans or significance tests are rerun.
# - Every symbol retains its own trait, sampling period, and LOD.
# - Empty cells mean no retained maximum in the input. They do not
#   distinguish unmeasured traits from measured traits whose maximum
#   lies elsewhere, and do not demonstrate absence of genetic effects.
# - Evidence tiers require supplied labels or trait-specific
#   permutation thresholds. Missing evidence is "Unavailable".
# - "Fruits", "AUC", and "Slope" are separate from sampling sessions.
# - AA/AB/BB profiles are shown separately for each phenotype.
#   They are not trajectories of one locus through time. Inputs may
#   use different representative positions within a TOPREGION.
# - Damage and reciprocal resistance are not counted independently.
# - The definition of total herbivore load is inherited from the
#   upstream phenotype preparation; this script does not redefine it.
# - Only vector PDFs are exported. Cairo is not required.
############################################################

############################
# 1. USER SETTINGS
############################

ROOT_DIR <- getwd()
# Example:
# ROOT_DIR <- "/Users/yourname/path/to/QTL_2026"

INPUT_FILE <- ""          # Optional explicit path; otherwise auto-detect.
THRESHOLD_FILE <- ""      # Optional explicit path to permutation thresholds.
EFFECT_FILE <- ""         # Optional explicit path; otherwise auto-detect.
GROUP_MEANS_FILE <- ""    # Optional explicit path; otherwise auto-detect.
OUTPUT_SUBDIR <- "Herbivore_specificity_STEP4_temporal"

INSTALL_MISSING_PACKAGES <- TRUE
FOCAL_REGIONS <- c("TOPREGION_5", "TOPREGION_23")
INCLUDE_RECIPROCAL_RESISTANCE <- FALSE
MAKE_CONTEXT_MATRIX <- TRUE
MAKE_GENOTYPE_PANELS <- TRUE
SHOW_IMPORTED_GROUP_LETTERS <- TRUE

# Explicit day-to-session mapping. Change this if your study uses
# another convention. Days 15, 30, 45 correspond to S1, S2, S3 here.
DAY_TO_SESSION <- c("15" = "S1", "30" = "S2", "45" = "S3",
                    "60" = "S4", "75" = "S5")
HERBIVORE_SESSIONS <- c("S1", "S2", "S3")
DAMAGE_SESSIONS <- c("S1", "S2", "S3", "S4", "S5")

# Unrecognised labels are retained as "Unresolved" and exported in
# the annotation audit; they are never assigned an invented date.
# Use exact phenotype names to resolve exceptions, for example:
# TRAIT_OVERRIDES <- data.frame(
#   trait = "my_unusual_trait", period = "S2", channel = "LD larvae")
TRAIT_OVERRIDES <- data.frame(trait = character(), period = character(),
                             channel = character(), stringsAsFactors = FALSE)

# For nonstandard genotype-mean columns, supply their exact names.
# Empty strings enable conservative automatic detection.
GROUP_COLUMNS <- c(region = "", trait = "", genotype = "",
                   mean = "", se = "", sd = "", n = "", letters = "")
# "auto", "z", or "input". A generic "mean" column is not assumed
# to contain z-scores. Select "z" only if you know it does.
GROUP_MEAN_SCALE <- "auto"
# Optional selection when the means file has several scales in rows:
GROUP_SCALE_COLUMN <- ""
GROUP_SCALE_VALUE <- ""

PDF_WIDTH <- 10.0         # Inches. Keep readable fonts when resizing.
CONTEXT_PDF_WIDTH <- 12.5
BASE_FONT_SIZE <- 13
GENOTYPE_FONT_SIZE <- 11
PDF_FONT_FAMILY <- "Helvetica"

############################
# 2. PACKAGES AND UTILITIES
############################

ensure_packages <- function() {
  needed <- c("data.table", "ggplot2", "patchwork")
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) && INSTALL_MISSING_PACKAGES) {
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
  missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  if (utils::packageVersion("ggplot2") < "3.4.0") {
    stop("Please update ggplot2 to version 3.4.0 or later.")
  }
  suppressPackageStartupMessages(library(data.table))
  suppressPackageStartupMessages(library(ggplot2))
  suppressPackageStartupMessages(library(patchwork))
}

text_clean <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | tolower(x) %in% c("na", "nan", "null")] <- ""
  x
}
as_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
safe_join <- function(x) paste(unique(text_clean(x)[nzchar(text_clean(x))]), collapse = "; ")
finite_min <- function(x) if (any(is.finite(x))) min(x[is.finite(x)]) else NA_real_
finite_max <- function(x) if (any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
region_id <- function(x) toupper(gsub("[ -]+", "_", text_clean(x)))

find_col <- function(d, candidates, required = FALSE, explicit = "") {
  if (nzchar(explicit)) {
    if (!explicit %in% names(d)) stop("Configured column not found: ", explicit)
    return(explicit)
  }
  index <- match(tolower(candidates), tolower(names(d)))
  index <- index[!is.na(index)]
  if (length(index)) return(names(d)[index[1]])
  if (required) stop("Missing required column. Expected one of: ",
                     paste(candidates, collapse = ", "),
                     ". Available: ", paste(names(d), collapse = ", "))
  ""
}
column <- function(d, candidates, default = NA_character_, required = FALSE) {
  nm <- find_col(d, candidates, required)
  if (nzchar(nm)) d[[nm]] else rep(default, nrow(d))
}
resolve_path <- function(explicit, candidates, root, required = FALSE) {
  if (nzchar(explicit)) {
    candidates <- c(explicit, file.path(root, explicit))
  } else candidates <- file.path(root, candidates)
  found <- candidates[file.exists(candidates) & !dir.exists(candidates)]
  if (!length(found)) {
    if (required || nzchar(explicit)) stop("Input file not found. Checked:\n",
                                         paste(candidates, collapse = "\n"))
    return("")
  }
  normalizePath(found[1], mustWork = TRUE)
}

PERIOD_LEVELS <- c(paste0("S", 1:5), "Fruits", "AUC", "Slope", "Unresolved")
CHANNEL_LEVELS <- c("Total herbivore load", "EP adults", "LD adults",
                    "LD larvae", "LD egg clusters", "TS adults",
                    "Other herbivore", "Damage", "Resistance")
CHANNEL_COLORS <- c("Total herbivore load" = "#676767", "EP adults" = "#0072B2",
                    "LD adults" = "#D55E00", "LD larvae" = "#D55E00",
                    "LD egg clusters" = "#D55E00", "TS adults" = "#009E73",
                    "Other herbivore" = "#808080", "Damage" = "#B43C6B",
                    "Resistance" = "#8054A4")
CHANNEL_STRIPS <- c(
  "Total herbivore load" = "atop('Total herbivore', 'load')",
  "EP adults" = "atop(italic(E.~parvula), 'Adults')",
  "LD adults" = "atop(italic(L.~daturaphila), 'Adults')",
  "LD larvae" = "atop(italic(L.~daturaphila), 'Larvae')",
  "LD egg clusters" = "atop(italic(L.~daturaphila), 'Egg clusters')",
  "TS adults" = "atop(italic(T.~soror), 'Adults')",
  "Other herbivore" = "'Other herbivore'", "Damage" = "'Damage'",
  "Resistance" = "'Resistance'")
EVIDENCE_LEVELS <- c("Significant", "Suggestive", "Subthreshold", "Unavailable")
EVIDENCE_SHAPES <- c("Significant" = 21, "Suggestive" = 24,
                     "Subthreshold" = 22, "Unavailable" = 23)

############################
# 3. TEMPORAL AND BIOLOGICAL ANNOTATION
############################

extract_period <- function(x, trait_name = FALSE) {
  x <- tolower(text_clean(x))
  if (!nzchar(x) || x %in% c("not encoded", "unknown", "unresolved")) return("")
  # Integrated measurements and fruit context take precedence over
  # digits inside transformations or variable names.
  if (grepl("auc", x, fixed = TRUE)) return("AUC")
  if (grepl("slope", x, fixed = TRUE)) return("Slope")
  if (grepl("fruit", x, fixed = TRUE)) return("Fruits")
  hits <- character()
  for (j in 1:5) {
    pattern <- paste0("(^|[^a-z0-9])(s|session[ _-]*|assessment[ _-]*)", j, "([^0-9]|$)")
    damage_pattern <- paste0("(^|_)(dam|damage|r|resistance)_?", j, "(_|$)")
    if (grepl(pattern, x, perl = TRUE) ||
        (trait_name && grepl(damage_pattern, x, perl = TRUE))) hits <- c(hits, paste0("S", j))
  }
  for (day in names(DAY_TO_SESSION)) {
    pattern <- paste0("(^|[^0-9])", day, "([^0-9]|$)")
    if (grepl(pattern, x, perl = TRUE)) hits <- c(hits, unname(DAY_TO_SESSION[day]))
  }
  hits <- unique(hits)
  if (length(hits) > 1) stop("Multiple sampling periods encoded in: ", x,
                             ". Resolve with TRAIT_OVERRIDES.")
  if (length(hits)) hits else ""
}

parse_period <- function(trait, supplied_time = "") {
  a <- extract_period(trait, trait_name = TRUE)
  b <- extract_period(supplied_time)
  if (nzchar(a) && nzchar(b) && a != b) {
    stop("Conflicting sampling labels for ", trait, ": trait implies ", a,
         "; time column implies ", b, ". Check DAY_TO_SESSION or TRAIT_OVERRIDES.")
  }
  if (nzchar(a)) a else if (nzchar(b)) b else "Unresolved"
}

annotate_records <- function(input) {
  d <- data.table::copy(data.table::as.data.table(input))
  d[, cluster_id := region_id(column(d, c("cluster_id", "top_region_id", "region_id"), required = TRUE))]
  d[, trait := text_clean(column(d, c("trait", "raw_trait", "lodcolumn", "trait_name"), required = TRUE))]
  d[, chr := sub("^(chr(omosome)?|lg)[ _-]*", "", tolower(text_clean(
    column(d, c("chr", "chromosome", "linkage_group"), required = TRUE))), perl = TRUE)]
  d[, dataset := text_clean(column(d, c("dataset", "source", "data_source"), ""))]
  d[, trait_class := text_clean(column(d, c("trait_class", "class", "phenotype_class"), ""))]
  d[, lod := as_num(column(d, c("lod", "peak_lod", "lod_score"), required = TRUE))]
  d[, pos_cm := as_num(column(d, c("pos_cm", "peak_pos_cm", "position_cm", "pos", "position")))]
  old_domain <- tolower(text_clean(column(d, c("domain"), "")))
  tx <- tolower(d$trait)
  cls <- tolower(d$trait_class)
  ds <- tolower(d$dataset)
  d[, domain := "Other"]
  is_herb <- grepl("herbivor|colonization", paste(old_domain, cls, ds)) |
    grepl("herbivore_pressure|herbivore_load|total_herbivore|adult|larva|cluster", tx)
  is_damage <- grepl("damage", paste(old_domain, cls)) | grepl("(^|_)dam[1-5](_|$)|damage", tx)
  is_resistance <- grepl("resistance", paste(old_domain, cls)) | grepl("(^|_)r[1-5](_|$)|resistance", tx)
  d[is_herb, domain := "Herbivores"]
  d[is_damage & !is_herb, domain := "Damage"]
  d[is_resistance & !is_herb, domain := "Resistance"]

  original_taxon <- toupper(text_clean(column(d, c("taxon"), "")))
  original_stage <- tolower(text_clean(column(d, c("stage", "life_stage"), "")))
  d[, taxon := ""]
  d[, stage := ""]
  for (code in c("EP", "LD", "TS")) {
    d[domain == "Herbivores" & (grepl(paste0("(^|_)", tolower(code), "(_|$)"), tx) |
       original_taxon == code), taxon := code]
  }
  d[domain == "Herbivores" & (grepl("herbivore_pressure|herbivore_load|total_herbivore", tx) |
      original_taxon == "GENERAL"), taxon := "General"]
  d[domain == "Herbivores" & (grepl("adult", tx) | grepl("adult", original_stage)), stage := "Adults"]
  d[domain == "Herbivores" & (grepl("larva", tx) | grepl("larva", original_stage)), stage := "Larvae"]
  d[domain == "Herbivores" & (grepl("cluster|egg", tx) | grepl("cluster|egg", original_stage)), stage := "Egg clusters"]
  d[taxon == "General", stage := "Total load"]
  d[, channel := domain]
  d[domain == "Herbivores", channel := "Other herbivore"]
  d[taxon == "General", channel := "Total herbivore load"]
  d[taxon == "EP" & stage == "Adults", channel := "EP adults"]
  d[taxon == "LD" & stage == "Adults", channel := "LD adults"]
  d[taxon == "LD" & stage == "Larvae", channel := "LD larvae"]
  d[taxon == "LD" & stage == "Egg clusters", channel := "LD egg clusters"]
  d[taxon == "TS" & stage == "Adults", channel := "TS adults"]

  supplied <- text_clean(column(d, c("period", "time", "sampling_period", "sampling_time", "session"), ""))
  overrides <- data.table::as.data.table(TRAIT_OVERRIDES)
  if (anyDuplicated(overrides$trait)) stop("TRAIT_OVERRIDES has duplicated trait names.")
  override_index <- match(d$trait, overrides$trait)
  d[, period := vapply(seq_len(.N), function(i) {
    k <- override_index[i]
    if (!is.na(k) && nzchar(text_clean(overrides$period[k]))) return(text_clean(overrides$period[k]))
    if (domain[i] == "Other") return("Unresolved")
    parse_period(trait[i], supplied[i])
  }, character(1))]
  if (nrow(overrides)) for (i in which(!is.na(override_index))) {
    override_channel <- text_clean(overrides$channel[override_index[i]])
    if (nzchar(override_channel)) d[i, channel := override_channel]
  }
  if (any(!d$period %in% PERIOD_LEVELS)) stop("Unsupported period in TRAIT_OVERRIDES. Use: ", paste(PERIOD_LEVELS, collapse = ", "))
  if (any(!d$channel[d$domain != "Other"] %in% CHANNEL_LEVELS)) stop("Unsupported channel in TRAIT_OVERRIDES.")
  d[, period_kind := fifelse(grepl("^S[1-5]$", period), "Sampling session",
    fifelse(period == "Fruits", "Fruit-associated measurement",
    fifelse(period == "AUC", "Cumulative measurement",
    fifelse(period == "Slope", "Temporal slope", "Unresolved"))))]
  d[, effect_BB_AA := as_num(column(d, c("BB_minus_AA_z", "BB_minus_AA_standardized",
                                       "effect_BB_minus_AA_z", "standardized_effect")))]
  d[, supplied_evidence := text_clean(column(d, c("evidence_tier", "evidence_class", "evidence", "qtl_status"), ""))]
  d[, sig_cutoff := as_num(column(d, c("lod_threshold_0.05", "threshold_0.05", "lod_threshold_05",
    "threshold_05", "lod_sig", "sig_threshold", "significant_threshold")))]
  d[, sugg_cutoff := as_num(column(d, c("lod_threshold_0.20", "threshold_0.20", "lod_threshold_20",
    "threshold_20", "lod_sugg", "sugg_threshold", "suggestive_threshold")))]
  if (any(!nzchar(d$cluster_id) | !nzchar(d$trait) | !nzchar(d$chr))) stop("Empty region, trait, or chromosome identifier.")
  if (any(!is.finite(d$lod) | d$lod < 0)) stop("LOD values must be finite and nonnegative; inspect the input table.")
  # Remove only fully identical input records. Never choose the first
  # conflicting record or average duplicate maxima.
  d <- unique(d)
  keys <- c("cluster_id", "dataset", "trait")
  if (anyDuplicated(d[, ..keys])) stop("Conflicting duplicate region-trait records. Resolve duplicates in the input table.")
  d[, record_id := sprintf("profile_%04d", seq_len(.N))]
  add_evidence(d)
}

############################
# 4. EVIDENCE AND OPTIONAL EFFECTS
############################

normalise_evidence <- function(x) {
  x <- tolower(text_clean(x))
  out <- rep("Unavailable", length(x))
  # "Non-significant" alone does not distinguish suggestive from
  # subthreshold evidence, so it remains Unavailable.
  out[grepl("sub.?threshold|below.?suggestive", x)] <- "Subthreshold"
  out[grepl("suggest", x)] <- "Suggestive"
  out[x %in% c("significant", "genome-wide significant", "genomewide significant", "genome_wide_significant")] <- "Significant"
  out
}

add_evidence <- function(records, thresholds = NULL) {
  d <- data.table::copy(records)
  if (!is.null(thresholds) && nrow(thresholds)) {
    t <- data.table::as.data.table(thresholds)
    z <- data.table(trait = text_clean(column(t, c("trait", "raw_trait", "trait_name"), required = TRUE)),
      sig_external = as_num(column(t, c("lod_threshold_0.05", "threshold_0.05", "lod_threshold_05",
        "threshold_05", "lod_sig", "sig_threshold", "significant_threshold"), required = TRUE)),
      sugg_external = as_num(column(t, c("lod_threshold_0.20", "threshold_0.20", "lod_threshold_20",
        "threshold_20", "lod_sugg", "sugg_threshold", "suggestive_threshold"), required = TRUE)))
    keys <- "trait"
    dataset_col <- find_col(t, "dataset")
    if (nzchar(dataset_col)) {
      z[, dataset := text_clean(t[[dataset_col]])]
      keys <- c("dataset", "trait")
    }
    z <- unique(z)
    if (anyDuplicated(z[, ..keys])) stop("Duplicate/conflicting threshold records. Include dataset if trait names repeat.")
    d[, input_order__ := .I]
    d <- merge(d, z, by = keys, all.x = TRUE, sort = FALSE)
    setorder(d, input_order__)
    for (nm in c("sig", "sugg")) {
      internal <- paste0(nm, "_cutoff")
      external <- paste0(nm, "_external")
      a <- d[[internal]]; b <- d[[external]]
      if (any(is.finite(a) & is.finite(b) & abs(a-b) > 1e-8)) stop("Conflicting permutation thresholds for ", nm)
      set(d, j = internal, value = ifelse(is.finite(b), b, a))
    }
    d[, c("input_order__", "sig_external", "sugg_external") := NULL]
  }
  known <- is.finite(d$sig_cutoff) & is.finite(d$sugg_cutoff)
  if (any(known & (d$sig_cutoff < d$sugg_cutoff | d$sugg_cutoff < 0))) {
    stop("Invalid thresholds: significant cutoff must be >= suggestive cutoff >= 0.")
  }
  supplied <- normalise_evidence(d$supplied_evidence)
  calculated <- rep("Unavailable", nrow(d))
  calculated[known] <- "Subthreshold"
  calculated[known & d$lod >= d$sugg_cutoff] <- "Suggestive"
  calculated[known & d$lod >= d$sig_cutoff] <- "Significant"
  conflict <- known & supplied != "Unavailable" & supplied != calculated
  if (any(conflict)) stop("Supplied evidence labels disagree with permutation thresholds for: ",
                          paste(d$trait[conflict], collapse = ", "))
  d[, evidence := ifelse(known, calculated, supplied)]
  d[, evidence_source := ifelse(known, "Trait-specific permutation thresholds",
    ifelse(supplied != "Unavailable", "Supplied evidence label", "Unavailable"))]
  d
}

merge_optional_effects <- function(d, file) {
  if (!nzchar(file)) return(d)
  e <- fread(file)
  ec <- find_col(e, c("BB_minus_AA_z", "BB_minus_AA_standardized", "effect_BB_minus_AA_z", "standardized_effect"))
  if (!nzchar(ec)) {
    warning("No recognised standardized BB-AA effect column in ", basename(file), ". Matrix generation continues.")
    return(d)
  }
  z <- unique(data.table(cluster_id = region_id(column(e, c("cluster_id", "top_region_id", "region_id"), required = TRUE)),
    trait = text_clean(column(e, c("raw_trait", "trait", "trait_name"), required = TRUE)), extra_effect = as_num(e[[ec]])))
  if (anyDuplicated(z[, .(cluster_id, trait)])) stop("Conflicting optional effect records for a region-trait combination.")
  d[, input_order__ := .I]
  d <- merge(d, z, by = c("cluster_id", "trait"), all.x = TRUE, sort = FALSE)
  setorder(d, input_order__)
  conflict <- is.finite(d$effect_BB_AA) & is.finite(d$extra_effect) & abs(d$effect_BB_AA - d$extra_effect) > 1e-7
  if (any(conflict)) stop("Annotated and optional standardized effect tables disagree. Use matching pipeline outputs.")
  d[!is.finite(effect_BB_AA), effect_BB_AA := extra_effect]
  d[, c("input_order__", "extra_effect") := NULL]
  d
}

############################
# 5. VECTOR PDF EXPORT AND TEMPORAL MATRICES
############################

save_pdf <- function(plot, file, width, height) {
  # Temporary rendering avoids incomplete files in synced output folders.
  tmp <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp), add = TRUE)
  grDevices::pdf(tmp, width = width, height = height, family = PDF_FONT_FAMILY,
                onefile = TRUE, useDingbats = FALSE, paper = "special", bg = "white")
  device <- grDevices::dev.cur()
  tryCatch(print(plot), finally = grDevices::dev.off(device))
  if (!file.exists(tmp) || file.info(tmp)$size == 0) stop("PDF export failed: ", file)
  if (!file.copy(tmp, file, overwrite = TRUE)) stop("Cannot save PDF: ", file)
}

region_order <- function(d) {
  r <- d[, .(min_pos = finite_min(pos_cm), max_pos = finite_max(pos_cm)), by = .(cluster_id, chr)]
  if (anyDuplicated(r$cluster_id)) stop("A TOPREGION is assigned to multiple chromosomes.")
  r[, chr_order := as_num(chr)]
  r[, region_order := as_num(gsub("[^0-9]", "", cluster_id))]
  setorder(r, chr_order, chr, min_pos, region_order, na.last = TRUE)
  r[, row_label := paste0(gsub("_", " ", cluster_id), " (Chr ", chr, ")")]
  r[, row_y := rev(seq_len(.N))]
  r
}

make_temporal_matrix <- function(records, title, subtitle) {
  d <- copy(records)
  r <- region_order(d)
  channels <- CHANNEL_LEVELS[CHANNEL_LEVELS %in% d$channel]
  grids <- lapply(channels, function(ch) {
    default <- if (ch %in% c("Damage", "Resistance")) DAMAGE_SESSIONS else HERBIVORE_SESSIONS
    periods <- PERIOD_LEVELS[PERIOD_LEVELS %in% union(default, d[channel == ch, period])]
    CJ(channel = ch, period = periods, row_y = r$row_y, unique = TRUE)
  })
  grid <- rbindlist(grids)
  d <- merge(d, r[, .(cluster_id, chr, row_y)], by = c("cluster_id", "chr"), all.x = TRUE, sort = FALSE)
  setorder(d, cluster_id, channel, period, trait)
  # Preserve distinct traits in one cell with small vertical offsets.
  # LOD and effect values are never averaged or replaced by a maximum.
  d[, cell_records := .N, by = .(cluster_id, channel, period)]
  d[, y_plot := row_y + if (.N == 1L) 0 else seq(-0.22, 0.22, length.out = .N),
    by = .(cluster_id, channel, period)]
  for (table in list(d, grid)) {
    table[, channel := factor(channel, levels = channels)]
    table[, period := factor(period, levels = PERIOD_LEVELS)]
  }
  d[, evidence := factor(evidence, levels = EVIDENCE_LEVELS)]
  definitions <- c(Fruits = "Fruits = fruit-associated measurement",
                    AUC = "AUC = cumulative measurement", Slope = "Slope = temporal change")
  separate_note <- paste(definitions[names(definitions) %in% as.character(d$period)], collapse = "; ")
  p <- ggplot(grid, aes(x = period, y = row_y)) +
    geom_tile(fill = "#FAFBFC", color = "#E4E7EB", linewidth = 0.25, width = 1, height = 1) +
    geom_point(data = d, aes(y = y_plot, size = lod, fill = channel, shape = evidence),
               color = "#252B32", stroke = 0.45, alpha = 0.97) +
    facet_grid(. ~ channel, scales = "free_x", space = "free_x",
               labeller = labeller(channel = as_labeller(CHANNEL_STRIPS, label_parsed))) +
    scale_x_discrete(drop = TRUE, expand = expansion(add = 0.52)) +
    scale_y_continuous(breaks = r$row_y, labels = r$row_label,
                       limits = c(0.45, nrow(r) + 0.55), expand = expansion(mult = 0)) +
    scale_size_continuous(name = "LOD", range = c(2.3, 5.2), breaks = scales::breaks_pretty(n = 3)) +
    scale_fill_manual(values = CHANNEL_COLORS, guide = "none") +
    scale_shape_manual(name = "Evidence tier", values = EVIDENCE_SHAPES, drop = TRUE) +
    guides(shape = guide_legend(order = 1, override.aes = list(size = 3.5, fill = "#8795A5")),
           size = guide_legend(order = 2, override.aes = list(shape = 21, fill = "#8795A5"))) +
    labs(x = "Sampling session or separate measurement", y = NULL, title = title, subtitle = subtitle,
      caption = paste("Each symbol represents one retained trait-region profile; empty cells do not demonstrate absence of effects.",
                      separate_note, sep = "\n")) +
    theme_minimal(base_size = BASE_FONT_SIZE, base_family = PDF_FONT_FAMILY) +
    theme(panel.grid = element_blank(), panel.spacing.x = grid::unit(0.12, "in"),
      strip.text.x = element_text(size = BASE_FONT_SIZE - 2, color = "#17202B", margin = margin(b = 8)),
      strip.background = element_rect(fill = "#EEF2F6", color = NA),
      axis.text = element_text(color = "#202731"),
      axis.text.x = element_text(size = BASE_FONT_SIZE - 2, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = BASE_FONT_SIZE - 1),
      axis.title.x = element_text(size = BASE_FONT_SIZE - 1, margin = margin(t = 9)),
      plot.title = element_text(face = "bold", size = BASE_FONT_SIZE + 2),
      plot.subtitle = element_text(size = BASE_FONT_SIZE - 1, margin = margin(b = 10)),
      plot.caption = element_text(size = BASE_FONT_SIZE - 3, hjust = 0, margin = margin(t = 10)),
      legend.position = "bottom", legend.box = "vertical", legend.title = element_text(size = BASE_FONT_SIZE - 1),
      legend.text = element_text(size = BASE_FONT_SIZE - 2), plot.margin = margin(12, 12, 10, 8))
  list(plot = p, data = d, height = max(6.0, 2.95 + 0.27 * nrow(r)))
}

############################
# 6. OPTIONAL GENOTYPE MEANS: NO NEW STATISTICAL TESTS
############################

read_group_means <- function(file) {
  g <- fread(file)
  if (nzchar(GROUP_SCALE_COLUMN)) {
    if (!GROUP_SCALE_COLUMN %in% names(g)) stop("GROUP_SCALE_COLUMN is absent.")
    g <- g[text_clean(get(GROUP_SCALE_COLUMN)) == GROUP_SCALE_VALUE]
  }
  getcol <- function(key, choices, required = FALSE) find_col(g, choices, required, GROUP_COLUMNS[[key]])
  region <- getcol("region", c("cluster_id", "top_region_id", "region_id"), TRUE)
  trait <- getcol("trait", c("raw_trait", "trait", "trait_name"), TRUE)
  genotype <- getcol("genotype", c("genotype", "geno", "genotype_group", "geno_class", "genotype_class"), TRUE)
  mean_col <- getcol("mean", c("mean_z", "z_mean", "mean_zscore", "mean_z_score", "mean_phenotype_z",
    "mean_standardized", "mean_std", "mean", "group_mean", "mean_value", "emmean"), TRUE)
  if (!GROUP_MEAN_SCALE %in% c("auto", "z", "input")) stop("GROUP_MEAN_SCALE must be auto, z, or input.")
  is_z <- if (GROUP_MEAN_SCALE == "auto") grepl("(^|_)z($|_)|zscore|standardized|_std$", tolower(mean_col)) else GROUP_MEAN_SCALE == "z"
  # Unqualified SE/SD columns are used with a z-mean only when the
  # user explicitly declares GROUP_MEAN_SCALE='z' or names the columns.
  se_choices <- if (is_z) c("se_z", "z_se", "sem_z", "se_standardized") else c("se", "sem", "mean_se", "se_mean", "std_error", "SE")
  sd_choices <- if (is_z) c("sd_z", "z_sd", "sd_standardized") else c("sd", "std_dev", "SD")
  if (GROUP_MEAN_SCALE == "z") {
    se_choices <- c(se_choices, "se", "sem", "mean_se", "se_mean")
    sd_choices <- c(sd_choices, "sd", "std_dev")
  }
  se_col <- getcol("se", se_choices)
  sd_col <- getcol("sd", sd_choices)
  n_col <- getcol("n", c("n", "N", "n_nonmissing", "n_non_missing", "n_individuals", "n_obs"))
  letter_col <- getcol("letters", c("tukey_letter", "tukey_letters", "letters", "letter", "cld", ".group"))
  z <- data.table(cluster_id = region_id(g[[region]]), trait = text_clean(g[[trait]]),
    genotype = toupper(text_clean(g[[genotype]])), mean_value = as_num(g[[mean_col]]),
    se_value = if (nzchar(se_col)) as_num(g[[se_col]]) else NA_real_,
    sd_value = if (nzchar(sd_col)) as_num(g[[sd_col]]) else NA_real_,
    n = if (nzchar(n_col)) as_num(g[[n_col]]) else NA_real_,
    group_letter = if (nzchar(letter_col)) text_clean(g[[letter_col]]) else "")
  z[, genotype := gsub("[/| _-]", "", genotype)]
  z[genotype == "BA", genotype := "AB"]
  z[genotype %in% c("1", "2", "3"), genotype := c("AA", "AB", "BB")[as.integer(genotype)]]
  if (any(!z$genotype %in% c("AA", "AB", "BB"))) stop("Genotypes must be AA/AB/BB (or R/qtl codes 1/2/3). Other codes need explicit recoding.")
  if (any(z$se_value < 0, na.rm = TRUE) || any(z$sd_value < 0, na.rm = TRUE)) stop("Negative genotype SE or SD.")
  z[!is.finite(se_value) & is.finite(sd_value) & is.finite(n) & n > 1,
    se_value := sd_value / sqrt(n)]
  z <- unique(z)
  if (anyDuplicated(z[, .(cluster_id, trait, genotype)])) {
    stop("Conflicting genotype summaries. If scales occupy separate rows, set GROUP_SCALE_COLUMN and GROUP_SCALE_VALUE.")
  }
  z[, genotype := factor(genotype, levels = c("AA", "AB", "BB"))]
  list(data = z, is_z = is_z, mean_column = mean_col, se_column = se_col)
}

make_focal_profiles <- function(records, group_file, outdir) {
  gm <- read_group_means(group_file)
  focal <- copy(records[cluster_id %in% FOCAL_REGIONS])
  if (!nrow(focal)) stop("No focal-region records are available.")
  if (anyDuplicated(focal[, .(cluster_id, trait)])) stop("Repeated focal trait names across datasets cannot be matched unambiguously to genotype means.")
  joined <- merge(focal, gm$data, by = c("cluster_id", "trait"), all.x = TRUE, sort = FALSE)
  fwrite(joined, file.path(outdir, "Table5_focal_genotype_means_by_period.csv"))
  coverage <- joined[, .(n_genotypes_with_mean = uniqueN(as.character(genotype[is.finite(mean_value)])),
                         n_genotypes_with_SE = uniqueN(as.character(genotype[is.finite(mean_value) & is.finite(se_value)]))),
                     by = .(cluster_id, trait, period)]
  fwrite(coverage, file.path(outdir, "Genotype_mean_coverage.csv"))
  if (any(coverage$n_genotypes_with_mean < 3)) warning("Some focal traits lack one or more genotype means; see Genotype_mean_coverage.csv.")
  if (!any(is.finite(joined$mean_value))) stop("No finite means matched focal region-trait records.")

  finite_values <- c(joined$mean_value, joined$mean_value - joined$se_value, joined$mean_value + joined$se_value)
  finite_values <- finite_values[is.finite(finite_values)]
  common_range <- range(finite_values)
  pad <- max(0.12, diff(common_range) * 0.15)
  common_range <- common_range + c(-pad, pad * 1.8)
  colors <- c("AA" = "#2878B5", "AB" = "#EBA582", "BB" = "#B5163B")
  regions <- FOCAL_REGIONS[FOCAL_REGIONS %in% focal$cluster_id]
  region_plots <- lapply(regions, function(region) {
    traits <- copy(focal[cluster_id == region])
    traits[, period_rank := match(period, PERIOD_LEVELS)]
    traits[, channel_rank := match(channel, CHANNEL_LEVELS)]
    setorder(traits, period_rank, channel_rank, trait)
    small <- lapply(seq_len(nrow(traits)), function(i) {
      rec <- traits[i]
      dd <- copy(joined[cluster_id == region & trait == rec$trait & is.finite(mean_value)])
      # Include NA placeholders to keep absent genotypes visible and
      # avoid connecting AA directly to BB across a missing AB group.
      template <- data.table(genotype = factor(c("AA", "AB", "BB"), levels = c("AA", "AB", "BB")))
      dd <- merge(template, dd, by = "genotype", all.x = TRUE, sort = TRUE)
      vals <- c(dd$mean_value, dd$mean_value-dd$se_value, dd$mean_value+dd$se_value)
      vals <- vals[is.finite(vals)]
      own_pad <- if (length(vals)) max(0.10, diff(range(vals)) * 0.13) else 0.1
      dd[, letter_y := mean_value + fifelse(is.finite(se_value), se_value, 0) + if (gm$is_z) pad * 0.4 else own_pad]
      title <- paste(rec$period, rec$channel, sep = " | ")
      p <- ggplot(dd, aes(x = genotype, y = mean_value)) +
        geom_errorbar(data = dd[is.finite(mean_value) & is.finite(se_value)],
                      aes(ymin = mean_value-se_value, ymax = mean_value+se_value),
                      width = 0.12, linewidth = 0.40, color = "#38434F") +
        geom_point(aes(fill = genotype), size = 2.8, shape = 21, color = "#28323B", stroke = 0.4, na.rm = TRUE) +
        scale_fill_manual(values = colors, drop = FALSE, name = "Genotype") +
        scale_x_discrete(drop = FALSE) +
        labs(title = paste(strwrap(title, width = 26), collapse = "\n"), x = NULL,
             y = if (i %% 2 == 1) if (gm$is_z) "Mean phenotype z-score" else "Mean phenotype (input scale)" else NULL) +
        theme_classic(base_size = GENOTYPE_FONT_SIZE, base_family = PDF_FONT_FAMILY) +
        theme(plot.title = element_text(face = "bold", size = GENOTYPE_FONT_SIZE, hjust = 0.5),
              axis.text = element_text(color = "#202731"), legend.position = "none",
              panel.grid.major.y = element_line(color = "#E6E9ED", linewidth = 0.25),
              plot.margin = margin(8, 8, 8, 6))
      if (gm$is_z) p <- p + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "#8795A5") +
        coord_cartesian(ylim = common_range)
      else p <- p + scale_y_continuous(expand = expansion(mult = c(0.10, 0.30)))
      if (SHOW_IMPORTED_GROUP_LETTERS && any(nzchar(text_clean(dd$group_letter)))) {
        p <- p + geom_text(data = dd[nzchar(text_clean(group_letter)) & is.finite(mean_value)],
                            aes(y = letter_y, label = group_letter), size = 3.3)
      }
      if (!any(is.finite(dd$mean_value))) p <- p + annotate("text", x = 2, y = 0, label = "Means unavailable", size = 3)
      p
    })
    loc <- region_order(records[cluster_id == region])
    location_label <- if (is.finite(loc$min_pos[1]) && is.finite(loc$max_pos[1])) {
      sprintf("Chr %s: %.1f-%.1f cM", loc$chr[1], loc$min_pos[1], loc$max_pos[1])
    } else paste("Chr", loc$chr[1])
    panel <- patchwork::wrap_plots(small, ncol = 2) +
      patchwork::plot_annotation(title = gsub("_", " ", region), subtitle = location_label,
        theme = theme(plot.title = element_text(face = "bold", size = BASE_FONT_SIZE + 1),
          plot.subtitle = element_text(size = BASE_FONT_SIZE - 1),
          text = element_text(family = PDF_FONT_FAMILY)))
    # Preserve the region's own annotations when nesting patchworks.
    patchwork::wrap_elements(full = panel)
  })
  max_traits <- max(focal[, .N, by = cluster_id]$N)
  height <- max(5.4, 1.5 + 2.1 * ceiling(max_traits/2))
  scale_note <- if (gm$is_z) "Shared z-score scale." else "Trait-specific input scales; compare genotype differences within each trait."
  plot <- patchwork::wrap_plots(region_plots, ncol = length(regions)) +
    patchwork::plot_annotation(
      title = "B  Genotype profiles ordered by sampling period",
      subtitle = paste("AA = Teotihuacan; AB = heterozygote; BB = Ticuman.", scale_note),
      caption = paste("Points: supplied genotype means. Whiskers: +/- 1 SE, when available. AUC and slope are separate temporal summaries.",
        if (SHOW_IMPORTED_GROUP_LETTERS && any(nzchar(text_clean(joined$group_letter))))
          "Letters are imported from the source table; no new pairwise tests are performed." else "No new pairwise tests are performed.", sep = "\n"),
      theme = theme(plot.title = element_text(face = "bold", size = BASE_FONT_SIZE + 2),
        plot.subtitle = element_text(size = BASE_FONT_SIZE - 2),
        plot.caption = element_text(size = BASE_FONT_SIZE - 3, hjust = 0), text = element_text(family = PDF_FONT_FAMILY)))
  list(plot = plot, height = height, coverage = coverage)
}

############################
# 7. MAIN WORKFLOW
############################

run_temporal_herbivore <- function(root_dir = ROOT_DIR) {
  ensure_packages()
  root <- normalizePath(root_dir, mustWork = TRUE)
  input <- resolve_path(INPUT_FILE, c(
    "Herbivore_specificity_STEP4/TableS2_trait_level_QTL_effects_annotated.csv",
    "Sharedtoppeaks/TEO_topLOD_combined_cluster_members_window10cM.csv"), root, TRUE)
  threshold_file <- resolve_path(THRESHOLD_FILE, character(), root)
  effect_file <- resolve_path(EFFECT_FILE, "Module_effect_analysis_STEP4_effect_sizes/STEP4_module_trait_effect_size_summary.csv", root)
  group_file <- resolve_path(GROUP_MEANS_FILE, c(
    "Module_effect_analysis_STEP4_effect_sizes/STEP4_genotype_group_means_LONG.csv",
    "Herbivore_specificity_STEP4/TableS8_TOPREGION5_vs_TOPREGION23_genotype_group_means.csv"), root)
  outdir <- file.path(root, OUTPUT_SUBDIR)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  message("Reading: ", input)
  d <- annotate_records(fread(input))
  if (nzchar(threshold_file)) d <- add_evidence(d, fread(threshold_file))
  d <- merge_optional_effects(d, effect_file)
  fwrite(d, file.path(outdir, "Table0_trait_annotation_audit.csv"))
  keep <- c("Herbivores", "Damage", if (INCLUDE_RECIPROCAL_RESISTANCE) "Resistance")
  d <- d[domain %in% keep]
  if (!nrow(d[domain == "Herbivores"])) stop("No herbivore records were recognised. Inspect Table0_trait_annotation_audit.csv.")
  if (any(d$period == "Unresolved")) warning("Unresolved sampling labels retained; inspect Table0_trait_annotation_audit.csv and use TRAIT_OVERRIDES if needed.")
  if (any(d$channel == "Other herbivore")) warning("Some herbivores have unrecognised taxon/stage labels; see the annotation audit.")
  if (any(d$evidence == "Unavailable")) message("Evidence tiers are unavailable for ", sum(d$evidence == "Unavailable"),
    " records. No significance is inferred from raw LOD alone.")
  fwrite(d, file.path(outdir, "Table1_temporal_trait_region_records.csv"))
  fwrite(unique(d[, .(dataset, trait, lod_threshold_0.05 = NA_real_, lod_threshold_0.20 = NA_real_)]),
         file.path(outdir, "Optional_trait_thresholds_template.csv"))
  herb <- d[domain == "Herbivores"]
  # These are counts of mapping records, never insect counts.
  counts <- herb[, .(n_trait_region_profiles = .N, trait_names = safe_join(trait)),
                  by = .(cluster_id, chr, channel, period)]
  fwrite(counts, file.path(outdir, "Table2_region_channel_period_counts.csv"))
  summary <- herb[, .(n_trait_region_profiles = .N, n_herbivore_channels = uniqueN(channel),
    n_sampling_sessions = uniqueN(period[period_kind == "Sampling session"]),
    channels = safe_join(channel), periods = safe_join(period),
    temporal_records = safe_join(paste(channel, period, sep = ": "))), by = .(cluster_id, chr)]
  fwrite(summary, file.path(outdir, "Table3_temporal_region_summary.csv"))
  focal <- copy(d[cluster_id %in% FOCAL_REGIONS])
  focal[, period_order := match(period, PERIOD_LEVELS)]
  setorder(focal, cluster_id, period_order, channel, trait)
  fwrite(focal, file.path(outdir, "Table4_focal_trait_records.csv"))

  main <- make_temporal_matrix(herb, "A  Herbivore top-LOD maxima across sampling periods",
    paste(nrow(herb), "trait-region profiles in", uniqueN(herb$cluster_id), "genomic regions"))
  save_pdf(main$plot, file.path(outdir, "Figure2A_temporal_topLOD_matrix.pdf"), PDF_WIDTH, main$height)
  fwrite(main$data[cell_records > 1], file.path(outdir, "Multiple_records_per_matrix_cell.csv"))
  if (MAKE_CONTEXT_MATRIX) {
    context <- make_temporal_matrix(d, "Temporal distribution of herbivore and damage top-LOD maxima",
      "Sampling-specific measurements, cumulative damage, and damage slope retain separate columns")
    save_pdf(context$plot, file.path(outdir, "FigureS4_temporal_herbivore_damage_matrix.pdf"), CONTEXT_PDF_WIDTH, context$height)
  }

  focal_plot <- NULL
  # Prevent stale optional panels from an earlier run being mistaken
  # for outputs generated with the current inputs.
  unlink(file.path(outdir, c("Figure2B_focal_genotype_profiles_by_period.pdf",
                            "Figure2_temporal_MAIN.pdf")))
  genotype_status <- "Genotype plotting disabled in settings."
  if (MAKE_GENOTYPE_PANELS) {
    if (!nzchar(group_file)) {
      genotype_status <- "Genotype panels were not generated: optional genotype-mean file was not found. Both temporal matrices remain available."
    } else {
      focal_plot <- tryCatch(make_focal_profiles(d, group_file, outdir), error = function(e) {
        genotype_status <<- paste("Genotype panels were not generated:", conditionMessage(e),
          "Inspect GROUP_COLUMNS and GROUP_MEAN_SCALE. Both temporal matrices remain available.")
        warning(genotype_status)
        NULL
      })
      if (!is.null(focal_plot)) {
        save_pdf(focal_plot$plot, file.path(outdir, "Figure2B_focal_genotype_profiles_by_period.pdf"), PDF_WIDTH, focal_plot$height)
        combined <- patchwork::wrap_plots(patchwork::wrap_elements(full = main$plot),
          patchwork::wrap_elements(full = focal_plot$plot),
          ncol = 1, heights = c(main$height, focal_plot$height))
        save_pdf(combined, file.path(outdir, "Figure2_temporal_MAIN.pdf"), PDF_WIDTH, main$height + focal_plot$height)
        genotype_status <- "Genotype panels and combined figure were generated. Inspect Genotype_mean_coverage.csv for missing means or SEs."
      }
    }
  }
  inputs <- data.table(role = c("Trait-region records", "Permutation thresholds", "Standardized effects", "Genotype means"),
                      file = c(input, threshold_file, effect_file, group_file))
  fwrite(inputs, file.path(outdir, "Input_files.csv"))
  notes <- c(
    "Temporal presentation of existing top-LOD results",
    "", paste("Source:", input),
    paste("Herbivore trait-region profiles:", nrow(herb)),
    paste("Regions containing herbivore maxima:", uniqueN(herb$cluster_id)),
    paste("Region-channel links (ignoring sampling time):", nrow(unique(herb[, .(cluster_id, channel)]))),
    paste("Day-to-session mapping:", paste(names(DAY_TO_SESSION), DAY_TO_SESSION, sep = "=", collapse = "; ")),
    "", "Symbols represent individual retained maxima. No raw counts are pooled and no QTL scans are rerun.",
    "Empty cells mean no retained maximum in the input. They do not demonstrate an absent genetic effect or establish whether a phenotype was measured.",
    "Different temporal maxima do not by themselves establish a genotype-by-time interaction.",
    "Fruits, AUC, and slope remain distinct from sampling sessions.",
    "Taxon abbreviations: EP = Epitrix parvula; LD = Lema daturaphila; TS = Trichobaris soror.",
    "Evidence uses supplied labels or trait-specific permutation thresholds; unknown tiers remain Unavailable.",
    "Thresholds must come from the original matching trait-specific scans; do not use genotype ANOVA P-values as QTL evidence.",
    "To add missing thresholds, COPY Optional_trait_thresholds_template.csv to a new filename, fill it, and set THRESHOLD_FILE to that copy.",
    "The template itself is refreshed on each run; do not use it as your permanent threshold table.",
    "A supplied generic mean column is plotted on its input scale unless explicitly declared to be a z-score.",
    "Whiskers are +/- 1 SE. They are omitted where valid SEs or matching SD and sample size are unavailable.",
    "Group letters, if present, are imported. No new ANOVA, Tukey, or permutation tests are run.",
    "Within a TOPREGION, different traits may use different positions. These panels are not same-marker temporal trajectories.",
    "The upstream definition of total herbivore load is unchanged; consult the phenotype-preparation script for its construction.",
    "", genotype_status)
  writeLines(notes, file.path(outdir, "Plotting_notes.txt"), useBytes = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(outdir, "Session_info.txt"))
  message("\nFinished. Output directory: ", outdir)
  message(genotype_status)
  invisible(list(records = d, counts = counts, region_summary = summary,
                 main_matrix = main$plot, focal = focal_plot, output_dir = outdir))
}

# Runs when sourced or executed with Rscript. The option is useful only
# when importing functions for programmatic checks or custom workflows.
if (!isTRUE(getOption("herbivore.temporal.define_only", FALSE))) {
  temporal_results <- run_temporal_herbivore()
}
