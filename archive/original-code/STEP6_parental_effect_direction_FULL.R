############################################################
# STEP 6: DIRECTION OF PARENTAL ALLELIC EFFECTS
# Datura stramonium F2 QTL study
#
# Central biological question
# ---------------------------
# Does the TIC-derived B allele consistently produce:
#   - higher defensive chemistry?
#   - lower herbivore abundance?
#   - lower damage?
#   - higher resistance?
#   - higher fitness?
#
# The script distinguishes TWO different quantities:
#
# 1. RAW PHENOTYPIC DIRECTION
#       BB - AA > 0  -> TIC homozygote has a higher phenotype
#       BB - AA < 0  -> TIC homozygote has a lower phenotype
#
# 2. EXPECTATION-ALIGNED DIRECTION
#       Chemistry   : higher is provisionally expected for TIC
#       Herbivores  : lower is expected for TIC
#       Damage      : lower is expected for TIC
#       Resistance  : higher is expected for TIC
#       Fitness     : higher is expected for TIC
#
# Growth is not assigned an automatic favourable direction.
# Chemistry ratios and chemistry PCs are treated as biologically
# ambiguous unless their expected direction is manually specified.
#
# Required input
# --------------
# Additive_dominance_PVE_STEP5/
#   TableS3_additive_dominance_PVE_FULL.csv
#
# Fallback input
# --------------
# Additive_dominance_PVE_STEP5/
#   Table1_additive_dominance_PVE_manuscript.csv
#
# Expected working directory
# --------------------------
# setwd("~/Desktop/Desktop - MijailDelaCruz’s MacBook Air/manuscript_JNFchangs_qtls2023/QTL_2021_ms/QTL_2026")
############################################################

############################
# 0. Packages
############################
required_pkgs <- c(
  "data.table",
  "ggplot2",
  "ragg",
  "scales",
  "patchwork",
  "svglite"
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(data.table)
library(ggplot2)
library(scales)
library(patchwork)

############################
# 1. Paths
############################
ROOT_DIR <- getwd()

STEP5_DIR <- file.path(
  ROOT_DIR,
  "Additive_dominance_PVE_STEP5"
)

FULL_INPUT_FILE <- file.path(
  STEP5_DIR,
  "TableS3_additive_dominance_PVE_FULL.csv"
)

FALLBACK_INPUT_FILE <- file.path(
  STEP5_DIR,
  "Table1_additive_dominance_PVE_manuscript.csv"
)

OUTDIR <- file.path(
  ROOT_DIR,
  "Parental_effect_direction_STEP6"
)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

############################
# 2. User settings
############################

# Effects smaller than this absolute value on the standardized
# phenotype scale are treated as weak for directional classification.
EFFECT_DIRECTION_THRESHOLD_Z <- 0.10

# Focal regions used in detailed output tables and figure labels.
FOCAL_REGIONS <- c(
  "TOPREGION_5",
  "TOPREGION_23"
)

# Maximum number of region labels shown automatically in the
# expectation-alignment matrix. All regions remain in the tables.
MAX_REGION_LABELS_IN_MATRIX <- 40

EXPORT_PDF <- TRUE
EXPORT_SVG <- TRUE

TRAIT_CLASS_LEVELS <- c(
  "Growth",
  "Chemistry",
  "Herbivores",
  "Damage",
  "Resistance",
  "Fitness",
  "Other"
)

RAW_DIRECTION_LEVELS <- c(
  "B increases phenotype",
  "Weak / near zero",
  "B decreases phenotype",
  "Effect unavailable"
)

EXPECTATION_STATUS_LEVELS <- c(
  "Supports TIC expectation",
  "Weak / near zero",
  "Opposes TIC expectation",
  "Not directionally evaluated"
)

REGION_PATTERN_LEVELS <- c(
  "Uniformly supports TIC expectation",
  "Predominantly supports TIC expectation",
  "Mixed support and opposition",
  "Predominantly opposes TIC expectation",
  "Uniformly opposes TIC expectation",
  "Only weak evaluated effects",
  "No directionally evaluated traits"
)

INHERITANCE_LEVELS <- c(
  "Approximately additive",
  "TEO dominance",
  "TIC dominance",
  "Overdominance",
  "Underdominance",
  "Weak homozygote contrast",
  "Unclassified"
)

# Colorblind-conscious palettes.
RAW_DIRECTION_COLORS <- c(
  "B increases phenotype" = "#D55E00",
  "Weak / near zero"       = "#BDBDBD",
  "B decreases phenotype" = "#0072B2",
  "Effect unavailable"     = "#F0F0F0"
)

EXPECTATION_COLORS <- c(
  "Supports TIC expectation"   = "#009E73",
  "Weak / near zero"           = "#BDBDBD",
  "Opposes TIC expectation"    = "#CC79A7",
  "Not directionally evaluated" = "#E6E6E6"
)

REGION_PATTERN_COLORS <- c(
  "Uniformly supports TIC expectation"     = "#006D2C",
  "Predominantly supports TIC expectation" = "#66C2A4",
  "Mixed support and opposition"           = "#F1A340",
  "Predominantly opposes TIC expectation"  = "#C51B7D",
  "Uniformly opposes TIC expectation"      = "#7A0177",
  "Only weak evaluated effects"             = "#969696",
  "No directionally evaluated traits"       = "#D9D9D9"
)

INHERITANCE_COLORS <- c(
  "Approximately additive"   = "#0072B2",
  "TEO dominance"            = "#E69F00",
  "TIC dominance"            = "#009E73",
  "Overdominance"            = "#CC79A7",
  "Underdominance"           = "#D55E00",
  "Weak homozygote contrast" = "#7F7F7F",
  "Unclassified"             = "#BDBDBD"
)

# -----------------------------------------------------------------
# OPTIONAL MANUAL OVERRIDES OF BIOLOGICAL EXPECTED DIRECTION
# -----------------------------------------------------------------
# expected_sign = +1 means a HIGHER value is expected for TIC.
# expected_sign = -1 means a LOWER value is expected for TIC.
# expected_sign = NA means the trait is not directionally evaluated.
#
# Add exact trait names when a chemistry PC, ratio, or another derived
# trait has a known interpretation.
#
# Example:
# MANUAL_EXPECTED_DIRECTIONS <- data.table(
#   raw_trait = c("chemistry_PC1", "scopolamine_atropine_ratio"),
#   expected_sign = c(1, NA_real_),
#   expectation_label = c(
#     "Higher PC1 indicates greater total alkaloid concentration",
#     "No universal favourable direction for this ratio"
#   )
# )
MANUAL_EXPECTED_DIRECTIONS <- data.table(
  raw_trait = character(),
  expected_sign = numeric(),
  expectation_label = character()
)

############################
# 3. Helper functions
############################
trim_char <- function(x) {
  trimws(as.character(x))
}

safe_first <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[1]
}

safe_median <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  median(x)
}

safe_mean <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_paste <- function(x, sep = "; ") {
  x <- unique(trim_char(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0L) return("")
  paste(sort(x), collapse = sep)
}

extract_numeric_component <- function(x) {
  suppressWarnings(
    as.numeric(gsub("[^0-9.-]", "", as.character(x)))
  )
}

find_first_column <- function(candidates, available_names) {
  hit <- candidates[candidates %in% available_names]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

normalize_trait_class <- function(raw_trait, trait_class) {
  tr <- tolower(trim_char(raw_trait))
  tc <- tolower(trim_char(trait_class))

  # alt1-alt5 = altura / height, not alkaloids.
  if (grepl("^alt[1-5]$", tr)) return("Growth")

  if (
    grepl("growth|height|altura|size|biomass|diam|leaf|rgr", tc) ||
    grepl("growth|height|altura|size|biomass|diam|leaf|rgr", tr)
  ) {
    return("Growth")
  }

  if (
    grepl("chem|alkaloid|atrop|scopol|hyoscy|tropane|metabol", tc) ||
    grepl("chem|alkaloid|atrop|scopol|hyoscy|tropane|metabol", tr)
  ) {
    return("Chemistry")
  }

  if (
    grepl("herbivore", tc) ||
    grepl("herbivore|pressure|adult|larva|cluster|zmean", tr)
  ) {
    return("Herbivores")
  }

  if (
    grepl("damage", tc) ||
    grepl("damage|^dam[0-9]+$", tr)
  ) {
    return("Damage")
  }

  if (
    grepl("resist", tc) ||
    grepl("resist|^r[0-9]+$", tr)
  ) {
    return("Resistance")
  }

  if (
    grepl("fitness|seed|surviv|fecund|fruit", tc) ||
    grepl("fitness|seed|surviv|fecund|fruit", tr)
  ) {
    return("Fitness")
  }

  "Other"
}

# Class-level expected direction.
# Chemistry ratios and PCs are not assigned automatically because their
# biological direction depends on the loadings/numerator/denominator.
default_expected_direction <- function(raw_trait, trait_class) {
  tr <- tolower(trim_char(raw_trait))
  tc <- trim_char(trait_class)

  if (tc == "Chemistry") {
    if (grepl("ratio|(^|[_.])pc[0-9]*($|[_.])|principal", tr)) {
      return(list(
        expected_sign = NA_real_,
        expectation_label = "Chemistry ratio/PC: direction requires manual biological interpretation"
      ))
    }

    return(list(
      expected_sign = 1,
      expectation_label = "Higher defensive-chemistry value expected for TIC"
    ))
  }

  if (tc == "Herbivores") {
    return(list(
      expected_sign = -1,
      expectation_label = "Lower herbivore abundance/pressure expected for TIC"
    ))
  }

  if (tc == "Damage") {
    return(list(
      expected_sign = -1,
      expectation_label = "Lower damage expected for TIC"
    ))
  }

  if (tc == "Resistance") {
    return(list(
      expected_sign = 1,
      expectation_label = "Higher resistance expected for TIC"
    ))
  }

  if (tc == "Fitness") {
    return(list(
      expected_sign = 1,
      expectation_label = "Higher fitness expected for TIC"
    ))
  }

  list(
    expected_sign = NA_real_,
    expectation_label = paste0(
      tc,
      ": no universal directional expectation assigned"
    )
  )
}

classify_raw_direction <- function(effect_z) {
  if (!is.finite(effect_z)) return("Effect unavailable")

  if (effect_z > EFFECT_DIRECTION_THRESHOLD_Z) {
    return("B increases phenotype")
  }

  if (effect_z < -EFFECT_DIRECTION_THRESHOLD_Z) {
    return("B decreases phenotype")
  }

  "Weak / near zero"
}

classify_expectation_status <- function(aligned_effect_z, expected_sign) {
  if (!is.finite(expected_sign)) {
    return("Not directionally evaluated")
  }

  if (!is.finite(aligned_effect_z)) {
    return("Not directionally evaluated")
  }

  if (aligned_effect_z > EFFECT_DIRECTION_THRESHOLD_Z) {
    return("Supports TIC expectation")
  }

  if (aligned_effect_z < -EFFECT_DIRECTION_THRESHOLD_Z) {
    return("Opposes TIC expectation")
  }

  "Weak / near zero"
}

classify_region_pattern <- function(n_support, n_oppose, n_weak, n_evaluated) {
  if (n_evaluated == 0L) {
    return("No directionally evaluated traits")
  }

  n_directional <- n_support + n_oppose

  if (n_directional == 0L) {
    return("Only weak evaluated effects")
  }

  if (n_support > 0L && n_oppose > 0L) {
    return("Mixed support and opposition")
  }

  if (n_support == n_directional) {
    if (n_weak == 0L) {
      return("Uniformly supports TIC expectation")
    }
    return("Predominantly supports TIC expectation")
  }

  if (n_oppose == n_directional) {
    if (n_weak == 0L) {
      return("Uniformly opposes TIC expectation")
    }
    return("Predominantly opposes TIC expectation")
  }

  "Mixed support and opposition"
}

inheritance_group <- function(inheritance_class) {
  x <- trim_char(inheritance_class)

  if (x == "Approximately additive") return("Additive")
  if (x %in% c("TEO dominance", "TIC dominance")) {
    return("Parental dominance")
  }
  if (x %in% c("Overdominance", "Underdominance")) {
    return("Transgressive heterozygote")
  }
  if (x == "Weak homozygote contrast") return("Weak contrast")
  "Unclassified"
}

safe_binomial_test <- function(successes, trials) {
  if (!is.finite(successes) || !is.finite(trials) || trials <= 0L) {
    return(c(p_value = NA_real_, estimate = NA_real_))
  }

  test <- tryCatch(
    binom.test(successes, trials, p = 0.5),
    error = function(e) NULL
  )

  if (is.null(test)) {
    return(c(p_value = NA_real_, estimate = NA_real_))
  }

  c(
    p_value = test$p.value,
    estimate = unname(test$estimate)
  )
}

# macOS-safe graphics export.
save_plot_multi <- function(
    plot_object,
    filename_stem,
    width,
    height,
    dpi = 600
) {
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

  tiff_file <- file.path(OUTDIR, paste0(filename_stem, ".tiff"))
  png_file  <- file.path(OUTDIR, paste0(filename_stem, ".png"))
  pdf_file  <- file.path(OUTDIR, paste0(filename_stem, ".pdf"))
  svg_file  <- file.path(OUTDIR, paste0(filename_stem, ".svg"))

  for (f in c(tiff_file, png_file, pdf_file, svg_file)) {
    if (file.exists(f)) unlink(f)
  }

  ragg::agg_tiff(
    filename = tiff_file,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw",
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  ragg::agg_png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = 300,
    background = "white"
  )
  print(plot_object)
  grDevices::dev.off()

  if (isTRUE(EXPORT_SVG)) {
    tmp_svg <- tempfile(fileext = ".svg")

    svg_ok <- tryCatch(
      {
        svglite::svglite(
          file = tmp_svg,
          width = width,
          height = height,
          bg = "white"
        )
        print(plot_object)
        grDevices::dev.off()
        file.exists(tmp_svg) && file.info(tmp_svg)$size > 0
      },
      error = function(e) {
        if (grDevices::dev.cur() > 1L) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        warning(
          "SVG export failed for ", filename_stem,
          ": ", conditionMessage(e)
        )
        FALSE
      }
    )

    if (isTRUE(svg_ok)) {
      file.copy(tmp_svg, svg_file, overwrite = TRUE)
    }
    if (file.exists(tmp_svg)) unlink(tmp_svg)
  }

  if (isTRUE(EXPORT_PDF)) {
    tmp_pdf <- tempfile(fileext = ".pdf")

    pdf_ok <- tryCatch(
      {
        grDevices::pdf(
          file = tmp_pdf,
          width = width,
          height = height,
          onefile = TRUE,
          family = "Helvetica",
          paper = "special",
          useDingbats = FALSE,
          bg = "white"
        )
        print(plot_object)
        grDevices::dev.off()
        file.exists(tmp_pdf) && file.info(tmp_pdf)$size > 0
      },
      error = function(e) {
        if (grDevices::dev.cur() > 1L) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        warning(
          "PDF export failed for ", filename_stem,
          ": ", conditionMessage(e),
          ". TIFF, PNG and SVG remain available."
        )
        FALSE
      }
    )

    if (isTRUE(pdf_ok)) {
      file.copy(tmp_pdf, pdf_file, overwrite = TRUE)
    }
    if (file.exists(tmp_pdf)) unlink(tmp_pdf)
  }
}

############################
# 4. Input checks and reading
############################
input_file <- if (
  file.exists(FULL_INPUT_FILE) &&
  file.info(FULL_INPUT_FILE)$size > 0
) {
  FULL_INPUT_FILE
} else if (
  file.exists(FALLBACK_INPUT_FILE) &&
  file.info(FALLBACK_INPUT_FILE)$size > 0
) {
  FALLBACK_INPUT_FILE
} else {
  NA_character_
}

file_check <- data.table(
  candidate = c("full_step5_table", "fallback_manuscript_table"),
  path = c(FULL_INPUT_FILE, FALLBACK_INPUT_FILE),
  exists = file.exists(c(FULL_INPUT_FILE, FALLBACK_INPUT_FILE))
)

file_check[, size_bytes := fifelse(
  exists,
  file.info(path)$size,
  NA_real_
)]

file_check[, selected := path == input_file]

fwrite(
  file_check,
  file.path(OUTDIR, "STEP6_input_file_check.csv")
)

if (is.na(input_file)) {
  print(file_check)
  stop(
    "No usable Step 5 additive/dominance table was found. ",
    "Check STEP6_input_file_check.csv."
  )
}

dt <- fread(input_file)

############################
# 5. Standardize column names across full/fallback inputs
############################
region_col <- find_first_column(
  c("cluster_id", "Region", "region", "top_region_id"),
  names(dt)
)

chr_col <- find_first_column(
  c("chr", "LG", "chromosome"),
  names(dt)
)

trait_col <- find_first_column(
  c("raw_trait", "Trait", "trait", "trait_name"),
  names(dt)
)

class_col <- find_first_column(
  c("trait_class", "Trait_class", "class"),
  names(dt)
)

inheritance_col <- find_first_column(
  c("inheritance_class", "Inheritance_class"),
  names(dt)
)

pve_col <- find_first_column(
  c("PVE_percent", "pve_percent", "PVE"),
  names(dt)
)

lod_col <- find_first_column(
  c("peak_LOD", "Peak_LOD", "lod", "LOD"),
  names(dt)
)

pos_col <- find_first_column(
  c("peak_pos_cm", "Peak_position_cM", "pos_cm", "position_cm"),
  names(dt)
)

# Prefer the directly recalculated standardized homozygote contrast.
effect_col <- find_first_column(
  c(
    "BB_minus_AA_z_recalculated",
    "BB_minus_AA_z",
    "BB_minus_AA_standardized"
  ),
  names(dt)
)

# Fallback: additive effect a is half of BB-AA.
additive_col <- find_first_column(
  c("additive_effect_z", "Additive_effect_a_z"),
  names(dt)
)

column_detection <- data.table(
  required_field = c(
    "region",
    "chromosome",
    "trait",
    "trait_class",
    "inheritance_class",
    "PVE",
    "LOD",
    "position",
    "BB_minus_AA_z",
    "additive_effect_z_fallback"
  ),
  detected_column = c(
    region_col,
    chr_col,
    trait_col,
    class_col,
    inheritance_col,
    pve_col,
    lod_col,
    pos_col,
    effect_col,
    additive_col
  )
)

fwrite(
  column_detection,
  file.path(OUTDIR, "STEP6_detected_columns.csv")
)

essential <- c(region_col, trait_col, class_col, inheritance_col)

if (any(is.na(essential))) {
  stop(
    "Could not detect one or more essential Step 5 columns. ",
    "Check STEP6_detected_columns.csv."
  )
}

if (is.na(effect_col) && is.na(additive_col)) {
  stop(
    "No standardized BB-AA effect or standardized additive effect column ",
    "was detected. Check STEP6_detected_columns.csv."
  )
}

# Canonical working columns.
dt[, cluster_id := trim_char(get(region_col))]
dt[, chr := if (!is.na(chr_col)) trim_char(get(chr_col)) else NA_character_]
dt[, raw_trait := trim_char(get(trait_col))]
dt[, trait_class_original := trim_char(get(class_col))]
dt[, trait_class := mapply(
  normalize_trait_class,
  raw_trait,
  trait_class_original,
  USE.NAMES = FALSE
)]
dt[, inheritance_class := trim_char(get(inheritance_col))]

dt[, PVE_percent := if (!is.na(pve_col)) {
  suppressWarnings(as.numeric(get(pve_col)))
} else {
  NA_real_
}]

dt[, peak_LOD := if (!is.na(lod_col)) {
  suppressWarnings(as.numeric(get(lod_col)))
} else {
  NA_real_
}]

dt[, peak_pos_cm := if (!is.na(pos_col)) {
  suppressWarnings(as.numeric(get(pos_col)))
} else {
  NA_real_
}]

if (!is.na(effect_col)) {
  dt[, BB_minus_AA_z := suppressWarnings(as.numeric(get(effect_col)))]
} else {
  dt[, BB_minus_AA_z := 2 * suppressWarnings(as.numeric(get(additive_col)))]
}

# Keep one row per region-trait. If accidental duplicates exist, retain
# the first metadata record and median finite BB-AA effect.
dt <- dt[
  ,
  .(
    chr = safe_first(chr),
    trait_class_original = safe_first(trait_class_original),
    trait_class = safe_first(trait_class),
    inheritance_class = safe_first(inheritance_class),
    PVE_percent = safe_first(PVE_percent[is.finite(PVE_percent)]),
    peak_LOD = safe_first(peak_LOD[is.finite(peak_LOD)]),
    peak_pos_cm = safe_first(peak_pos_cm[is.finite(peak_pos_cm)]),
    BB_minus_AA_z = safe_median(BB_minus_AA_z)
  ),
  by = .(cluster_id, raw_trait)
]

############################
# 6. Expected-direction annotation
############################
expectation_list <- lapply(
  seq_len(nrow(dt)),
  function(i) {
    default_expected_direction(
      dt$raw_trait[i],
      dt$trait_class[i]
    )
  }
)

dt[, expected_sign := vapply(
  expectation_list,
  function(x) x$expected_sign,
  numeric(1)
)]

dt[, expectation_label := vapply(
  expectation_list,
  function(x) x$expectation_label,
  character(1)
)]

# Apply exact manual overrides.
if (nrow(MANUAL_EXPECTED_DIRECTIONS) > 0L) {
  MANUAL_EXPECTED_DIRECTIONS[, raw_trait := trim_char(raw_trait)]

  for (i in seq_len(nrow(MANUAL_EXPECTED_DIRECTIONS))) {
    trait_i <- MANUAL_EXPECTED_DIRECTIONS$raw_trait[i]

    dt[
      raw_trait == trait_i,
      `:=`(
        expected_sign = MANUAL_EXPECTED_DIRECTIONS$expected_sign[i],
        expectation_label = MANUAL_EXPECTED_DIRECTIONS$expectation_label[i]
      )
    ]
  }
}

expectation_annotation <- unique(
  dt[, .(
    raw_trait,
    trait_class,
    expected_sign,
    expectation_label
  )]
)

setorder(expectation_annotation, trait_class, raw_trait)

fwrite(
  expectation_annotation,
  file.path(OUTDIR, "TableS1_trait_expected_direction_annotation.csv")
)

############################
# 7. Trait-level parental-effect classification
############################
dt[, raw_direction := vapply(
  BB_minus_AA_z,
  classify_raw_direction,
  character(1)
)]

dt[, expectation_aligned_effect_z := fifelse(
  is.finite(expected_sign) & is.finite(BB_minus_AA_z),
  expected_sign * BB_minus_AA_z,
  NA_real_
)]

dt[, expectation_status := mapply(
  classify_expectation_status,
  expectation_aligned_effect_z,
  expected_sign,
  USE.NAMES = FALSE
)]

dt[, inheritance_group := vapply(
  inheritance_class,
  inheritance_group,
  character(1)
)]

dt[, has_parental_dominance := inheritance_class %in% c(
  "TEO dominance",
  "TIC dominance"
)]

dt[, has_any_nonadditive_inheritance := inheritance_class %in% c(
  "TEO dominance",
  "TIC dominance",
  "Overdominance",
  "Underdominance"
)]

dt[, B_parent_interpretation := fifelse(
  raw_direction == "B increases phenotype",
  paste0("TIC-derived BB increases ", trait_class, " phenotype"),
  fifelse(
    raw_direction == "B decreases phenotype",
    paste0("TIC-derived BB decreases ", trait_class, " phenotype"),
    fifelse(
      raw_direction == "Weak / near zero",
      "Weak BB-AA contrast",
      "Effect unavailable"
    )
  )
)]

dt[, trait_class := factor(
  trait_class,
  levels = TRAIT_CLASS_LEVELS
)]

dt[, raw_direction := factor(
  raw_direction,
  levels = RAW_DIRECTION_LEVELS
)]

dt[, expectation_status := factor(
  expectation_status,
  levels = EXPECTATION_STATUS_LEVELS
)]

dt[, inheritance_class := factor(
  inheritance_class,
  levels = INHERITANCE_LEVELS
)]

dt[, chr_num := extract_numeric_component(chr)]
dt[, region_num := extract_numeric_component(cluster_id)]
dt[, region_label := paste0(
  cluster_id,
  fifelse(!is.na(chr) & chr != "", paste0(" (LG", chr, ")"), "")
)]

setorder(
  dt,
  chr_num,
  region_num,
  trait_class,
  raw_trait
)

fwrite(
  dt,
  file.path(OUTDIR, "Table1_trait_level_parental_effect_directions.csv")
)

############################
# 8. Summary by trait class: raw B direction
############################
raw_direction_grid <- CJ(
  trait_class = TRAIT_CLASS_LEVELS,
  raw_direction = RAW_DIRECTION_LEVELS,
  unique = TRUE
)

raw_direction_counts <- dt[
  ,
  .N,
  by = .(
    trait_class = as.character(trait_class),
    raw_direction = as.character(raw_direction)
  )
]

raw_direction_summary <- merge(
  raw_direction_grid,
  raw_direction_counts,
  by = c("trait_class", "raw_direction"),
  all.x = TRUE
)

raw_direction_summary[is.na(N), N := 0L]

raw_totals <- raw_direction_summary[
  ,
  .(n_all_effects = sum(N)),
  by = trait_class
]

raw_direction_summary <- merge(
  raw_direction_summary,
  raw_totals,
  by = "trait_class",
  all.x = TRUE
)

raw_direction_summary[, proportion := fifelse(
  n_all_effects > 0,
  N / n_all_effects,
  NA_real_
)]

fwrite(
  raw_direction_summary,
  file.path(OUTDIR, "TableS2_raw_B_direction_counts_by_trait_class.csv")
)

############################
# 9. Summary by trait class: biological expectation alignment
############################
expectation_grid <- CJ(
  trait_class = TRAIT_CLASS_LEVELS,
  expectation_status = EXPECTATION_STATUS_LEVELS,
  unique = TRUE
)

expectation_counts <- dt[
  ,
  .N,
  by = .(
    trait_class = as.character(trait_class),
    expectation_status = as.character(expectation_status)
  )
]

expectation_summary <- merge(
  expectation_grid,
  expectation_counts,
  by = c("trait_class", "expectation_status"),
  all.x = TRUE
)

expectation_summary[is.na(N), N := 0L]

expectation_totals <- expectation_summary[
  ,
  .(n_all_effects = sum(N)),
  by = trait_class
]

expectation_summary <- merge(
  expectation_summary,
  expectation_totals,
  by = "trait_class",
  all.x = TRUE
)

expectation_summary[, proportion := fifelse(
  n_all_effects > 0,
  N / n_all_effects,
  NA_real_
)]

fwrite(
  expectation_summary,
  file.path(OUTDIR, "TableS3_TIC_expectation_alignment_by_trait_class.csv")
)

############################
# 10. Binomial sign tests by trait class
############################
sign_test_table <- dt[
  expectation_status %in% c(
    "Supports TIC expectation",
    "Opposes TIC expectation"
  ),
  .(
    n_support = sum(
      expectation_status == "Supports TIC expectation"
    ),
    n_oppose = sum(
      expectation_status == "Opposes TIC expectation"
    )
  ),
  by = .(trait_class = as.character(trait_class))
]

if (nrow(sign_test_table) > 0L) {
  sign_test_table[, n_directional := n_support + n_oppose]

  test_results <- lapply(
    seq_len(nrow(sign_test_table)),
    function(i) {
      safe_binomial_test(
        sign_test_table$n_support[i],
        sign_test_table$n_directional[i]
      )
    }
  )

  sign_test_table[, proportion_support := vapply(
    test_results,
    function(x) x["estimate"],
    numeric(1)
  )]

  sign_test_table[, binomial_p := vapply(
    test_results,
    function(x) x["p_value"],
    numeric(1)
  )]

  sign_test_table[, binomial_q_BH := p.adjust(
    binomial_p,
    method = "BH"
  )]
} else {
  sign_test_table <- data.table(
    trait_class = character(),
    n_support = integer(),
    n_oppose = integer(),
    n_directional = integer(),
    proportion_support = numeric(),
    binomial_p = numeric(),
    binomial_q_BH = numeric()
  )
}

fwrite(
  sign_test_table,
  file.path(OUTDIR, "TableS4_TIC_expectation_sign_tests.csv")
)

############################
# 11. Dominance summaries
############################
dominance_summary <- dt[
  ,
  .(
    n_region_trait_effects = .N,
    n_approximately_additive = sum(
      inheritance_class == "Approximately additive",
      na.rm = TRUE
    ),
    n_TEO_dominance = sum(
      inheritance_class == "TEO dominance",
      na.rm = TRUE
    ),
    n_TIC_dominance = sum(
      inheritance_class == "TIC dominance",
      na.rm = TRUE
    ),
    n_overdominance = sum(
      inheritance_class == "Overdominance",
      na.rm = TRUE
    ),
    n_underdominance = sum(
      inheritance_class == "Underdominance",
      na.rm = TRUE
    ),
    n_parental_dominance = sum(
      has_parental_dominance,
      na.rm = TRUE
    ),
    n_any_nonadditive = sum(
      has_any_nonadditive_inheritance,
      na.rm = TRUE
    ),
    n_unique_regions_with_parental_dominance = uniqueN(
      cluster_id[has_parental_dominance]
    ),
    n_unique_regions_with_any_nonadditivity = uniqueN(
      cluster_id[has_any_nonadditive_inheritance]
    )
  ),
  by = .(trait_class = as.character(trait_class))
]

fwrite(
  dominance_summary,
  file.path(OUTDIR, "TableS5_dominance_counts_by_trait_class.csv")
)

inheritance_direction_table <- dt[
  ,
  .N,
  by = .(
    trait_class = as.character(trait_class),
    raw_direction = as.character(raw_direction),
    inheritance_class = as.character(inheritance_class)
  )
]

fwrite(
  inheritance_direction_table,
  file.path(OUTDIR, "TableS6_inheritance_by_parental_direction.csv")
)

############################
# 12. Region-level opposite-effect analysis
############################
region_summary <- dt[
  ,
  {
    n_support <- sum(
      expectation_status == "Supports TIC expectation",
      na.rm = TRUE
    )

    n_oppose <- sum(
      expectation_status == "Opposes TIC expectation",
      na.rm = TRUE
    )

    n_weak <- sum(
      expectation_status == "Weak / near zero",
      na.rm = TRUE
    )

    n_evaluated <- n_support + n_oppose + n_weak

    n_B_increase <- sum(
      raw_direction == "B increases phenotype",
      na.rm = TRUE
    )

    n_B_decrease <- sum(
      raw_direction == "B decreases phenotype",
      na.rm = TRUE
    )

    n_B_weak <- sum(
      raw_direction == "Weak / near zero",
      na.rm = TRUE
    )

    list(
      n_traits = .N,
      trait_classes = safe_paste(as.character(trait_class)),
      traits = safe_paste(raw_trait),
      n_B_increase = n_B_increase,
      n_B_decrease = n_B_decrease,
      n_B_weak = n_B_weak,
      raw_bidirectional_effects = n_B_increase > 0L && n_B_decrease > 0L,
      n_evaluated_expectation = n_evaluated,
      n_support_TIC_expectation = n_support,
      n_oppose_TIC_expectation = n_oppose,
      n_weak_expectation = n_weak,
      proportion_support_among_directional = fifelse(
        n_support + n_oppose > 0L,
        n_support / (n_support + n_oppose),
        NA_real_
      ),
      expectation_antagonism = n_support > 0L && n_oppose > 0L,
      region_expectation_pattern = classify_region_pattern(
        n_support,
        n_oppose,
        n_weak,
        n_evaluated
      ),
      median_BB_minus_AA_z = safe_median(BB_minus_AA_z),
      median_expectation_aligned_effect_z = safe_median(
        expectation_aligned_effect_z
      ),
      n_parental_dominance_effects = sum(
        has_parental_dominance,
        na.rm = TRUE
      ),
      n_nonadditive_effects = sum(
        has_any_nonadditive_inheritance,
        na.rm = TRUE
      ),
      median_PVE_percent = safe_median(PVE_percent),
      maximum_PVE_percent = if (
        any(is.finite(PVE_percent))
      ) {
        max(PVE_percent[is.finite(PVE_percent)])
      } else {
        NA_real_
      }
    )
  },
  by = .(cluster_id, chr, region_label)
]

region_summary[, region_expectation_pattern := factor(
  region_expectation_pattern,
  levels = REGION_PATTERN_LEVELS
)]

region_summary[, chr_num := extract_numeric_component(chr)]
region_summary[, region_num := extract_numeric_component(cluster_id)]

setorder(
  region_summary,
  chr_num,
  region_num
)

fwrite(
  region_summary,
  file.path(OUTDIR, "Table2_region_level_parental_effect_consistency.csv")
)

opposite_effect_regions <- region_summary[
  raw_bidirectional_effects == TRUE |
  expectation_antagonism == TRUE
]

fwrite(
  opposite_effect_regions,
  file.path(OUTDIR, "Table3_regions_with_opposite_effects_among_traits.csv")
)

############################
# 13. Region x trait-class directional atlas
############################
region_class_summary <- dt[
  ,
  .(
    n_effects = .N,
    traits = safe_paste(raw_trait),
    median_BB_minus_AA_z = safe_median(BB_minus_AA_z),
    median_expectation_aligned_effect_z = safe_median(
      expectation_aligned_effect_z
    ),
    n_support = sum(
      expectation_status == "Supports TIC expectation",
      na.rm = TRUE
    ),
    n_oppose = sum(
      expectation_status == "Opposes TIC expectation",
      na.rm = TRUE
    ),
    n_weak = sum(
      expectation_status == "Weak / near zero",
      na.rm = TRUE
    ),
    n_not_evaluated = sum(
      expectation_status == "Not directionally evaluated",
      na.rm = TRUE
    ),
    n_parental_dominance = sum(
      has_parental_dominance,
      na.rm = TRUE
    )
  ),
  by = .(
    cluster_id,
    chr,
    region_label,
    trait_class = as.character(trait_class)
  )
]

region_class_summary[, directional_consistency := fifelse(
  n_support > 0L & n_oppose > 0L,
  "Mixed within class",
  fifelse(
    n_support > 0L,
    "Supports",
    fifelse(
      n_oppose > 0L,
      "Opposes",
      fifelse(
        n_weak > 0L,
        "Weak",
        "Not evaluated"
      )
    )
  )
)]

fwrite(
  region_class_summary,
  file.path(OUTDIR, "TableS7_region_by_trait_class_parental_effects.csv")
)

############################
# 14. Focal-region tables
############################
focal_trait_table <- dt[
  cluster_id %in% FOCAL_REGIONS
]

fwrite(
  focal_trait_table,
  file.path(OUTDIR, "Table4_TOPREGION5_TOPREGION23_parental_directions.csv")
)

focal_region_summary <- region_summary[
  cluster_id %in% FOCAL_REGIONS
]

fwrite(
  focal_region_summary,
  file.path(OUTDIR, "Table5_TOPREGION5_TOPREGION23_region_summary.csv")
)

############################
# 15. Overall headline counts
############################
headline_counts <- data.table(
  statistic = c(
    "Number of region-trait effects",
    "Number where B increases phenotype",
    "Number where B decreases phenotype",
    "Number with weak BB-AA contrast",
    "Number supporting TIC biological expectation",
    "Number opposing TIC biological expectation",
    "Number not directionally evaluated",
    "Number with parental dominance",
    "Number with any nonadditive inheritance",
    "Unique QTL regions",
    "Regions with raw B-increase and B-decrease effects",
    "Regions with both expectation support and opposition"
  ),
  value = c(
    nrow(dt),
    sum(dt$raw_direction == "B increases phenotype", na.rm = TRUE),
    sum(dt$raw_direction == "B decreases phenotype", na.rm = TRUE),
    sum(dt$raw_direction == "Weak / near zero", na.rm = TRUE),
    sum(dt$expectation_status == "Supports TIC expectation", na.rm = TRUE),
    sum(dt$expectation_status == "Opposes TIC expectation", na.rm = TRUE),
    sum(dt$expectation_status == "Not directionally evaluated", na.rm = TRUE),
    sum(dt$has_parental_dominance, na.rm = TRUE),
    sum(dt$has_any_nonadditive_inheritance, na.rm = TRUE),
    uniqueN(dt$cluster_id),
    sum(region_summary$raw_bidirectional_effects, na.rm = TRUE),
    sum(region_summary$expectation_antagonism, na.rm = TRUE)
  )
)

fwrite(
  headline_counts,
  file.path(OUTDIR, "Table6_headline_parental_direction_counts.csv")
)

############################
# 16. Figure 6A: diverging raw-direction counts
############################
fig6a_dt <- raw_direction_summary[
  raw_direction %in% c(
    "B increases phenotype",
    "B decreases phenotype"
  )
]

fig6a_dt[, signed_N := fifelse(
  raw_direction == "B decreases phenotype",
  -N,
  N
)]

fig6a_dt[, trait_class := factor(
  trait_class,
  levels = rev(TRAIT_CLASS_LEVELS)
)]

fig6a_dt[, raw_direction := factor(
  raw_direction,
  levels = RAW_DIRECTION_LEVELS
)]

p_raw_counts <- ggplot(
  fig6a_dt,
  aes(
    x = signed_N,
    y = trait_class,
    fill = raw_direction
  )
) +
  geom_col(
    width = 0.70,
    color = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "grey30"
  ) +
  geom_text(
    aes(
      label = ifelse(N > 0, N, ""),
      hjust = ifelse(signed_N >= 0, -0.15, 1.15)
    ),
    size = 3.2,
    color = "black"
  ) +
  scale_fill_manual(
    values = RAW_DIRECTION_COLORS,
    drop = FALSE
  ) +
  scale_x_continuous(
    labels = abs,
    breaks = pretty_breaks(n = 6),
    expand = expansion(mult = c(0.12, 0.12))
  ) +
  labs(
    x = "Number of QTL-region × trait effects",
    y = NULL,
    fill = NULL,
    title = "Direction of TIC-derived B-allele effects",
    subtitle = paste0(
      "Left: BB decreases the phenotype; right: BB increases the phenotype. ",
      "Effects with |BB-AA| < ", EFFECT_DIRECTION_THRESHOLD_Z,
      " phenotype SD are excluded from the directional bars."
    )
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom"
  )

save_plot_multi(
  p_raw_counts,
  "Figure6A_raw_parental_direction_counts",
  width = 10.5,
  height = 6.8
)

############################
# 17. Figure 6B: expectation-aligned counts
############################
fig6b_dt <- expectation_summary[
  expectation_status %in% c(
    "Supports TIC expectation",
    "Opposes TIC expectation"
  )
]

fig6b_dt[, signed_N := fifelse(
  expectation_status == "Opposes TIC expectation",
  -N,
  N
)]

fig6b_dt[, trait_class := factor(
  trait_class,
  levels = rev(TRAIT_CLASS_LEVELS)
)]

fig6b_dt[, expectation_status := factor(
  expectation_status,
  levels = EXPECTATION_STATUS_LEVELS
)]

p_expect_counts <- ggplot(
  fig6b_dt,
  aes(
    x = signed_N,
    y = trait_class,
    fill = expectation_status
  )
) +
  geom_col(
    width = 0.70,
    color = "white",
    linewidth = 0.25
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.45,
    color = "grey30"
  ) +
  geom_text(
    aes(
      label = ifelse(N > 0, N, ""),
      hjust = ifelse(signed_N >= 0, -0.15, 1.15)
    ),
    size = 3.2,
    color = "black"
  ) +
  scale_fill_manual(
    values = EXPECTATION_COLORS,
    drop = FALSE
  ) +
  scale_x_continuous(
    labels = abs,
    breaks = pretty_breaks(n = 6),
    expand = expansion(mult = c(0.12, 0.12))
  ) +
  labs(
    x = "Number of directionally evaluated effects",
    y = NULL,
    fill = NULL,
    title = "Do TIC alleles follow the predicted defence–fitness direction?",
    subtitle = paste0(
      "Support means: higher chemistry/resistance/fitness or lower herbivory/damage in BB. ",
      "Chemistry ratios and PCs require manual interpretation."
    )
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom"
  )

save_plot_multi(
  p_expect_counts,
  "Figure6B_TIC_expectation_alignment_counts",
  width = 10.5,
  height = 6.8
)

############################
# 18. Figure 6C: region x trait-class expectation atlas
############################
# Select regions with the largest number of directionally evaluated
# effects if there are too many for a readable matrix.
region_rank <- region_summary[
  order(
    -n_evaluated_expectation,
    -n_traits,
    chr_num,
    region_num
  )
]

selected_regions <- head(
  region_rank$region_label,
  MAX_REGION_LABELS_IN_MATRIX
)

matrix_dt <- region_class_summary[
  region_label %in% selected_regions &
  trait_class %in% c(
    "Chemistry",
    "Herbivores",
    "Damage",
    "Resistance",
    "Fitness"
  )
]

# Complete region x class grid so missing cells are visible.
matrix_grid <- CJ(
  region_label = selected_regions,
  trait_class = c(
    "Chemistry",
    "Herbivores",
    "Damage",
    "Resistance",
    "Fitness"
  ),
  unique = TRUE
)

matrix_dt <- merge(
  matrix_grid,
  matrix_dt,
  by = c("region_label", "trait_class"),
  all.x = TRUE
)

matrix_dt[is.na(n_effects), n_effects := 0L]
matrix_dt[is.na(directional_consistency), directional_consistency := "No QTL trait"]

# Preserve biological ordering from region summary.
region_matrix_levels <- rev(
  region_rank[
    region_label %in% selected_regions,
    region_label
  ]
)

matrix_dt[, region_label := factor(
  region_label,
  levels = region_matrix_levels
)]

matrix_dt[, trait_class := factor(
  trait_class,
  levels = c(
    "Chemistry",
    "Herbivores",
    "Damage",
    "Resistance",
    "Fitness"
  )
)]

p_matrix <- ggplot(
  matrix_dt,
  aes(
    x = trait_class,
    y = region_label
  )
) +
  geom_tile(
    aes(fill = median_expectation_aligned_effect_z),
    color = "white",
    linewidth = 0.35,
    na.rm = FALSE
  ) +
  geom_point(
    data = matrix_dt[n_effects > 0],
    aes(size = n_effects),
    shape = 21,
    fill = "white",
    color = "black",
    stroke = 0.35,
    alpha = 0.90
  ) +
  geom_text(
    data = matrix_dt[n_effects > 0],
    aes(label = n_effects),
    size = 2.5,
    color = "black"
  ) +
  scale_fill_gradient2(
    low = "#C51B7D",
    mid = "white",
    high = "#009E73",
    midpoint = 0,
    name = "Expectation-aligned\nBB-AA effect (SD)",
    na.value = "grey93"
  ) +
  scale_size_continuous(
    range = c(3.5, 8.5),
    breaks = pretty_breaks(n = 4),
    name = "No. effects"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Parental-effect direction across QTL regions and phenotype classes",
    subtitle = paste0(
      "Green: TIC effect follows the predicted direction; magenta: TIC effect opposes it. ",
      "Numbers show the count of QTL-associated traits in each cell."
    )
  ) +
  theme_minimal(base_size = 10.5, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      color = "black",
      face = "bold"
    ),
    axis.text.y = element_text(size = 7.6, color = "black"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28")
  )

matrix_height <- max(
  7.5,
  2.8 + 0.30 * length(region_matrix_levels)
)

save_plot_multi(
  p_matrix,
  "Figure6C_region_trait_class_expectation_atlas",
  width = 10.0,
  height = matrix_height
)

############################
# 19. Figure 6D: region-level support versus opposition
############################
region_bar_dt <- copy(region_summary[
  n_evaluated_expectation > 0
])

region_bar_long <- melt(
  region_bar_dt,
  id.vars = c(
    "cluster_id",
    "chr",
    "region_label",
    "region_expectation_pattern",
    "n_evaluated_expectation"
  ),
  measure.vars = c(
    "n_support_TIC_expectation",
    "n_oppose_TIC_expectation",
    "n_weak_expectation"
  ),
  variable.name = "effect_status",
  value.name = "N"
)

region_bar_long[, effect_status := fifelse(
  effect_status == "n_support_TIC_expectation",
  "Supports TIC expectation",
  fifelse(
    effect_status == "n_oppose_TIC_expectation",
    "Opposes TIC expectation",
    "Weak / near zero"
  )
)]

region_bar_long[, effect_status := factor(
  effect_status,
  levels = c(
    "Opposes TIC expectation",
    "Weak / near zero",
    "Supports TIC expectation"
  )
)]

# Order by proportion support, then number of evaluated effects.
region_order <- region_bar_dt[
  order(
    proportion_support_among_directional,
    n_evaluated_expectation,
    na.last = TRUE
  ),
  region_label
]

region_bar_long[, region_label := factor(
  region_label,
  levels = region_order
)]

p_region_balance <- ggplot(
  region_bar_long,
  aes(
    x = N,
    y = region_label,
    fill = effect_status
  )
) +
  geom_col(
    width = 0.72,
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(
    values = EXPECTATION_COLORS,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = pretty_breaks(n = 6),
    expand = expansion(mult = c(0, 0.06))
  ) +
  labs(
    x = "Number of directionally evaluated traits",
    y = NULL,
    fill = NULL,
    title = "QTL regions frequently combine favourable and unfavourable TIC effects",
    subtitle = "Each bar summarizes expectation-aligned effects across all traits mapped to a QTL region"
  ) +
  theme_classic(base_size = 10.5, base_family = "sans") +
  theme(
    axis.text.y = element_text(size = 7.5, color = "black"),
    axis.text.x = element_text(color = "black"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28"),
    legend.position = "bottom"
  )

region_balance_height <- max(
  7,
  2.8 + 0.27 * uniqueN(region_bar_long$region_label)
)

save_plot_multi(
  p_region_balance,
  "Figure6D_region_level_support_opposition_balance",
  width = 10.5,
  height = region_balance_height
)

############################
# 20. Figure 6E: inheritance architecture by trait class
############################
inheritance_plot_dt <- dt[
  ,
  .N,
  by = .(
    trait_class = as.character(trait_class),
    inheritance_group
  )
]

inheritance_group_levels <- c(
  "Additive",
  "Parental dominance",
  "Transgressive heterozygote",
  "Weak contrast",
  "Unclassified"
)

inheritance_group_colors <- c(
  "Additive"                  = "#0072B2",
  "Parental dominance"        = "#009E73",
  "Transgressive heterozygote" = "#CC79A7",
  "Weak contrast"             = "#7F7F7F",
  "Unclassified"              = "#BDBDBD"
)

inheritance_plot_dt[, trait_class := factor(
  trait_class,
  levels = TRAIT_CLASS_LEVELS
)]

inheritance_plot_dt[, inheritance_group := factor(
  inheritance_group,
  levels = inheritance_group_levels
)]

p_dominance <- ggplot(
  inheritance_plot_dt,
  aes(
    x = trait_class,
    y = N,
    fill = inheritance_group
  )
) +
  geom_col(
    width = 0.74,
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(
    values = inheritance_group_colors,
    limits = inheritance_group_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    breaks = pretty_breaks(n = 5),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = NULL,
    y = "Number of QTL-region × trait effects",
    fill = NULL,
    title = "Additive and nonadditive parental effects",
    subtitle = "Parental dominance includes effects classified as TEO dominance or TIC dominance"
  ) +
  theme_classic(base_size = 11, base_family = "sans") +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 9.5, color = "grey28"),
    legend.position = "bottom"
  )

save_plot_multi(
  p_dominance,
  "Figure6E_dominance_summary_by_trait_class",
  width = 10.5,
  height = 6.8
)

############################
# 21. Figure 6F: focal region trait-level effects
############################
focal_plot_dt <- dt[
  cluster_id %in% FOCAL_REGIONS &
  is.finite(BB_minus_AA_z)
]

if (nrow(focal_plot_dt) > 0L) {
  focal_plot_dt[, trait_label := paste0(
    raw_trait,
    " [",
    as.character(trait_class),
    "]"
  )]

  focal_plot_dt[, trait_label := factor(
    trait_label,
    levels = rev(unique(trait_label[order(BB_minus_AA_z)]))
  )]

  p_focal <- ggplot(
    focal_plot_dt,
    aes(
      x = BB_minus_AA_z,
      y = trait_label,
      color = expectation_status,
      shape = inheritance_group
    )
  ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_segment(
      aes(
        x = 0,
        xend = BB_minus_AA_z,
        y = trait_label,
        yend = trait_label
      ),
      linewidth = 0.55,
      alpha = 0.70,
      show.legend = FALSE
    ) +
    geom_point(
      size = 3.4,
      stroke = 0.45
    ) +
    facet_wrap(
      ~ cluster_id,
      scales = "free_y",
      ncol = 2
    ) +
    scale_color_manual(
      values = EXPECTATION_COLORS,
      drop = FALSE
    ) +
    scale_shape_manual(
      values = c(
        "Additive" = 16,
        "Parental dominance" = 17,
        "Transgressive heterozygote" = 18,
        "Weak contrast" = 15,
        "Unclassified" = 4
      ),
      drop = FALSE
    ) +
    labs(
      x = "Standardized BB-AA effect (positive = higher phenotype in TIC BB)",
      y = NULL,
      color = "TIC expectation",
      shape = "Inheritance",
      title = "Contrasting parental-effect profiles of focal QTL regions",
      subtitle = "TOPREGION_5 and TOPREGION_23 are shown trait by trait"
    ) +
    theme_minimal(base_size = 10.5, base_family = "sans") +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.y = element_text(size = 7.4, color = "black"),
      axis.text.x = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 9.5, color = "grey28"),
      legend.position = "bottom"
    )

  focal_height <- max(
    7,
    3.2 + 0.25 * max(
      focal_plot_dt[, .N, by = cluster_id]$N
    )
  )

  save_plot_multi(
    p_focal,
    "Figure6F_TOPREGION5_TOPREGION23_parental_effect_profiles",
    width = 14.0,
    height = focal_height
  )
} else {
  p_focal <- NULL
  warning("No finite focal-region effects were available for Figure 6F.")
}

############################
# 22. Combined main figure
############################
p_main <- (
  p_expect_counts /
  p_matrix
) +
  patchwork::plot_layout(
    heights = c(0.72, 1.45)
  ) +
  patchwork::plot_annotation(
    title = "TIC alleles do not produce a uniformly defensive phenotype",
    subtitle = paste0(
      "Expectation-aligned effects contrast the predicted TIC direction across chemistry, ",
      "herbivory, damage, resistance and fitness"
    ),
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(size = 10, color = "grey28")
    )
  )

save_plot_multi(
  p_main,
  "Figure6_MAIN_parental_effect_direction",
  width = 13.5,
  height = 7.2 + matrix_height
)

############################
# 23. Manuscript-ready compact summary
############################
manuscript_summary <- dt[
  ,
  .(
    n_effects = .N,
    n_B_increases = sum(
      raw_direction == "B increases phenotype",
      na.rm = TRUE
    ),
    n_B_decreases = sum(
      raw_direction == "B decreases phenotype",
      na.rm = TRUE
    ),
    n_weak_BB_AA = sum(
      raw_direction == "Weak / near zero",
      na.rm = TRUE
    ),
    n_supports_TIC_expectation = sum(
      expectation_status == "Supports TIC expectation",
      na.rm = TRUE
    ),
    n_opposes_TIC_expectation = sum(
      expectation_status == "Opposes TIC expectation",
      na.rm = TRUE
    ),
    n_not_evaluated = sum(
      expectation_status == "Not directionally evaluated",
      na.rm = TRUE
    ),
    n_parental_dominance = sum(
      has_parental_dominance,
      na.rm = TRUE
    ),
    n_any_nonadditive = sum(
      has_any_nonadditive_inheritance,
      na.rm = TRUE
    ),
    median_BB_minus_AA_z = safe_median(BB_minus_AA_z),
    median_expectation_aligned_effect_z = safe_median(
      expectation_aligned_effect_z
    )
  ),
  by = .(Trait_class = as.character(trait_class))
]

fwrite(
  manuscript_summary,
  file.path(OUTDIR, "Table7_parental_direction_summary_for_manuscript.csv")
)

############################
# 24. Definitions table
############################
definition_table <- data.table(
  concept = c(
    "B increases phenotype",
    "B decreases phenotype",
    "Weak / near zero",
    "Supports TIC expectation",
    "Opposes TIC expectation",
    "Raw bidirectional region",
    "Expectation-antagonistic region",
    "Parental dominance",
    "Any nonadditive inheritance"
  ),
  operational_definition = c(
    paste0("BB-AA > ", EFFECT_DIRECTION_THRESHOLD_Z, " phenotype SD"),
    paste0("BB-AA < -", EFFECT_DIRECTION_THRESHOLD_Z, " phenotype SD"),
    paste0("|BB-AA| <= ", EFFECT_DIRECTION_THRESHOLD_Z, " phenotype SD"),
    paste0(
      "Effect follows the assigned TIC expectation: higher chemistry/resistance/fitness or lower herbivory/damage"
    ),
    "Effect is opposite to the assigned TIC expectation",
    "Region contains at least one B-increasing and one B-decreasing phenotype effect",
    "Region contains at least one expectation-supporting and one expectation-opposing effect",
    "Inheritance classified as TEO dominance or TIC dominance",
    "Inheritance classified as TEO dominance, TIC dominance, overdominance, or underdominance"
  )
)

fwrite(
  definition_table,
  file.path(OUTDIR, "TableS8_operational_definitions.csv")
)

############################
# 25. Output manifest and session information
############################
output_files <- list.files(
  OUTDIR,
  full.names = TRUE
)

manifest <- data.table(
  file = basename(output_files),
  path = output_files,
  size_bytes = file.info(output_files)$size
)

fwrite(
  manifest,
  file.path(OUTDIR, "STEP6_output_manifest.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(OUTDIR, "STEP6_sessionInfo.txt")
)

cat("\n############################################################\n")
cat("STEP 6 PARENTAL EFFECT DIRECTION FINISHED\n")
cat("############################################################\n")
cat("Output folder:\n", OUTDIR, "\n\n")
cat("FIRST FILE TO INSPECT:\n")
cat("  TableS1_trait_expected_direction_annotation.csv\n")
cat("This is essential for chemistry PCs and ratios.\n\n")
cat("Headline counts:\n")
print(headline_counts)
cat("\nMain tables:\n")
cat("  Table1_trait_level_parental_effect_directions.csv\n")
cat("  Table2_region_level_parental_effect_consistency.csv\n")
cat("  Table3_regions_with_opposite_effects_among_traits.csv\n")
cat("  Table6_headline_parental_direction_counts.csv\n")
cat("  Table7_parental_direction_summary_for_manuscript.csv\n\n")
cat("Main figures:\n")
cat("  Figure6A_raw_parental_direction_counts.*\n")
cat("  Figure6B_TIC_expectation_alignment_counts.*\n")
cat("  Figure6C_region_trait_class_expectation_atlas.*\n")
cat("  Figure6D_region_level_support_opposition_balance.*\n")
cat("  Figure6E_dominance_summary_by_trait_class.*\n")
cat("  Figure6F_TOPREGION5_TOPREGION23_parental_effect_profiles.*\n")
cat("  Figure6_MAIN_parental_effect_direction.*\n")
cat("############################################################\n")
