############################################################
# STEP 6 WITH GENOTYPE SIGNIFICANCE TESTS
#
# For every TOPREGION x phenotype combination, this script:
#   1. Fits one model per phenotype:
#        - one-way ANOVA for transformed continuous outcomes
#        - binomial logistic regression for true 0/1 outcomes
#   2. Runs all AA/AB/BB pairwise comparisons with Tukey adjustment
#   3. Converts adjusted P-values into compact letters
#   4. Adds the omnibus ANOVA P-value and Tukey letters to plots
#   5. Exports complete omnibus, pairwise, and letter tables
#
# IMPORTANT:
# "phenotype" is assumed to be the analysis-scale phenotype
# produced in earlier steps (e.g. log1p- or logit-transformed).
# "phenotype_z" is its standardized version. For continuous traits,
# ANOVA F-tests and pairwise P-values are invariant to this linear
# standardization, so tests are run once on "phenotype" and used
# on both plot types. Outcomes containing only 0 and 1 are analyzed
# with a binomial GLM and likelihood-ratio omnibus test.
#
# Inputs:
#   Step 3: STEP3_module_genotype_phenotype_LONG.csv
#   Step 4: STEP4_module_trait_effect_size_summary.csv
#           STEP4_genotype_group_means_LONG.csv
############################################################

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "emmeans",
  "multcompView"
)
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(data.table)
library(ggplot2)

############################################################
# 1. User settings and paths
############################################################

ALPHA <- 0.05

# AUTO: use a binomial GLM when all observed values are 0/1;
# otherwise use one-way ANOVA.
# ANOVA_ONLY: force one-way ANOVA for every phenotype.
ANALYSIS_MODE <- "AUTO"

if (!ANALYSIS_MODE %in% c("AUTO", "ANOVA_ONLY")) {
  stop("ANALYSIS_MODE must be 'AUTO' or 'ANOVA_ONLY'.")
}

ROOT_DIR <- getwd()

STEP3_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP3_module_genotypes"
)

STEP4_DIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP4_effect_sizes"
)

# A new output directory is used so the original Step 6 results
# are not overwritten.
OUTDIR <- file.path(
  ROOT_DIR,
  "Module_effect_analysis_STEP6_ANOVA_Tukey"
)

DIR_Z <- file.path(
  OUTDIR,
  "01_boxplots_z_phenotypes_with_letters"
)

DIR_ANALYSIS_SCALE <- file.path(
  OUTDIR,
  "02_boxplots_analysis_scale_phenotypes_with_letters"
)

DIR_MEAN <- file.path(
  OUTDIR,
  "03_genotype_mean_profiles_with_letters"
)

DIR_STATS <- file.path(
  OUTDIR,
  "04_ANOVA_and_Tukey_tables"
)

for (d in c(OUTDIR, DIR_Z, DIR_ANALYSIS_SCALE, DIR_MEAN, DIR_STATS)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

EFFECT_FILE <- file.path(
  STEP4_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

GROUP_MEANS_FILE <- file.path(
  STEP4_DIR,
  "STEP4_genotype_group_means_LONG.csv"
)

############################################################
# 2. Helper functions
############################################################

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

safe_round <- function(x, digits = 2) {
  ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f"), x))
}

format_p <- function(p) {
  ans <- rep("NA", length(p))
  ok <- is.finite(p)
  ans[ok & p < 0.001] <- "<0.001"
  ans[ok & p >= 0.001] <- formatC(
    p[ok & p >= 0.001],
    format = "f",
    digits = 3
  )
  ans
}

significance_code <- function(p) {
  fifelse(
    is.na(p), "NA",
    fifelse(
      p < 0.001, "***",
      fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "ns"))
    )
  )
}

safe_shapiro_p <- function(residual_values) {
  residual_values <- residual_values[is.finite(residual_values)]
  if (
    length(residual_values) < 3 ||
      length(residual_values) > 5000 ||
      length(unique(residual_values)) < 2
  ) {
    return(NA_real_)
  }
  tryCatch(
    shapiro.test(residual_values)$p.value,
    error = function(e) NA_real_
  )
}

# Brown-Forsythe test: an ANOVA on absolute deviations from
# the genotype-specific median. This is exported as a diagnostic;
# it is not used to select a different test automatically.
safe_brown_forsythe_p <- function(y, g) {
  keep <- is.finite(y) & !is.na(g)
  y <- y[keep]
  g <- droplevels(factor(g[keep]))

  if (length(y) < 3 || nlevels(g) < 2) {
    return(NA_real_)
  }

  deviations <- abs(y - ave(y, g, FUN = median))

  tryCatch(
    {
      fit <- aov(deviations ~ g)
      as.numeric(summary(fit)[[1]][["Pr(>F)"]][1])
    },
    error = function(e) NA_real_
  )
}

############################################################
# 3. File and column checks
############################################################

needed <- c(LONG_FILE, EFFECT_FILE, GROUP_MEANS_FILE)

file_check <- data.table(
  file = needed,
  exists = file.exists(needed),
  size_bytes = ifelse(
    file.exists(needed),
    file.info(needed)$size,
    NA_real_
  )
)

file_check[, status := fifelse(
  exists & size_bytes > 0,
  "OK",
  fifelse(exists & size_bytes == 0, "EMPTY", "MISSING")
)]

fwrite(file_check, file.path(OUTDIR, "STEP6_file_check.csv"))

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop(
    "Some Step 6 input files are missing or empty. ",
    "Check STEP6_file_check.csv"
  )
}

############################################################
# 4. Read and clean inputs
############################################################

dt <- fread(LONG_FILE)
effects <- fread(EFFECT_FILE)
group_means <- fread(GROUP_MEANS_FILE)

required_long_columns <- c(
  "cluster_id", "chr", "raw_trait", "trait_class",
  "module_type", "module_genotype", "phenotype",
  "phenotype_z", "region_start_cm", "region_end_cm"
)

required_effect_columns <- c(
  "cluster_id", "raw_trait", "trait_class",
  "BB_minus_AA_z", "direction_BB_vs_AA",
  "genotype_pattern_z"
)

required_mean_columns <- c(
  "cluster_id", "chr", "raw_trait", "trait_class",
  "module_type", "module_genotype", "mean_z", "se_z",
  "mean_raw", "se_raw", "region_start_cm", "region_end_cm"
)

missing_long <- setdiff(required_long_columns, names(dt))
missing_effect <- setdiff(required_effect_columns, names(effects))
missing_mean <- setdiff(required_mean_columns, names(group_means))

if (length(missing_long) > 0) {
  stop("Missing columns in Step 3 LONG file: ",
       paste(missing_long, collapse = ", "))
}
if (length(missing_effect) > 0) {
  stop("Missing columns in Step 4 effect file: ",
       paste(missing_effect, collapse = ", "))
}
if (length(missing_mean) > 0) {
  stop("Missing columns in Step 4 group-means file: ",
       paste(missing_mean, collapse = ", "))
}

dt[, cluster_id := as.character(cluster_id)]
dt[, chr := as.character(chr)]
dt[, raw_trait := as.character(raw_trait)]
dt[, trait_class := as.character(trait_class)]
dt[, module_type := as.character(module_type)]
dt[, module_genotype := as.character(module_genotype)]
dt[, phenotype := as.numeric(phenotype)]
dt[, phenotype_z := as.numeric(phenotype_z)]
dt[, region_start_cm := as.numeric(region_start_cm)]
dt[, region_end_cm := as.numeric(region_end_cm)]

dt <- dt[module_genotype %in% c("AA", "AB", "BB")]
dt[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]

effects[, cluster_id := as.character(cluster_id)]
effects[, raw_trait := as.character(raw_trait)]
effects[, BB_minus_AA_z := as.numeric(BB_minus_AA_z)]
effects[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]

group_means[, cluster_id := as.character(cluster_id)]
group_means[, raw_trait := as.character(raw_trait)]
group_means[, trait_class := as.character(trait_class)]
group_means[, module_genotype := as.character(module_genotype)]
group_means[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]
group_means[, mean_z := as.numeric(mean_z)]
group_means[, se_z := as.numeric(se_z)]
group_means[, mean_raw := as.numeric(mean_raw)]
group_means[, se_raw := as.numeric(se_raw)]

############################################################
# 5. Run one-way ANOVA and Tukey HSD for every phenotype
############################################################

run_one_genotype_test <- function(sub, module_id, trait_name, trait_class_name) {

  sub <- copy(sub[
    !is.na(module_genotype) &
      is.finite(phenotype)
  ])

  sub[, module_genotype := droplevels(module_genotype)]

  observed_genotypes <- levels(sub$module_genotype)
  genotype_counts <- table(sub$module_genotype)
  unique_y <- sort(unique(sub$phenotype))

  is_binary <- (
    ANALYSIS_MODE == "AUTO" &&
      length(unique_y) == 2 &&
      all(unique_y %in% c(0, 1))
  )

  model_type <- ifelse(
    is_binary,
    "binomial_logistic_regression",
    "one_way_ANOVA"
  )

  model_label <- ifelse(
    is_binary,
    "logistic LRT",
    "ANOVA"
  )

  n_for <- function(g) {
    if (g %in% names(genotype_counts)) {
      as.integer(genotype_counts[[g]])
    } else {
      0L
    }
  }

  empty_summary <- data.table(
    cluster_id = module_id,
    raw_trait = trait_name,
    trait_class = trait_class_name,
    response_tested = "phenotype",
    model_type = model_type,
    model_label = model_label,
    n_total = nrow(sub),
    n_AA = n_for("AA"),
    n_AB = n_for("AB"),
    n_BB = n_for("BB"),
    n_genotypes_observed = length(observed_genotypes),
    min_n_per_observed_genotype = ifelse(
      length(genotype_counts) > 0,
      min(genotype_counts),
      NA_integer_
    ),
    statistic_name = ifelse(is_binary, "likelihood_ratio_chisq", "F"),
    statistic = NA_real_,
    df_genotype = NA_real_,
    df_residual = NA_real_,
    omnibus_p = NA_real_,
    effect_size_name = ifelse(
      is_binary,
      "deviance_explained",
      "eta_squared"
    ),
    effect_size = NA_real_,
    residual_shapiro_p = NA_real_,
    brown_forsythe_p = NA_real_,
    status = "not_tested",
    note = NA_character_
  )

  empty_pairwise <- data.table(
    cluster_id = character(),
    raw_trait = character(),
    trait_class = character(),
    model_type = character(),
    contrast = character(),
    group1 = character(),
    group2 = character(),
    estimate_scale = character(),
    estimate = numeric(),
    SE = numeric(),
    df = numeric(),
    conf_low = numeric(),
    conf_high = numeric(),
    test_statistic = numeric(),
    p_adjusted_tukey = numeric(),
    significant_at_alpha = logical()
  )

  observed_letters <- data.table(
    cluster_id = module_id,
    raw_trait = trait_name,
    trait_class = trait_class_name,
    model_type = model_type,
    module_genotype = factor(
      observed_genotypes,
      levels = c("AA", "AB", "BB")
    ),
    tukey_letter = NA_character_
  )

  if (nrow(sub) < 3 || length(observed_genotypes) < 2) {
    empty_summary[, note :=
      "Fewer than two observed genotype groups or fewer than three observations"]
    return(list(
      summary = empty_summary,
      pairwise = empty_pairwise,
      letters = observed_letters
    ))
  }

  fit <- tryCatch(
    {
      if (is_binary) {
        glm(
          phenotype ~ module_genotype,
          data = sub,
          family = binomial()
        )
      } else {
        lm(phenotype ~ module_genotype, data = sub)
      }
    },
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    empty_summary[, status := "model_error"]
    empty_summary[, note := conditionMessage(fit)]
    return(list(
      summary = empty_summary,
      pairwise = empty_pairwise,
      letters = observed_letters
    ))
  }

  if (is_binary) {
    null_fit <- glm(phenotype ~ 1, data = sub, family = binomial())
    omnibus_tab <- anova(null_fit, fit, test = "Chisq")

    statistic <- as.numeric(omnibus_tab[["Deviance"]][2])
    df_genotype <- as.numeric(omnibus_tab[["Df"]][2])
    df_residual <- as.numeric(df.residual(fit))
    omnibus_p <- as.numeric(omnibus_tab[["Pr(>Chi)"]][2])

    effect_size <- ifelse(
      is.finite(fit$null.deviance) && fit$null.deviance > 0,
      (fit$null.deviance - fit$deviance) / fit$null.deviance,
      NA_real_
    )

    residual_shapiro_p <- NA_real_
    brown_forsythe_p <- NA_real_
  } else {
    omnibus_tab <- anova(fit)

    statistic <- as.numeric(omnibus_tab[["F value"]][1])
    df_genotype <- as.numeric(omnibus_tab[["Df"]][1])
    df_residual <- as.numeric(omnibus_tab[["Df"]][2])
    omnibus_p <- as.numeric(omnibus_tab[["Pr(>F)"]][1])

    ss_genotype <- as.numeric(omnibus_tab[["Sum Sq"]][1])
    ss_residual <- as.numeric(omnibus_tab[["Sum Sq"]][2])
    effect_size <- ss_genotype / (ss_genotype + ss_residual)

    residual_shapiro_p <- safe_shapiro_p(residuals(fit))
    brown_forsythe_p <- safe_brown_forsythe_p(
      sub$phenotype,
      sub$module_genotype
    )
  }

  empty_summary[, `:=`(
    statistic = statistic,
    df_genotype = df_genotype,
    df_residual = df_residual,
    omnibus_p = omnibus_p,
    effect_size = effect_size,
    residual_shapiro_p = residual_shapiro_p,
    brown_forsythe_p = brown_forsythe_p,
    status = "OK",
    note = ifelse(
      min(genotype_counts) < 2,
      "At least one observed genotype has n < 2; interpret cautiously",
      NA_character_
    )
  )]

  pairwise_result <- tryCatch(
    {
      emmeans_grid <- emmeans::emmeans(
        fit,
        specs = ~ module_genotype
      )

      as.data.table(
        summary(
          emmeans::contrast(
            emmeans_grid,
            method = "pairwise",
            adjust = "tukey"
          ),
          infer = c(TRUE, TRUE),
          level = 1 - ALPHA,
          type = "link"
        )
      )
    },
    error = function(e) e
  )

  if (inherits(pairwise_result, "error")) {
    empty_summary[, status := paste0(model_label, "_OK_pairwise_error")]
    empty_summary[, note := conditionMessage(pairwise_result)]
    return(list(
      summary = empty_summary,
      pairwise = empty_pairwise,
      letters = observed_letters
    ))
  }

  pairwise <- pairwise_result

  lower_name <- intersect(
    c("lower.CL", "asymp.LCL"),
    names(pairwise)
  )[1]
  upper_name <- intersect(
    c("upper.CL", "asymp.UCL"),
    names(pairwise)
  )[1]
  statistic_col <- intersect(
    c("t.ratio", "z.ratio"),
    names(pairwise)
  )[1]

  pairwise[, contrast_clean := gsub(" ", "", contrast)]
  pairwise[, c("group1", "group2") :=
    tstrsplit(contrast_clean, "-", fixed = TRUE)]

  pairwise[, `:=`(
    cluster_id = module_id,
    raw_trait = trait_name,
    trait_class = trait_class_name,
    model_type = model_type,
    estimate_scale = ifelse(
      is_binary,
      "log_odds_difference",
      "analysis_scale_mean_difference"
    ),
    conf_low = get(lower_name),
    conf_high = get(upper_name),
    test_statistic = get(statistic_col),
    p_adjusted_tukey = p.value,
    significant_at_alpha = is.finite(p.value) & p.value < ALPHA
  )]

  pairwise <- pairwise[
    ,
    .(
      cluster_id,
      raw_trait,
      trait_class,
      model_type,
      contrast = contrast_clean,
      group1,
      group2,
      estimate_scale,
      estimate,
      SE,
      df,
      conf_low,
      conf_high,
      test_statistic,
      p_adjusted_tukey,
      significant_at_alpha
    )
  ]

  p_for_letters <- pairwise$p_adjusted_tukey
  names(p_for_letters) <- pairwise$contrast

  if (length(p_for_letters) > 0 && all(is.finite(p_for_letters))) {
    letter_vector <- multcompView::multcompLetters(
      p_for_letters,
      threshold = ALPHA
    )$Letters

    observed_letters[, tukey_letter :=
      unname(letter_vector[as.character(module_genotype)])]
  } else {
    empty_summary[, status := paste0(
      model_label,
      "_OK_pairwise_P_not_estimable"
    )]
  }

  list(
    summary = empty_summary,
    pairwise = pairwise,
    letters = observed_letters
  )
}

analysis_keys <- unique(
  dt[
    ,
    .(
      cluster_id,
      raw_trait,
      trait_class
    )
  ]
)

setorder(analysis_keys, cluster_id, trait_class, raw_trait)

anova_results <- data.table()
tukey_results <- data.table()
genotype_letters <- data.table()

for (i in seq_len(nrow(analysis_keys))) {

  current_module <- analysis_keys$cluster_id[i]
  current_trait <- analysis_keys$raw_trait[i]
  current_class <- analysis_keys$trait_class[i]

  test_sub <- dt[
    cluster_id == current_module &
      raw_trait == current_trait
  ]

  test_result <- run_one_genotype_test(
    sub = test_sub,
    module_id = current_module,
    trait_name = current_trait,
    trait_class_name = current_class
  )

  anova_results <- rbind(
    anova_results,
    test_result$summary,
    fill = TRUE
  )

  tukey_results <- rbind(
    tukey_results,
    test_result$pairwise,
    fill = TRUE
  )

  genotype_letters <- rbind(
    genotype_letters,
    test_result$letters,
    fill = TRUE
  )
}

anova_results[, omnibus_significance := significance_code(omnibus_p)]
tukey_results[, alpha := ALPHA]
genotype_letters[, alpha := ALPHA]

fwrite(
  anova_results,
  file.path(
    DIR_STATS,
    "STEP6_omnibus_model_tests_by_module_and_phenotype.csv"
  )
)

fwrite(
  tukey_results,
  file.path(
    DIR_STATS,
    "STEP6_Tukey_adjusted_pairwise_by_module_and_phenotype.csv"
  )
)

fwrite(
  genotype_letters,
  file.path(
    DIR_STATS,
    "STEP6_Tukey_letters_by_module_phenotype_genotype.csv"
  )
)

############################################################
# 6. Merge effect and statistical labels
############################################################

effect_labels <- effects[
  ,
  .(
    cluster_id,
    raw_trait,
    BB_minus_AA_z,
    direction_BB_vs_AA,
    genotype_pattern_z
  )
]

test_labels <- anova_results[
  ,
  .(
    cluster_id,
    raw_trait,
    model_label,
    omnibus_p,
    omnibus_significance
  )
]

dt <- merge(
  dt,
  effect_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

dt <- merge(
  dt,
  test_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

group_means <- merge(
  group_means,
  effect_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

group_means <- merge(
  group_means,
  test_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

make_panel_label <- function(
  raw_trait,
  trait_class,
  effect,
  test_name,
  p_value
) {
  paste0(
    raw_trait,
    "\n",
    trait_class,
    " | BB-AA z = ",
    safe_round(effect, 2),
    " | ",
    test_name,
    " P ",
    format_p(p_value)
  )
}

dt[, trait_panel_label := make_panel_label(
  raw_trait,
  trait_class,
  BB_minus_AA_z,
  model_label,
  omnibus_p
)]

group_means[, trait_panel_label := make_panel_label(
  raw_trait,
  trait_class,
  BB_minus_AA_z,
  model_label,
  omnibus_p
)]

############################################################
# 7. Colors and module order
############################################################

geno_fill <- c(
  "AA" = "#2166AC",
  "AB" = "#F4A582",
  "BB" = "#B2182B"
)

geno_color <- c(
  "AA" = "#2166AC",
  "AB" = "#D6604D",
  "BB" = "#B2182B"
)

module_order <- unique(
  dt[
    ,
    .(
      cluster_id,
      chr,
      chr_num = suppressWarnings(as.numeric(chr)),
      region_start_cm,
      region_end_cm,
      module_type
    )
  ]
)

setorder(module_order, chr_num, region_start_cm, region_end_cm)

fwrite(
  module_order,
  file.path(OUTDIR, "STEP6_modules_to_plot.csv")
)

############################################################
# 8. Plot-data helpers
############################################################

order_module_traits <- function(sub, module_id) {

  preferred_order <- effects[
    cluster_id == module_id
  ][
    order(trait_class, -abs_BB_minus_AA_z),
    unique(raw_trait)
  ]

  c(
    preferred_order,
    setdiff(unique(sub$raw_trait), preferred_order)
  )
}

apply_panel_order <- function(sub, module_id) {

  trait_order <- order_module_traits(sub, module_id)

  label_key <- unique(
    sub[
      ,
      .(
        raw_trait,
        trait_panel_label
      )
    ]
  )

  label_key[, raw_trait := factor(
    raw_trait,
    levels = trait_order
  )]

  setorder(label_key, raw_trait)

  sub[, trait_panel_label := factor(
    trait_panel_label,
    levels = label_key$trait_panel_label
  )]

  sub
}

make_boxplot_annotations <- function(sub, yvar) {

  positions <- sub[
    ,
    .(
      genotype_max = max(get(yvar), na.rm = TRUE),
      panel_min = min(get(yvar), na.rm = TRUE),
      panel_max = max(get(yvar), na.rm = TRUE)
    ),
    by = .(
      cluster_id,
      raw_trait,
      trait_panel_label,
      module_genotype
    )
  ]

  panel_ranges <- sub[
    ,
    .(
      panel_min_all = min(get(yvar), na.rm = TRUE),
      panel_max_all = max(get(yvar), na.rm = TRUE)
    ),
    by = .(
      cluster_id,
      raw_trait
    )
  ]

  positions <- merge(
    positions,
    panel_ranges,
    by = c("cluster_id", "raw_trait"),
    all.x = TRUE
  )

  positions <- merge(
    positions,
    genotype_letters[
      ,
      .(
        cluster_id,
        raw_trait,
        module_genotype,
        tukey_letter
      )
    ],
    by = c("cluster_id", "raw_trait", "module_genotype"),
    all.x = TRUE
  )

  positions[, panel_span := panel_max_all - panel_min_all]
  positions[
    !is.finite(panel_span) | panel_span <= 0,
    panel_span := pmax(abs(panel_max_all), 1)
  ]

  positions[, label_y := genotype_max + 0.08 * panel_span]
  positions[!is.na(tukey_letter) & nzchar(tukey_letter)]
}

make_mean_annotations <- function(sub) {

  annotations <- merge(
    sub,
    genotype_letters[
      ,
      .(
        cluster_id,
        raw_trait,
        module_genotype,
        tukey_letter
      )
    ],
    by = c("cluster_id", "raw_trait", "module_genotype"),
    all.x = TRUE
  )

  panel_ranges <- sub[
    ,
    .(
      panel_min = min(mean_z - se_z, na.rm = TRUE),
      panel_max = max(mean_z + se_z, na.rm = TRUE)
    ),
    by = .(
      cluster_id,
      raw_trait
    )
  ]

  annotations <- merge(
    annotations,
    panel_ranges,
    by = c("cluster_id", "raw_trait"),
    all.x = TRUE
  )

  annotations[, panel_span := panel_max - panel_min]
  annotations[
    !is.finite(panel_span) | panel_span <= 0,
    panel_span := pmax(abs(panel_max), 1)
  ]

  annotations[, label_y :=
    mean_z + fifelse(is.finite(se_z), se_z, 0) +
      0.08 * panel_span]

  annotations[!is.na(tukey_letter) & nzchar(tukey_letter)]
}

############################################################
# 9. Plot function: phenotype vs genotype
############################################################

plot_module_boxplot <- function(
  module_id,
  yvar = "phenotype_z",
  outdir = NULL,
  ylab,
  suffix,
  save_files = TRUE
) {

  sub <- copy(
    dt[
      cluster_id == module_id &
        !is.na(module_genotype) &
        is.finite(get(yvar))
    ]
  )

  if (nrow(sub) == 0) {
    warning("No data for module: ", module_id, " yvar: ", yvar)
    return(NULL)
  }

  sub <- apply_panel_order(sub, module_id)
  annotation_data <- make_boxplot_annotations(sub, yvar)

  # Preserve the same facet order in the annotation table.
  annotation_data[, trait_panel_label := factor(
    trait_panel_label,
    levels = levels(sub$trait_panel_label)
  )]

  module_info <- unique(
    sub[
      ,
      .(
        cluster_id,
        chr,
        region_start_cm,
        region_end_cm,
        module_type
      )
    ]
  )[1]

  title_txt <- paste0(
    module_id,
    " | Chr ",
    module_info$chr,
    ": ",
    round(module_info$region_start_cm, 1),
    "-",
    round(module_info$region_end_cm, 1),
    " cM"
  )

  subtitle_txt <- paste0(
    "ANOVA for continuous traits; logistic LRT for 0/1 traits; ",
    "letters use Tukey-adjusted comparisons ",
    "at alpha = ",
    ALPHA,
    " | module type: ",
    module_info$module_type
  )

  n_traits <- uniqueN(sub$raw_trait)
  ncol_facets <- ifelse(n_traits <= 4, 2, 3)
  fig_width <- ifelse(ncol_facets == 2, 10.5, 14)
  fig_height <- max(5.5, 2.9 * ceiling(n_traits / ncol_facets))

  p <- ggplot(
    sub,
    aes(
      x = module_genotype,
      y = .data[[yvar]],
      fill = module_genotype
    )
  ) +
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0.62,
      width = 0.68,
      color = "grey25"
    ) +
    geom_jitter(
      aes(color = module_genotype),
      width = 0.13,
      height = 0,
      size = 1.5,
      alpha = 0.55,
      show.legend = FALSE
    ) +
    stat_summary(
      fun = mean,
      geom = "point",
      shape = 23,
      size = 3.0,
      fill = "white",
      color = "black"
    ) +
    geom_text(
      data = annotation_data,
      aes(
        x = module_genotype,
        y = label_y,
        label = tukey_letter
      ),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 4.2,
      vjust = 0
    ) +
    facet_wrap(
      ~ trait_panel_label,
      scales = ifelse(yvar == "phenotype_z", "fixed", "free_y"),
      ncol = ncol_facets
    ) +
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    scale_color_manual(values = geno_color, drop = FALSE) +
    scale_y_continuous(
      expand = expansion(mult = c(0.06, 0.18))
    ) +
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = "Inferred module genotype",
      y = ylab,
      fill = "Genotype",
      caption = paste0(
        "Groups sharing a letter are not significantly different ",
        "in Tukey-adjusted pairwise comparisons (family-wise alpha = ",
        ALPHA,
        ")."
      )
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(size = 8, hjust = 0),
      strip.text = element_text(face = "bold", size = 9),
      axis.text.x = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(
        color = "grey90",
        linewidth = 0.25
      ),
      panel.grid.minor.y = element_blank(),
      plot.margin = margin(8, 12, 8, 8)
    )

  if (isTRUE(save_files)) {
    outprefix <- paste0(
      "STEP6_",
      safe_filename(module_id),
      "_",
      suffix,
      "_phenotype_vs_module_genotype_ANOVA_Tukey"
    )

    ggsave(
      filename = file.path(outdir, paste0(outprefix, ".pdf")),
      plot = p,
      width = fig_width,
      height = fig_height,
      limitsize = FALSE
    )

    ggsave(
      filename = file.path(outdir, paste0(outprefix, ".png")),
      plot = p,
      width = fig_width,
      height = fig_height,
      dpi = 400,
      limitsize = FALSE
    )
  }

  p
}

############################################################
# 10. Plot function: genotype mean profiles
############################################################

plot_module_mean_profile <- function(module_id) {

  sub <- copy(
    group_means[
      cluster_id == module_id &
        is.finite(mean_z)
    ]
  )

  if (nrow(sub) == 0) {
    warning("No group mean data for module: ", module_id)
    return(NULL)
  }

  sub <- apply_panel_order(sub, module_id)
  annotation_data <- make_mean_annotations(sub)

  annotation_data[, trait_panel_label := factor(
    trait_panel_label,
    levels = levels(sub$trait_panel_label)
  )]

  module_info <- unique(
    sub[
      ,
      .(
        cluster_id,
        chr,
        region_start_cm,
        region_end_cm,
        module_type
      )
    ]
  )[1]

  title_txt <- paste0(
    module_id,
    " | Chr ",
    module_info$chr,
    ": ",
    round(module_info$region_start_cm, 1),
    "-",
    round(module_info$region_end_cm, 1),
    " cM"
  )

  n_traits <- uniqueN(sub$raw_trait)
  ncol_facets <- ifelse(n_traits <= 4, 2, 3)
  fig_width <- ifelse(ncol_facets == 2, 10.5, 14)
  fig_height <- max(5.5, 2.9 * ceiling(n_traits / ncol_facets))

  p <- ggplot(
    sub,
    aes(
      x = module_genotype,
      y = mean_z,
      group = 1
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey60",
      linewidth = 0.35
    ) +
    geom_line(
      color = "grey30",
      linewidth = 0.55
    ) +
    geom_errorbar(
      aes(
        ymin = mean_z - se_z,
        ymax = mean_z + se_z
      ),
      width = 0.13,
      color = "grey30",
      linewidth = 0.45
    ) +
    geom_point(
      aes(fill = module_genotype),
      shape = 21,
      size = 3.2,
      color = "black"
    ) +
    geom_text(
      data = annotation_data,
      aes(
        x = module_genotype,
        y = label_y,
        label = tukey_letter
      ),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 4.2,
      vjust = 0
    ) +
    facet_wrap(
      ~ trait_panel_label,
      scales = "fixed",
      ncol = ncol_facets
    ) +
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    scale_y_continuous(
      expand = expansion(mult = c(0.06, 0.18))
    ) +
    labs(
      title = paste0("Genotype mean profiles: ", title_txt),
      subtitle = paste0(
        "Points are means; bars are SE; letters are Tukey-adjusted ",
        "groups at alpha = ",
        ALPHA
      ),
      x = "Inferred module genotype",
      y = "Mean phenotype z-score",
      fill = "Genotype",
      caption = paste0(
        "Groups sharing a letter are not significantly different ",
        "in Tukey-adjusted pairwise comparisons (family-wise alpha = ",
        ALPHA,
        ")."
      )
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      plot.caption = element_text(size = 8, hjust = 0),
      strip.text = element_text(face = "bold", size = 9),
      axis.text.x = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(
        color = "grey90",
        linewidth = 0.25
      ),
      panel.grid.minor.y = element_blank(),
      plot.margin = margin(8, 12, 8, 8)
    )

  outprefix <- paste0(
    "STEP6_",
    safe_filename(module_id),
    "_genotype_mean_profile_z_ANOVA_Tukey"
  )

  ggsave(
    filename = file.path(DIR_MEAN, paste0(outprefix, ".pdf")),
    plot = p,
    width = fig_width,
    height = fig_height,
    limitsize = FALSE
  )

  ggsave(
    filename = file.path(DIR_MEAN, paste0(outprefix, ".png")),
    plot = p,
    width = fig_width,
    height = fig_height,
    dpi = 400,
    limitsize = FALSE
  )

  p
}

############################################################
# 11. Make plots for every module
############################################################

plot_summary <- data.table()

for (module_id in module_order$cluster_id) {

  cat("\nPlotting module:", module_id, "\n")

  pz <- plot_module_boxplot(
    module_id = module_id,
    yvar = "phenotype_z",
    outdir = DIR_Z,
    ylab = "Phenotype z-score",
    suffix = "Z"
  )

  p_analysis <- plot_module_boxplot(
    module_id = module_id,
    yvar = "phenotype",
    outdir = DIR_ANALYSIS_SCALE,
    ylab = "Analysis-scale phenotype value",
    suffix = "ANALYSIS_SCALE"
  )

  pm <- plot_module_mean_profile(module_id)
  sub <- dt[cluster_id == module_id]

  plot_summary <- rbind(
    plot_summary,
    data.table(
      cluster_id = module_id,
      chr = unique(sub$chr)[1],
      region_start_cm = unique(sub$region_start_cm)[1],
      region_end_cm = unique(sub$region_end_cm)[1],
      module_type = unique(sub$module_type)[1],
      n_traits = uniqueN(sub$raw_trait),
      n_omnibus_tests_significant = anova_results[
        cluster_id == module_id &
          is.finite(omnibus_p) &
          omnibus_p < ALPHA,
        .N
      ],
      n_tukey_significant_comparisons = tukey_results[
        cluster_id == module_id &
          significant_at_alpha == TRUE,
        .N
      ],
      z_plot_created = !is.null(pz),
      analysis_scale_plot_created = !is.null(p_analysis),
      mean_profile_created = !is.null(pm)
    ),
    fill = TRUE
  )
}

fwrite(
  plot_summary,
  file.path(OUTDIR, "STEP6_plot_summary.csv")
)

############################################################
# 12. Combined multipage PDF for mixed modules
############################################################

mixed_modules <- module_order[
  grepl("mixed", module_type, ignore.case = TRUE),
  cluster_id
]

if (length(mixed_modules) > 0) {

  pdf(
    file.path(
      OUTDIR,
      "STEP6_MIXED_modules_Z_ANOVA_Tukey_MULTIPAGE.pdf"
    ),
    width = 14,
    height = 9
  )

  for (module_id in mixed_modules) {
    p <- plot_module_boxplot(
      module_id = module_id,
      yvar = "phenotype_z",
      ylab = "Phenotype z-score",
      suffix = "Z",
      save_files = FALSE
    )

    if (!is.null(p)) {
      print(p)
    }
  }

  dev.off()
}

############################################################
# 13. Final summary
############################################################

step6_summary <- data.table(
  item = c(
    "alpha",
    "analysis_mode",
    "n_module_phenotype_tests",
    "n_successful_models",
    "n_significant_omnibus_tests",
    "n_ANOVA_models",
    "n_binomial_logistic_models",
    "n_tukey_pairwise_comparisons",
    "n_significant_tukey_comparisons",
    "n_modules_attempted",
    "n_mixed_modules",
    "output_folder"
  ),
  value = c(
    ALPHA,
    ANALYSIS_MODE,
    nrow(anova_results),
    sum(anova_results$status != "not_tested" &
          anova_results$status != "model_error"),
    sum(
      is.finite(anova_results$omnibus_p) &
        anova_results$omnibus_p < ALPHA
    ),
    sum(anova_results$model_type == "one_way_ANOVA"),
    sum(anova_results$model_type == "binomial_logistic_regression"),
    nrow(tukey_results),
    sum(
      tukey_results$significant_at_alpha %in% TRUE
    ),
    nrow(plot_summary),
    length(mixed_modules),
    OUTDIR
  )
)

fwrite(
  step6_summary,
  file.path(OUTDIR, "STEP6_summary.csv")
)

cat("\nSTEP 6 statistical summary:\n")
print(step6_summary)

cat("\n############################################################\n")
cat("STEP 6 WITH GENOTYPE TESTS FINISHED.\n")
cat("Omnibus tests, adjusted pairwise tests, compact letters, and plots were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
