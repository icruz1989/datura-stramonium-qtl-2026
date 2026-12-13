############################################################
# STEP 8 ONLY:
# Trait-trait relationship plots colored by module genotype
#
# Uses:
#   Step 3:
#     STEP3_module_genotype_phenotype_LONG.csv
#
#   Step 7:
#     STEP7_priority_interpretation_TABLE.csv
#
# Outputs:
#   Module_effect_analysis_STEP8_trait_trait_relationships/
#
# This script does NOT rerun QTLs.
# This script does NOT change effect sizes.
# It only makes trait-trait plots and correlation/model summaries.
############################################################

required_pkgs <- c("data.table", "ggplot2")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(data.table)
library(ggplot2)

############################################################
# 1. Paths
############################################################

ROOT_DIR <- getwd()

STEP3_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP3_module_genotypes")
STEP7_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP7_priority_interpretation")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP8_trait_trait_relationships")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

DIR_ALL_PAIRS <- file.path(OUTDIR, "01_selected_modules_all_trait_pairs")
DIR_FOCUSED <- file.path(OUTDIR, "02_selected_modules_focused_biological_pairs")
DIR_MIXED <- file.path(OUTDIR, "03_mixed_modules_trait_pairs")

dir.create(DIR_ALL_PAIRS, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_FOCUSED, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_MIXED, showWarnings = FALSE, recursive = TRUE)

LONG_FILE <- file.path(
  STEP3_DIR,
  "STEP3_module_genotype_phenotype_LONG.csv"
)

PRIORITY_FILE <- file.path(
  STEP7_DIR,
  "STEP7_priority_interpretation_TABLE.csv"
)

############################################################
# 2. User settings
############################################################

# Plot high-priority modules and all mixed modules.
# This keeps the output focused and avoids hundreds of unimportant plots.
PLOT_HIGH_PRIORITY_MODULES <- TRUE
PLOT_ALL_MIXED_MODULES <- TRUE

# Also force some modules that are biologically important.
FORCE_MODULES <- c(
  "TOPREGION_3",
  "TOPREGION_5",
  "TOPREGION_8",
  "TOPREGION_12",
  "TOPREGION_15",
  "TOPREGION_20",
  "TOPREGION_23"
)

# Change to TRUE only if later you want every module with >= 2 traits.
PLOT_ALL_MODULES_WITH_2PLUS_TRAITS <- FALSE

# Minimum observations for correlation / lm summaries
MIN_N_PAIR <- 10

############################################################
# 3. Helper functions
############################################################

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_\\-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  ifelse(nchar(x) == 0, "unnamed", x)
}

safe_paste <- function(x) {
  x <- unique(as.character(x[!is.na(x) & x != ""]))
  if (length(x) == 0) return("")
  paste(sort(x), collapse = "; ")
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  
  if (length(x) < MIN_N_PAIR) {
    return(list(n = length(x), r = NA_real_, p = NA_real_, note = "too_few_observations"))
  }
  
  if (sd(x, na.rm = TRUE) == 0 || sd(y, na.rm = TRUE) == 0) {
    return(list(n = length(x), r = NA_real_, p = NA_real_, note = "zero_variance"))
  }
  
  ct <- tryCatch(
    cor.test(x, y, method = "pearson"),
    error = function(e) NULL
  )
  
  if (is.null(ct)) {
    return(list(n = length(x), r = NA_real_, p = NA_real_, note = "cor_test_failed"))
  }
  
  list(
    n = length(x),
    r = as.numeric(ct$estimate),
    p = as.numeric(ct$p.value),
    note = "ok"
  )
}

safe_lm_interaction <- function(subdt) {
  
  subdt <- subdt[
    is.finite(x_z) &
      is.finite(y_z) &
      !is.na(module_genotype)
  ]
  
  if (nrow(subdt) < MIN_N_PAIR) {
    return(data.table(
      lm_n = nrow(subdt),
      p_x = NA_real_,
      p_genotype = NA_real_,
      p_x_by_genotype = NA_real_,
      r2 = NA_real_,
      lm_note = "too_few_observations"
    ))
  }
  
  if (uniqueN(subdt$module_genotype) < 2) {
    return(data.table(
      lm_n = nrow(subdt),
      p_x = NA_real_,
      p_genotype = NA_real_,
      p_x_by_genotype = NA_real_,
      r2 = NA_real_,
      lm_note = "fewer_than_two_genotype_classes"
    ))
  }
  
  fit <- tryCatch(
    lm(y_z ~ x_z * module_genotype, data = subdt),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(data.table(
      lm_n = nrow(subdt),
      p_x = NA_real_,
      p_genotype = NA_real_,
      p_x_by_genotype = NA_real_,
      r2 = NA_real_,
      lm_note = "lm_failed"
    ))
  }
  
  a <- tryCatch(
    anova(fit),
    error = function(e) NULL
  )
  
  if (is.null(a)) {
    return(data.table(
      lm_n = nrow(subdt),
      p_x = NA_real_,
      p_genotype = NA_real_,
      p_x_by_genotype = NA_real_,
      r2 = summary(fit)$r.squared,
      lm_note = "anova_failed"
    ))
  }
  
  rn <- rownames(a)
  
  p_x <- if ("x_z" %in% rn) a["x_z", "Pr(>F)"] else NA_real_
  p_genotype <- if ("module_genotype" %in% rn) a["module_genotype", "Pr(>F)"] else NA_real_
  
  int_row <- grep("x_z:module_genotype", rn, fixed = TRUE)
  p_int <- if (length(int_row) > 0) a[int_row[1], "Pr(>F)"] else NA_real_
  
  data.table(
    lm_n = nrow(subdt),
    p_x = as.numeric(p_x),
    p_genotype = as.numeric(p_genotype),
    p_x_by_genotype = as.numeric(p_int),
    r2 = summary(fit)$r.squared,
    lm_note = "ok"
  )
}

get_pair_type <- function(class_x, class_y) {
  
  pair <- sort(c(class_x, class_y))
  pair_txt <- paste(pair, collapse = "__")
  
  if (pair_txt == "damage__herbivore_pressure") return("herbivore_damage")
  if (pair_txt == "herbivore_pressure__resistance") return("herbivore_resistance")
  if (pair_txt == "chemistry__herbivore_pressure") return("chemistry_herbivore")
  if (pair_txt == "chemistry__damage") return("chemistry_damage")
  if (pair_txt == "chemistry__resistance") return("chemistry_resistance")
  if (pair_txt == "chemistry__fitness") return("chemistry_fitness_tradeoff")
  if (pair_txt == "damage__resistance") return("damage_resistance")
  if (pair_txt == "damage__fitness") return("damage_fitness")
  if (pair_txt == "fitness__resistance") return("resistance_fitness")
  if (pair_txt == "growth_height__herbivore_pressure") return("growth_herbivore_apparency")
  if (pair_txt == "fitness__growth_height") return("growth_fitness")
  if (pair_txt == "chemistry__growth_height") return("chemistry_growth")
  
  "other"
}

is_focused_pair <- function(pair_type) {
  pair_type %in% c(
    "herbivore_damage",
    "herbivore_resistance",
    "chemistry_herbivore",
    "chemistry_damage",
    "chemistry_resistance",
    "chemistry_fitness_tradeoff",
    "damage_resistance",
    "damage_fitness",
    "resistance_fitness",
    "growth_herbivore_apparency",
    "growth_fitness",
    "chemistry_growth"
  )
}

############################################################
# 4. File checks
############################################################

needed <- c(LONG_FILE, PRIORITY_FILE)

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
  file.path(OUTDIR, "STEP8_file_check.csv")
)

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop("Some required Step 8 input files are missing or empty. Check STEP8_file_check.csv")
}

############################################################
# 5. Read inputs
############################################################

dt_long <- fread(LONG_FILE)
priority <- fread(PRIORITY_FILE)

############################################################
# 6. Clean input tables
############################################################

dt_long[, genotypes_ids := as.character(genotypes_ids)]
dt_long[, cluster_id := as.character(cluster_id)]
dt_long[, chr := as.character(chr)]
dt_long[, raw_trait := as.character(raw_trait)]
dt_long[, trait_class := as.character(trait_class)]
dt_long[, module_type := as.character(module_type)]
dt_long[, module_genotype := as.character(module_genotype)]
dt_long[, phenotype_z := as.numeric(phenotype_z)]
dt_long[, region_start_cm := as.numeric(region_start_cm)]
dt_long[, region_end_cm := as.numeric(region_end_cm)]

dt_long <- dt_long[
  module_genotype %in% c("AA", "AB", "BB") &
    is.finite(phenotype_z)
]

dt_long[, module_genotype := factor(
  module_genotype,
  levels = c("AA", "AB", "BB")
)]

priority[, cluster_id := as.character(cluster_id)]
priority[, module_type := as.character(module_type)]
priority[, priority_level := as.character(priority_level)]
priority[, priority_score := as.numeric(priority_score)]

if (!"chr_num" %in% names(priority)) {
  priority[, chr_num := suppressWarnings(as.numeric(chr))]
}

############################################################
# 7. Decide which modules to plot
############################################################

modules_with_2plus_traits <- dt_long[
  ,
  .(
    n_traits = uniqueN(raw_trait),
    chr = unique(chr)[1],
    region_start_cm = unique(region_start_cm)[1],
    region_end_cm = unique(region_end_cm)[1],
    module_type = unique(module_type)[1]
  ),
  by = cluster_id
][n_traits >= 2]

selected_modules <- character()

if (PLOT_HIGH_PRIORITY_MODULES) {
  selected_modules <- c(
    selected_modules,
    priority[
      grepl("high|very_high", priority_level, ignore.case = TRUE),
      cluster_id
    ]
  )
}

if (PLOT_ALL_MIXED_MODULES) {
  selected_modules <- c(
    selected_modules,
    priority[
      grepl("mixed", module_type, ignore.case = TRUE),
      cluster_id
    ]
  )
}

selected_modules <- c(selected_modules, FORCE_MODULES)

if (PLOT_ALL_MODULES_WITH_2PLUS_TRAITS) {
  selected_modules <- c(selected_modules, modules_with_2plus_traits$cluster_id)
}

selected_modules <- unique(selected_modules)
selected_modules <- intersect(selected_modules, modules_with_2plus_traits$cluster_id)

selected_info <- merge(
  modules_with_2plus_traits,
  priority[
    ,
    .(
      cluster_id,
      priority_level,
      priority_score,
      evidence_confidence,
      biological_interpretation_tags,
      recommended_next_action
    )
  ],
  by = "cluster_id",
  all.x = TRUE
)

selected_info <- selected_info[cluster_id %in% selected_modules]
selected_info[, chr_num := suppressWarnings(as.numeric(chr))]
setorder(selected_info, chr_num, region_start_cm, cluster_id)

fwrite(
  selected_info,
  file.path(OUTDIR, "STEP8_selected_modules_to_plot.csv")
)

cat("\nSelected modules for Step 8:\n")
print(selected_info)

############################################################
# 8. Prepare wide phenotype table
############################################################

# One row per individual per module.
# Trait columns contain phenotype z-scores.

wide_z <- dcast(
  dt_long,
  genotypes_ids +
    cluster_id +
    chr +
    region_start_cm +
    region_end_cm +
    module_type +
    module_genotype ~ raw_trait,
  value.var = "phenotype_z",
  fun.aggregate = mean,
  fill = NA_real_
)

trait_meta <- unique(
  dt_long[
    ,
    .(
      cluster_id,
      raw_trait,
      trait_class
    )
  ]
)

############################################################
# 9. Build pairwise trait database
############################################################

pair_data_all <- data.table()

for (module_id in selected_info$cluster_id) {
  
  sub_wide <- wide_z[cluster_id == module_id]
  sub_meta <- trait_meta[cluster_id == module_id]
  
  traits <- intersect(sub_meta$raw_trait, names(sub_wide))
  traits <- sort(unique(traits))
  
  if (length(traits) < 2) next
  
  pairs <- combn(traits, 2, simplify = FALSE)
  
  for (pp in pairs) {
    
    trait_x <- pp[1]
    trait_y <- pp[2]
    
    class_x <- sub_meta[raw_trait == trait_x, trait_class][1]
    class_y <- sub_meta[raw_trait == trait_y, trait_class][1]
    
    pair_type <- get_pair_type(class_x, class_y)
    
    tmp <- data.table(
      genotypes_ids = sub_wide$genotypes_ids,
      cluster_id = module_id,
      chr = sub_wide$chr,
      region_start_cm = sub_wide$region_start_cm,
      region_end_cm = sub_wide$region_end_cm,
      module_type = sub_wide$module_type,
      module_genotype = sub_wide$module_genotype,
      
      trait_x = trait_x,
      trait_y = trait_y,
      trait_class_x = class_x,
      trait_class_y = class_y,
      pair_type = pair_type,
      focused_pair = is_focused_pair(pair_type),
      
      x_z = sub_wide[[trait_x]],
      y_z = sub_wide[[trait_y]]
    )
    
    tmp[, pair_label := paste0(
      trait_x, " (", trait_class_x, ")",
      "\nvs\n",
      trait_y, " (", trait_class_y, ")"
    )]
    
    pair_data_all <- rbind(pair_data_all, tmp, fill = TRUE)
  }
}

if (nrow(pair_data_all) == 0) {
  stop("No pairwise trait data were created. Check selected modules and input tables.")
}

fwrite(
  pair_data_all,
  file.path(OUTDIR, "STEP8_trait_pair_individual_data_LONG.csv")
)

############################################################
# 10. Correlation and interaction summaries
############################################################

pair_summary <- pair_data_all[
  ,
  {
    cc <- safe_cor(x_z, y_z)
    lmres <- safe_lm_interaction(.SD)
    
    c(
      data.table(
        n_pair_complete = cc$n,
        pearson_r = cc$r,
        pearson_p = cc$p,
        cor_note = cc$note
      ),
      lmres
    )
  },
  by = .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type,
    trait_x,
    trait_y,
    trait_class_x,
    trait_class_y,
    pair_type,
    focused_pair
  )
]

pair_summary[, abs_pearson_r := abs(pearson_r)]

pair_summary <- merge(
  pair_summary,
  priority[
    ,
    .(
      cluster_id,
      priority_level,
      priority_score,
      evidence_confidence,
      biological_interpretation_tags,
      recommended_next_action
    )
  ],
  by = "cluster_id",
  all.x = TRUE
)

setorder(
  pair_summary,
  -focused_pair,
  -abs_pearson_r,
  cluster_id,
  pair_type
)

fwrite(
  pair_summary,
  file.path(OUTDIR, "STEP8_trait_pair_correlation_and_lm_summary.csv")
)

############################################################
# 11. Genotype-specific correlations
############################################################

pair_summary_by_genotype <- pair_data_all[
  ,
  {
    cc <- safe_cor(x_z, y_z)
    data.table(
      n_pair_complete = cc$n,
      pearson_r = cc$r,
      pearson_p = cc$p,
      cor_note = cc$note
    )
  },
  by = .(
    cluster_id,
    chr,
    region_start_cm,
    region_end_cm,
    module_type,
    trait_x,
    trait_y,
    trait_class_x,
    trait_class_y,
    pair_type,
    focused_pair,
    module_genotype
  )
]

pair_summary_by_genotype[, abs_pearson_r := abs(pearson_r)]

fwrite(
  pair_summary_by_genotype,
  file.path(OUTDIR, "STEP8_trait_pair_correlation_by_genotype.csv")
)

############################################################
# 12. Plotting function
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

plot_trait_pairs_for_module <- function(module_id, plot_dt, outdir, suffix) {
  
  sub <- plot_dt[
    cluster_id == module_id &
      is.finite(x_z) &
      is.finite(y_z) &
      !is.na(module_genotype)
  ]
  
  if (nrow(sub) == 0) {
    warning("No complete pairwise data for module: ", module_id)
    return(NULL)
  }
  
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
  
  priority_info <- priority[cluster_id == module_id][1]
  
  if (nrow(priority_info) == 0) {
    priority_txt <- ""
  } else {
    priority_txt <- paste0(
      "Priority: ", priority_info$priority_level,
      " | confidence: ", priority_info$evidence_confidence
    )
  }
  
  # Order facets by pair type and pair label
  pair_order <- unique(
    sub[
      ,
      .(
        pair_label,
        pair_type,
        focused_pair
      )
    ]
  )
  
  setorder(pair_order, -focused_pair, pair_type, pair_label)
  
  sub[, pair_label := factor(pair_label, levels = pair_order$pair_label)]
  
  n_pairs <- uniqueN(sub$pair_label)
  ncol_facets <- ifelse(n_pairs <= 2, 2, ifelse(n_pairs <= 6, 2, 3))
  
  fig_width <- ifelse(ncol_facets == 2, 12.5, 16)
  fig_height <- max(6.5, 3.6 * ceiling(n_pairs / ncol_facets))
  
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
    "Trait-trait relationships colored by inferred module genotype | ",
    module_info$module_type,
    ifelse(priority_txt == "", "", paste0(" | ", priority_txt))
  )
  
  p <- ggplot(
    sub,
    aes(
      x = x_z,
      y = y_z,
      fill = module_genotype,
      color = module_genotype
    )
  ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.30
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.30
    ) +
    
    geom_point(
      shape = 21,
      size = 2.1,
      alpha = 0.70,
      stroke = 0.35,
      na.rm = TRUE
    ) +
    
    geom_smooth(
      method = "lm",
      se = FALSE,
      linewidth = 0.65,
      alpha = 0.90,
      na.rm = TRUE
    ) +
    
    facet_wrap(
      ~ pair_label,
      scales = "free",
      ncol = ncol_facets
    ) +
    
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    scale_color_manual(values = geno_color, drop = FALSE) +
    
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = "Trait 1 phenotype z-score",
      y = "Trait 2 phenotype z-score",
      fill = "Genotype",
      color = "Genotype"
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 8.3),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )
  
  outprefix <- paste0(
    "STEP8_",
    safe_filename(module_id),
    "_",
    suffix,
    "_trait_trait_scatterplots"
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
  
  return(p)
}

############################################################
# 13. Create plots
############################################################

plot_summary <- data.table()

# Multipage PDF for all selected modules
pdf(
  file.path(OUTDIR, "STEP8_SELECTED_modules_all_trait_pairs_MULTIPAGE.pdf"),
  width = 16,
  height = 10
)

for (module_id in selected_info$cluster_id) {
  
  cat("\nPlotting all trait pairs for:", module_id, "\n")
  
  p_all <- plot_trait_pairs_for_module(
    module_id = module_id,
    plot_dt = pair_data_all,
    outdir = DIR_ALL_PAIRS,
    suffix = "ALL_PAIRS"
  )
  
  if (!is.null(p_all)) print(p_all)
  
  sub_all <- pair_data_all[cluster_id == module_id]
  
  plot_summary <- rbind(
    plot_summary,
    data.table(
      cluster_id = module_id,
      plot_type = "all_pairs",
      n_pairs = uniqueN(sub_all$pair_label),
      n_rows = nrow(sub_all),
      plot_created = !is.null(p_all)
    ),
    fill = TRUE
  )
}

dev.off()

############################################################
# 14. Focused biological pair plots
############################################################

focused_dt <- pair_data_all[focused_pair == TRUE]

pdf(
  file.path(OUTDIR, "STEP8_SELECTED_modules_FOCUSED_biological_pairs_MULTIPAGE.pdf"),
  width = 16,
  height = 10
)

for (module_id in selected_info$cluster_id) {
  
  cat("\nPlotting focused biological pairs for:", module_id, "\n")
  
  p_focus <- plot_trait_pairs_for_module(
    module_id = module_id,
    plot_dt = focused_dt,
    outdir = DIR_FOCUSED,
    suffix = "FOCUSED_PAIRS"
  )
  
  if (!is.null(p_focus)) print(p_focus)
  
  sub_focus <- focused_dt[cluster_id == module_id]
  
  plot_summary <- rbind(
    plot_summary,
    data.table(
      cluster_id = module_id,
      plot_type = "focused_pairs",
      n_pairs = uniqueN(sub_focus$pair_label),
      n_rows = nrow(sub_focus),
      plot_created = !is.null(p_focus)
    ),
    fill = TRUE
  )
}

dev.off()

############################################################
# 15. Mixed-module pair plots
############################################################

mixed_modules <- selected_info[
  grepl("mixed", module_type, ignore.case = TRUE),
  cluster_id
]

mixed_dt <- pair_data_all[cluster_id %in% mixed_modules]

pdf(
  file.path(OUTDIR, "STEP8_MIXED_modules_trait_pairs_MULTIPAGE.pdf"),
  width = 16,
  height = 10
)

for (module_id in mixed_modules) {
  
  cat("\nPlotting mixed module pairs for:", module_id, "\n")
  
  p_mixed <- plot_trait_pairs_for_module(
    module_id = module_id,
    plot_dt = mixed_dt,
    outdir = DIR_MIXED,
    suffix = "MIXED_MODULE"
  )
  
  if (!is.null(p_mixed)) print(p_mixed)
  
  sub_mixed <- mixed_dt[cluster_id == module_id]
  
  plot_summary <- rbind(
    plot_summary,
    data.table(
      cluster_id = module_id,
      plot_type = "mixed_module_pairs",
      n_pairs = uniqueN(sub_mixed$pair_label),
      n_rows = nrow(sub_mixed),
      plot_created = !is.null(p_mixed)
    ),
    fill = TRUE
  )
}

dev.off()

############################################################
# 16. Save plot summary and Step 8 summary
############################################################

fwrite(
  plot_summary,
  file.path(OUTDIR, "STEP8_plot_summary.csv")
)

step8_summary <- data.table(
  item = c(
    "n_selected_modules",
    "n_mixed_modules_selected",
    "n_pairwise_individual_rows",
    "n_unique_trait_pairs",
    "n_focused_pairwise_individual_rows",
    "n_focused_unique_trait_pairs",
    "output_folder"
  ),
  value = c(
    nrow(selected_info),
    length(mixed_modules),
    nrow(pair_data_all),
    uniqueN(pair_data_all[, paste(cluster_id, trait_x, trait_y, sep = " | ")]),
    nrow(focused_dt),
    uniqueN(focused_dt[, paste(cluster_id, trait_x, trait_y, sep = " | ")]),
    OUTDIR
  )
)

fwrite(
  step8_summary,
  file.path(OUTDIR, "STEP8_summary.csv")
)

cat("\nSTEP 8 summary:\n")
print(step8_summary)

cat("\nMost important pairwise relationships by absolute Pearson r:\n")
print(
  pair_summary[
    order(-abs_pearson_r)
  ][
    1:min(20, .N),
    .(
      cluster_id,
      module_type,
      trait_x,
      trait_y,
      pair_type,
      n_pair_complete,
      pearson_r,
      pearson_p,
      p_x_by_genotype,
      priority_level,
      evidence_confidence
    )
  ]
)

cat("\n############################################################\n")
cat("STEP 8 FINISHED.\n")
cat("Trait-trait relationship plots were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")