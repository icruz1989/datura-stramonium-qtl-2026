############################################################
# STEP 6 ONLY:
# Phenotype-vs-module-genotype plots
#
# Uses:
#   Step 3: STEP3_module_genotype_phenotype_LONG.csv
#   Step 4: STEP4_module_trait_effect_size_summary.csv
#           STEP4_genotype_group_means_LONG.csv
#
# Makes:
#   1. One phenotype-z vs genotype plot per TOPREGION
#   2. One raw phenotype vs genotype plot per TOPREGION
#   3. One genotype mean-profile plot per TOPREGION
#   4. A summary table of plotted modules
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
STEP4_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP4_effect_sizes")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP6_pheno_vs_genotype")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

DIR_Z <- file.path(OUTDIR, "01_boxplots_z_phenotypes_by_module")
DIR_RAW <- file.path(OUTDIR, "02_boxplots_raw_phenotypes_by_module")
DIR_MEAN <- file.path(OUTDIR, "03_genotype_mean_profiles_by_module")

dir.create(DIR_Z, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_RAW, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_MEAN, showWarnings = FALSE, recursive = TRUE)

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

############################################################
# 3. File checks
############################################################

needed <- c(LONG_FILE, EFFECT_FILE, GROUP_MEANS_FILE)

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

fwrite(file_check, file.path(OUTDIR, "STEP6_file_check.csv"))

cat("\nFile check:\n")
print(file_check)

if (any(file_check$status != "OK")) {
  stop("Some Step 6 input files are missing or empty. Check STEP6_file_check.csv")
}

############################################################
# 4. Read inputs
############################################################

dt <- fread(LONG_FILE)
effects <- fread(EFFECT_FILE)
group_means <- fread(GROUP_MEANS_FILE)

############################################################
# 5. Clean input data
############################################################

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
dt[, module_genotype := factor(module_genotype, levels = c("AA", "AB", "BB"))]

effects[, cluster_id := as.character(cluster_id)]
effects[, raw_trait := as.character(raw_trait)]
effects[, BB_minus_AA_z := as.numeric(BB_minus_AA_z)]
effects[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]

group_means[, cluster_id := as.character(cluster_id)]
group_means[, raw_trait := as.character(raw_trait)]
group_means[, trait_class := as.character(trait_class)]
group_means[, module_genotype := as.character(module_genotype)]
group_means[, module_genotype := factor(module_genotype, levels = c("AA", "AB", "BB"))]
group_means[, mean_z := as.numeric(mean_z)]
group_means[, se_z := as.numeric(se_z)]
group_means[, mean_raw := as.numeric(mean_raw)]
group_means[, se_raw := as.numeric(se_raw)]

############################################################
# 6. Merge effect labels into individual table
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

dt <- merge(
  dt,
  effect_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

dt[, trait_panel_label := paste0(
  raw_trait,
  "\n",
  trait_class,
  " | BB-AA z = ",
  safe_round(BB_minus_AA_z, 2)
)]

group_means <- merge(
  group_means,
  effect_labels,
  by = c("cluster_id", "raw_trait"),
  all.x = TRUE
)

group_means[, trait_panel_label := paste0(
  raw_trait,
  "\n",
  trait_class,
  " | BB-AA z = ",
  safe_round(BB_minus_AA_z, 2)
)]

############################################################
# 7. Genotype colors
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

############################################################
# 8. Module order
############################################################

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
# 9. Plot function: individual phenotype vs genotype
############################################################

plot_module_boxplot <- function(module_id, yvar = "phenotype_z", outdir, ylab, suffix) {
  
  sub <- dt[
    cluster_id == module_id &
      !is.na(module_genotype) &
      is.finite(get(yvar))
  ]
  
  if (nrow(sub) == 0) {
    warning("No data for module: ", module_id, " yvar: ", yvar)
    return(NULL)
  }
  
  # Order traits inside module by class and effect magnitude
  trait_order <- unique(
    effects[
      cluster_id == module_id,
      .(
        raw_trait,
        trait_class,
        abs_BB_minus_AA_z
      )
    ][
      order(trait_class, -abs_BB_minus_AA_z),
      raw_trait
    ]
  )
  
  label_key <- unique(
    sub[
      ,
      .(
        raw_trait,
        trait_panel_label
      )
    ]
  )
  
  label_key[, raw_trait := factor(raw_trait, levels = trait_order)]
  setorder(label_key, raw_trait)
  
  sub[, trait_panel_label := factor(
    trait_panel_label,
    levels = label_key$trait_panel_label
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
    "Phenotype vs inferred module genotype | module type: ",
    module_info$module_type
  )
  
  n_traits <- uniqueN(sub$raw_trait)
  ncol_facets <- ifelse(n_traits <= 4, 2, 3)
  
  fig_width <- ifelse(ncol_facets == 2, 10.5, 14)
  fig_height <- max(5.5, 2.7 * ceiling(n_traits / ncol_facets))
  
  p <- ggplot(
    sub,
    aes(
      x = module_genotype,
      y = get(yvar),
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
    
    facet_wrap(
      ~ trait_panel_label,
      scales = ifelse(yvar == "phenotype_z", "fixed", "free_y"),
      ncol = ncol_facets
    ) +
    
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    scale_color_manual(values = geno_color, drop = FALSE) +
    
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = "Inferred module genotype",
      y = ylab,
      fill = "Genotype"
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 9),
      axis.text.x = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor.y = element_blank()
    )
  
  outprefix <- paste0(
    "STEP6_",
    safe_filename(module_id),
    "_",
    suffix,
    "_phenotype_vs_module_genotype"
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
# 10. Plot function: genotype mean profiles
############################################################

plot_module_mean_profile <- function(module_id) {
  
  sub <- group_means[
    cluster_id == module_id &
      is.finite(mean_z)
  ]
  
  if (nrow(sub) == 0) {
    warning("No group mean data for module: ", module_id)
    return(NULL)
  }
  
  trait_order <- unique(
    effects[
      cluster_id == module_id,
      .(
        raw_trait,
        trait_class,
        abs_BB_minus_AA_z
      )
    ][
      order(trait_class, -abs_BB_minus_AA_z),
      raw_trait
    ]
  )
  
  label_key <- unique(
    sub[
      ,
      .(
        raw_trait,
        trait_panel_label
      )
    ]
  )
  
  label_key[, raw_trait := factor(raw_trait, levels = trait_order)]
  setorder(label_key, raw_trait)
  
  sub[, trait_panel_label := factor(
    trait_panel_label,
    levels = label_key$trait_panel_label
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
  fig_height <- max(5.5, 2.7 * ceiling(n_traits / ncol_facets))
  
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
    
    facet_wrap(
      ~ trait_panel_label,
      scales = "fixed",
      ncol = ncol_facets
    ) +
    
    scale_fill_manual(values = geno_fill, drop = FALSE) +
    
    labs(
      title = paste0("Genotype mean profiles: ", title_txt),
      subtitle = "Points are genotype means; bars are standard errors; y-axis is standardized phenotype",
      x = "Inferred module genotype",
      y = "Mean phenotype z-score",
      fill = "Genotype"
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      strip.text = element_text(face = "bold", size = 9),
      axis.text.x = element_text(face = "bold"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor.y = element_blank()
    )
  
  outprefix <- paste0(
    "STEP6_",
    safe_filename(module_id),
    "_genotype_mean_profile_z"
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
  
  return(p)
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
  
  praw <- plot_module_boxplot(
    module_id = module_id,
    yvar = "phenotype",
    outdir = DIR_RAW,
    ylab = "Raw phenotype value",
    suffix = "RAW"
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
      n_individual_trait_rows = nrow(sub),
      n_individual_trait_rows_with_genotype = sum(!is.na(sub$module_genotype)),
      n_individual_trait_rows_with_phenotype_z = sum(is.finite(sub$phenotype_z)),
      z_plot_created = !is.null(pz),
      raw_plot_created = !is.null(praw),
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
# 12. Also make a combined PDF for mixed modules only
############################################################

mixed_modules <- module_order[
  grepl("mixed", module_type, ignore.case = TRUE),
  cluster_id
]

if (length(mixed_modules) > 0) {
  
  pdf(
    file.path(OUTDIR, "STEP6_MIXED_modules_Z_phenotype_vs_genotype_MULTIPAGE.pdf"),
    width = 14,
    height = 9
  )
  
  for (module_id in mixed_modules) {
    
    sub <- dt[
      cluster_id == module_id &
        !is.na(module_genotype) &
        is.finite(phenotype_z)
    ]
    
    if (nrow(sub) == 0) next
    
    trait_order <- unique(
      effects[
        cluster_id == module_id,
        .(
          raw_trait,
          trait_class,
          abs_BB_minus_AA_z
        )
      ][
        order(trait_class, -abs_BB_minus_AA_z),
        raw_trait
      ]
    )
    
    label_key <- unique(
      sub[
        ,
        .(
          raw_trait,
          trait_panel_label
        )
      ]
    )
    
    label_key[, raw_trait := factor(raw_trait, levels = trait_order)]
    setorder(label_key, raw_trait)
    
    sub[, trait_panel_label := factor(
      trait_panel_label,
      levels = label_key$trait_panel_label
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
    
    p <- ggplot(
      sub,
      aes(
        x = module_genotype,
        y = phenotype_z,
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
      facet_wrap(
        ~ trait_panel_label,
        scales = "fixed",
        ncol = 3
      ) +
      scale_fill_manual(values = geno_fill, drop = FALSE) +
      scale_color_manual(values = geno_color, drop = FALSE) +
      labs(
        title = paste0(
          module_id,
          " | Chr ",
          module_info$chr,
          ": ",
          round(module_info$region_start_cm, 1),
          "-",
          round(module_info$region_end_cm, 1),
          " cM"
        ),
        subtitle = "Mixed herbivore-plant module | phenotype z-score vs inferred module genotype",
        x = "Inferred module genotype",
        y = "Phenotype z-score",
        fill = "Genotype"
      ) +
      theme_classic(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        strip.text = element_text(face = "bold", size = 9),
        axis.text.x = element_text(face = "bold"),
        legend.position = "right",
        legend.title = element_text(face = "bold"),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
        panel.grid.minor.y = element_blank()
      )
    
    print(p)
  }
  
  dev.off()
}

############################################################
# 13. Final summary
############################################################

step6_summary <- data.table(
  item = c(
    "n_modules_attempted",
    "n_modules_with_z_plot",
    "n_modules_with_raw_plot",
    "n_modules_with_mean_profile",
    "n_mixed_modules",
    "output_folder"
  ),
  value = c(
    nrow(plot_summary),
    sum(plot_summary$z_plot_created),
    sum(plot_summary$raw_plot_created),
    sum(plot_summary$mean_profile_created),
    length(mixed_modules),
    OUTDIR
  )
)

fwrite(
  step6_summary,
  file.path(OUTDIR, "STEP6_summary.csv")
)

cat("\nSTEP 6 summary:\n")
print(step6_summary)

cat("\n############################################################\n")
cat("STEP 6 FINISHED.\n")
cat("Phenotype-vs-genotype plots were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")