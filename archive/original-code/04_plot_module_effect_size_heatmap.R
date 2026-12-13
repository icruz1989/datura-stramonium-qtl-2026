############################################################
# STEP 5 ONLY - FIXED VERSION:
# Plot module-level effect-size heatmaps
#
# Uses Step 4 output:
#   STEP4_module_trait_effect_size_summary.csv
#
# Makes:
#   1. Heatmap for ALL TOPREGION modules
#   2. Heatmap for mixed herbivore-plant modules only
#   3. Ranked effect-size table
#
# Fixes:
#   - data.table setorder(as.numeric(chr)) error
#   - robust mixed-module detection
#   - safe max/min when effects are all NA
#   - uses normal "-" instead of special "−"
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

STEP4_DIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP4_effect_sizes")

OUTDIR <- file.path(ROOT_DIR, "Module_effect_analysis_STEP5_effect_size_heatmaps")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

EFFECT_FILE <- file.path(
  STEP4_DIR,
  "STEP4_module_trait_effect_size_summary.csv"
)

############################################################
# 2. Read effect-size table
############################################################

if (!file.exists(EFFECT_FILE)) {
  stop("Missing Step 4 effect-size table: ", EFFECT_FILE)
}

effects <- fread(EFFECT_FILE)

required_cols <- c(
  "cluster_id",
  "chr",
  "region_start_cm",
  "region_end_cm",
  "module_type",
  "raw_trait",
  "trait_class",
  "BB_minus_AA_z",
  "direction_BB_vs_AA",
  "genotype_pattern_z"
)

missing_cols <- setdiff(required_cols, names(effects))
if (length(missing_cols) > 0) {
  stop("Missing columns in effect-size table: ", paste(missing_cols, collapse = ", "))
}

############################################################
# 3. Clean and order data
############################################################

effects[, cluster_id := as.character(cluster_id)]
effects[, chr := as.character(chr)]
effects[, chr_num := suppressWarnings(as.numeric(chr))]
effects[, raw_trait := as.character(raw_trait)]
effects[, trait_class := as.character(trait_class)]
effects[, module_type := as.character(module_type)]
effects[, region_start_cm := as.numeric(region_start_cm)]
effects[, region_end_cm := as.numeric(region_end_cm)]
effects[, BB_minus_AA_z := as.numeric(BB_minus_AA_z)]

# Robust mixed-module flag
effects[, is_mixed_module := grepl("mixed", module_type, ignore.case = TRUE)]

# Class order for columns
class_order_key <- c(
  "herbivore_pressure" = 1,
  "damage" = 2,
  "resistance" = 3,
  "chemistry" = 4,
  "growth_height" = 5,
  "fitness" = 6,
  "other" = 7
)

effects[, class_order := class_order_key[trait_class]]
effects[is.na(class_order), class_order := 99]

############################################################
# 4. Module and trait order
############################################################

module_order_dt <- unique(
  effects[, .(
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    module_type,
    is_mixed_module
  )]
)

setorder(module_order_dt, chr_num, region_start_cm, region_end_cm)

module_order_dt[, module_label := paste0(
  cluster_id,
  " | Chr ", chr,
  ": ", round(region_start_cm, 1),
  "-", round(region_end_cm, 1), " cM"
)]

module_label_key <- module_order_dt[, .(cluster_id, module_label)]

trait_order_dt <- unique(
  effects[, .(
    raw_trait,
    trait_class,
    class_order
  )]
)

setorder(trait_order_dt, class_order, raw_trait)
trait_order <- trait_order_dt$raw_trait

effects <- merge(
  effects,
  module_label_key,
  by = "cluster_id",
  all.x = TRUE
)

effects[, module_label := factor(
  module_label,
  levels = rev(module_order_dt$module_label)
)]

effects[, raw_trait := factor(
  raw_trait,
  levels = trait_order
)]

effects[, trait_class := factor(
  trait_class,
  levels = c(
    "herbivore_pressure",
    "damage",
    "resistance",
    "chemistry",
    "growth_height",
    "fitness",
    "other"
  )
)]

############################################################
# 5. Save ranked effect-size table
############################################################

ranked_effects <- copy(effects)
ranked_effects[, abs_BB_minus_AA_z := abs(BB_minus_AA_z)]
setorder(ranked_effects, -abs_BB_minus_AA_z)

fwrite(
  ranked_effects,
  file.path(OUTDIR, "STEP5_ranked_effect_sizes_by_abs_BB_minus_AA_z.csv")
)

############################################################
# 6. Plot function
############################################################

plot_effect_heatmap <- function(dt, title, subtitle, outfile_prefix) {
  
  if (nrow(dt) == 0) {
    warning("No data available for: ", outfile_prefix)
    return(NULL)
  }
  
  n_modules <- uniqueN(dt$module_label)
  n_traits <- uniqueN(dt$raw_trait)
  
  fig_width <- max(11, 0.35 * n_traits + 5)
  fig_height <- max(6, 0.35 * n_modules + 3)
  
  p <- ggplot(
    dt,
    aes(
      x = raw_trait,
      y = module_label,
      fill = BB_minus_AA_z
    )
  ) +
    
    geom_tile(
      color = "grey82",
      linewidth = 0.25
    ) +
    
    geom_text(
      aes(label = ifelse(
        is.na(BB_minus_AA_z),
        "",
        sprintf("%.2f", BB_minus_AA_z)
      )),
      size = 2.4,
      color = "black"
    ) +
    
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      na.value = "grey92",
      name = "BB - AA\nstandardized\neffect"
    ) +
    
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 8.2
      ),
      axis.text.y = element_text(
        face = "bold",
        size = 8.5
      ),
      panel.grid = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.position = "right",
      plot.margin = margin(10, 10, 10, 10)
    )
  
  ggsave(
    filename = file.path(OUTDIR, paste0(outfile_prefix, ".pdf")),
    plot = p,
    width = fig_width,
    height = fig_height,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(OUTDIR, paste0(outfile_prefix, ".png")),
    plot = p,
    width = fig_width,
    height = fig_height,
    dpi = 400,
    limitsize = FALSE
  )
  
  return(p)
}

############################################################
# 7. Heatmap 1: all modules
############################################################

p_all <- plot_effect_heatmap(
  dt = effects,
  title = "Allelic effect direction across top-LOD QTL modules",
  subtitle = "Cell values are standardized BB - AA effects; red means BB higher, blue means BB lower",
  outfile_prefix = "STEP5_effect_size_heatmap_ALL_modules_BB_minus_AA_z"
)

############################################################
# 8. Heatmap 2: mixed herbivore-plant modules only
############################################################

effects_mixed <- effects[is_mixed_module == TRUE]

p_mixed <- plot_effect_heatmap(
  dt = effects_mixed,
  title = "Allelic effect direction in mixed herbivore-plant QTL modules",
  subtitle = "Only modules containing both herbivore and plant traits are shown",
  outfile_prefix = "STEP5_effect_size_heatmap_MIXED_herbivore_plant_modules_BB_minus_AA_z"
)

############################################################
# 9. Safe helper functions for max/min
############################################################

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  min(x)
}

safe_which_max_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  as.character(trait[ok][which.max(effect[ok])])
}

safe_which_min_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  as.character(trait[ok][which.min(effect[ok])])
}

safe_which_abs_trait <- function(effect, trait) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_character_)
  as.character(trait[ok][which.max(abs(effect[ok]))])
}

safe_which_abs_effect <- function(effect) {
  ok <- is.finite(effect)
  if (!any(ok)) return(NA_real_)
  effect[ok][which.max(abs(effect[ok]))]
}

############################################################
# 10. Direction summary table
############################################################

direction_by_module <- effects[
  ,
  .(
    n_traits = .N,
    n_traits_with_nonmissing_effect = sum(is.finite(BB_minus_AA_z)),
    n_BB_higher = sum(BB_minus_AA_z > 0, na.rm = TRUE),
    n_BB_lower = sum(BB_minus_AA_z < 0, na.rm = TRUE),
    
    strongest_positive_trait = safe_which_max_trait(BB_minus_AA_z, raw_trait),
    strongest_positive_effect = safe_max(BB_minus_AA_z),
    
    strongest_negative_trait = safe_which_min_trait(BB_minus_AA_z, raw_trait),
    strongest_negative_effect = safe_min(BB_minus_AA_z),
    
    strongest_absolute_trait = safe_which_abs_trait(BB_minus_AA_z, raw_trait),
    strongest_absolute_effect = safe_which_abs_effect(BB_minus_AA_z)
  ),
  by = .(
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    module_type,
    is_mixed_module
  )
]

# FIXED: setorder uses real column chr_num, not as.numeric(chr)
setorder(direction_by_module, chr_num, region_start_cm, cluster_id)

fwrite(
  direction_by_module,
  file.path(OUTDIR, "STEP5_direction_summary_by_module.csv")
)

############################################################
# 11. Summary
############################################################

step5_summary <- data.table(
  item = c(
    "n_effect_rows",
    "n_modules",
    "n_traits",
    "n_mixed_module_effect_rows",
    "n_mixed_modules",
    "n_nonmissing_effects",
    "largest_positive_BB_minus_AA_z",
    "largest_negative_BB_minus_AA_z"
  ),
  value = c(
    nrow(effects),
    uniqueN(effects$cluster_id),
    uniqueN(effects$raw_trait),
    nrow(effects_mixed),
    uniqueN(effects_mixed$cluster_id),
    sum(is.finite(effects$BB_minus_AA_z)),
    safe_max(effects$BB_minus_AA_z),
    safe_min(effects$BB_minus_AA_z)
  )
)

fwrite(
  step5_summary,
  file.path(OUTDIR, "STEP5_summary.csv")
)

cat("\nSTEP 5 summary:\n")
print(step5_summary)

cat("\n############################################################\n")
cat("STEP 5 FINISHED.\n")
cat("Effect-size heatmaps were created.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")