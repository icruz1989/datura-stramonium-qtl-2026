############################################################
# Supplementary figure:
# One genome-wide plot with ONLY the top LOD peak per trait
#
# Purpose:
#   - Read top_LOD_position_per_quantitative_trait.csv
#   - Read top_LOD_position_per_selected_herbivore_trait.csv
#   - Combine all traits
#   - Plot one point per trait:
#       x = genome position
#       y = top LOD score
#       color = trait class
#       shape = QTL source
#       label = peak ID or trait name
#
# This script DOES NOT rerun QTL mapping.
############################################################

required_pkgs <- c("data.table", "ggplot2")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

# ggrepel is optional but strongly recommended for labels
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  install.packages("ggrepel")
}

library(data.table)
library(ggplot2)
library(ggrepel)

############################################################
# 1. Paths
############################################################

ROOT_DIR <- getwd()

OUTDIR <- file.path(
  ROOT_DIR,
  "Supplementary_TOP_LOD_peak_plot_all_traits"
)

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# Main plant-trait top-LOD file
PLANT_TOPLOD_CANDIDATES <- c(
  file.path(
    ROOT_DIR,
    "QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED",
    "05_peak_tables",
    "top_LOD_position_per_quantitative_trait.csv"
  ),
  file.path(
    ROOT_DIR,
    "QTL2_TEO_LMM_RESULTS_FIXED_marker_names",
    "05_peak_tables",
    "top_LOD_position_per_quantitative_trait.csv"
  ),
  file.path(ROOT_DIR, "top_LOD_position_per_quantitative_trait.csv")
)

# Selected herbivore-pressure top-LOD file
HERB_TOPLOD_CANDIDATES <- c(
  file.path(
    ROOT_DIR,
    "QTL2_TEO_HERBIVORE_PRESSURE_SELECTED_LMM_LOCO",
    "05_peak_tables",
    "top_LOD_position_per_selected_herbivore_trait.csv"
  ),
  file.path(ROOT_DIR, "top_LOD_position_per_selected_herbivore_trait.csv"),
  file.path(ROOT_DIR, "top_LOD_position_per_herbivore_trait.csv")
)

# Genetic map file, used only to calculate chromosome lengths
GMAP_CANDIDATES <- c(
  file.path(ROOT_DIR, "gen_map_markerNames_SAFE_for_Rqtl2.csv"),
  file.path(ROOT_DIR, "gen_map.csv"),
  file.path(
    ROOT_DIR,
    "QTL2_TEO_ADVANCED_LMM_EFFECTS_MARKER_ASSOC_FIXED",
    "01_qtl2_input_files",
    "genetic_map_TEO_markerQC_SAFE_for_Rqtl2.csv"
  )
)

PLANT_TOPLOD_FILE <- PLANT_TOPLOD_CANDIDATES[file.exists(PLANT_TOPLOD_CANDIDATES)][1]
HERB_TOPLOD_FILE  <- HERB_TOPLOD_CANDIDATES[file.exists(HERB_TOPLOD_CANDIDATES)][1]
GMAP_FILE         <- GMAP_CANDIDATES[file.exists(GMAP_CANDIDATES)][1]

############################################################
# 2. User settings
############################################################

CHR_ORDER <- as.character(1:12)
CHR_GAP_CM <- 8

MAKE_PEAK_ID_LABEL_PLOT <- TRUE
MAKE_RAW_TRAIT_LABEL_PLOT <- TRUE
MAKE_RAW_TRAIT_LEGEND_PLOT <- TRUE
MAKE_FACET_BY_CHROMOSOME_PLOT <- TRUE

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

wrap_text <- function(x, width = 28) {
  vapply(
    x,
    function(z) {
      if (is.na(z) || z == "") return("")
      paste(strwrap(z, width = width), collapse = "\n")
    },
    character(1)
  )
}

find_column <- function(dt, candidates) {
  nms <- names(dt)
  lower <- tolower(nms)
  hit <- nms[lower %in% tolower(candidates)][1]
  if (is.na(hit)) return(NA_character_)
  hit
}

standardize_toplod_table <- function(file, source_label) {
  
  dt <- fread(file, data.table = TRUE)
  
  trait_col <- find_column(dt, c("lodcolumn", "trait", "raw_trait", "phenotype"))
  chr_col   <- find_column(dt, c("chr", "chromosome", "chrom"))
  pos_col   <- find_column(dt, c("pos", "position", "cm", "genetic_position", "gpos"))
  lod_col   <- find_column(dt, c("lod", "lod_score", "max_lod"))
  
  if (is.na(trait_col)) stop("Could not find trait column in: ", file)
  if (is.na(chr_col))   stop("Could not find chromosome column in: ", file)
  if (is.na(pos_col))   stop("Could not find position column in: ", file)
  if (is.na(lod_col))   stop("Could not find LOD column in: ", file)
  
  out <- dt[
    ,
    .(
      raw_trait = as.character(get(trait_col)),
      chr = as.character(get(chr_col)),
      pos_cm = suppressWarnings(as.numeric(get(pos_col))),
      lod = suppressWarnings(as.numeric(get(lod_col)))
    )
  ]
  
  out[, qtl_source := source_label]
  out[, input_file := file]
  
  out <- out[
    !is.na(raw_trait) &
      raw_trait != "" &
      !is.na(chr) &
      is.finite(pos_cm) &
      is.finite(lod)
  ]
  
  out[]
}

classify_trait <- function(x) {
  
  x0 <- tolower(as.character(x))
  
  # Herbivore pressure first, so "adult_ts_fruits" is herbivore, not fitness
  out <- fifelse(
    grepl("herbivore|adult|larva|cluster|lema|epitrix|trichobaris", x0),
    "herbivore_pressure",
    fifelse(
      grepl("^dam|damage", x0),
      "damage",
      fifelse(
        grepl("^r[0-9]+|resistance", x0),
        "resistance",
        fifelse(
          grepl(
            "alkaloid|atropine|anisodamine|scopolamine|pyrroline|tropane|hydroxy|tigloyloxy|phenylacetaldehyde|triterpenoid|ratio",
            x0
          ),
          "chemistry",
          fifelse(
            grepl("height|alt|rgr|growth|slope", x0),
            "growth_height",
            fifelse(
              grepl("fitness|wi_|seed|seeds|fecundity|survival|fruit|fruits", x0),
              "fitness",
              "other"
            )
          )
        )
      )
    )
  )
  
  out
}

make_pretty_trait_label <- function(x) {
  
  y <- as.character(x)
  
  y <- gsub("^log1p_", "", y)
  y <- gsub("_logit$", "", y)
  y <- gsub("_zmean$", "", y)
  y <- gsub("_", " ", y)
  
  y <- gsub("adult ld", "Adult Lema damage survey", y, ignore.case = TRUE)
  y <- gsub("adult ep", "Adult Epitrix", y, ignore.case = TRUE)
  y <- gsub("adult ts", "Adult Trichobaris", y, ignore.case = TRUE)
  y <- gsub("larva ld", "Larvae Lema", y, ignore.case = TRUE)
  y <- gsub("cluster ld", "Cluster Lema", y, ignore.case = TRUE)
  
  y <- gsub("dam([0-9]+)", "Damage S\\1", y, ignore.case = TRUE)
  y <- gsub("r([0-9]+)", "Resistance S\\1", y, ignore.case = TRUE)
  
  y <- gsub("ratio ", "", y, ignore.case = TRUE)
  y <- gsub("tot ratio alkaloids", "Total alkaloids", y, ignore.case = TRUE)
  y <- gsub("wi fitness", "Relative fitness", y, ignore.case = TRUE)
  y <- gsub("wi fitness log1p", "Relative fitness", y, ignore.case = TRUE)
  
  y
}

read_genetic_map <- function(file) {
  
  if (is.na(file) || !file.exists(file)) return(NULL)
  
  dt <- fread(file, data.table = TRUE)
  
  chr_col <- find_column(dt, c("chr", "chromosome", "chrom"))
  pos_col <- find_column(dt, c("pos", "position", "cm", "genetic_position", "gpos", "map"))
  
  if (is.na(chr_col) || is.na(pos_col)) return(NULL)
  
  out <- dt[
    ,
    .(
      chr = as.character(get(chr_col)),
      pos_cm = suppressWarnings(as.numeric(get(pos_col)))
    )
  ]
  
  out <- out[!is.na(chr) & is.finite(pos_cm)]
  out[]
}

############################################################
# 4. File check
############################################################

file_check <- data.table(
  file_type = c("plant_topLOD", "herbivore_topLOD", "genetic_map"),
  file = c(PLANT_TOPLOD_FILE, HERB_TOPLOD_FILE, GMAP_FILE),
  exists = c(
    !is.na(PLANT_TOPLOD_FILE) && file.exists(PLANT_TOPLOD_FILE),
    !is.na(HERB_TOPLOD_FILE) && file.exists(HERB_TOPLOD_FILE),
    !is.na(GMAP_FILE) && file.exists(GMAP_FILE)
  )
)

file_check[, status := fifelse(exists, "OK", "MISSING")]

fwrite(
  file_check,
  file.path(OUTDIR, "SUPP_TOP_LOD_peak_plot_file_check.csv")
)

cat("\nFile check:\n")
print(file_check)

if (is.na(PLANT_TOPLOD_FILE) || !file.exists(PLANT_TOPLOD_FILE)) {
  stop("Could not find the plant-trait top-LOD file.")
}

if (is.na(HERB_TOPLOD_FILE) || !file.exists(HERB_TOPLOD_FILE)) {
  stop("Could not find the herbivore-pressure top-LOD file.")
}

############################################################
# 5. Read and combine top-LOD tables
############################################################

plant_top <- standardize_toplod_table(
  file = PLANT_TOPLOD_FILE,
  source_label = "Plant-trait QTL pipeline"
)

herb_top <- standardize_toplod_table(
  file = HERB_TOPLOD_FILE,
  source_label = "Herbivore-pressure QTL pipeline"
)

top_all <- rbindlist(
  list(plant_top, herb_top),
  fill = TRUE
)

# Remove accidental exact duplicates
top_all <- unique(
  top_all,
  by = c("raw_trait", "chr", "pos_cm", "lod", "qtl_source")
)

top_all[, trait_class := classify_trait(raw_trait)]
top_all[, pretty_trait := make_pretty_trait_label(raw_trait)]

top_all[, trait_class := factor(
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

top_all[, trait_class_label := fifelse(
  trait_class == "herbivore_pressure", "Herbivore pressure",
  fifelse(
    trait_class == "damage", "Damage",
    fifelse(
      trait_class == "resistance", "Resistance",
      fifelse(
        trait_class == "chemistry", "Chemistry",
        fifelse(
          trait_class == "growth_height", "Growth / height",
          fifelse(
            trait_class == "fitness", "Fitness",
            "Other"
          )
        )
      )
    )
  )
)]

top_all[, chr := as.character(chr)]
top_all[, chr_num := match(chr, CHR_ORDER)]

# Keep expected chromosomes first; if any unexpected chromosome exists, put it after
if (any(is.na(top_all$chr_num))) {
  extra_chr <- sort(unique(top_all$chr[is.na(chr_num)]))
  extra_map <- data.table(
    chr = extra_chr,
    chr_num_extra = length(CHR_ORDER) + seq_along(extra_chr)
  )
  top_all <- merge(top_all, extra_map, by = "chr", all.x = TRUE)
  top_all[is.na(chr_num), chr_num := chr_num_extra]
  top_all[, chr_num_extra := NULL]
}

setorder(top_all, chr_num, pos_cm, trait_class, raw_trait)

top_all[, peak_id := sprintf("P%02d", seq_len(.N))]
top_all[, peak_label := paste0(peak_id, ": ", pretty_trait)]
top_all[, raw_trait_label_wrapped := wrap_text(raw_trait, width = 22)]
top_all[, pretty_trait_label_wrapped := wrap_text(pretty_trait, width = 22)]

############################################################
# 6. Chromosome lengths and cumulative genome positions
############################################################

gmap <- read_genetic_map(GMAP_FILE)

if (!is.null(gmap) && nrow(gmap) > 0) {
  
  chr_lengths <- gmap[
    ,
    .(
      chr_length_cm = max(pos_cm, na.rm = TRUE)
    ),
    by = chr
  ]
  
} else {
  
  warning("No usable genetic map found. Chromosome lengths will be estimated from top-LOD positions.")
  
  chr_lengths <- top_all[
    ,
    .(
      chr_length_cm = max(pos_cm, na.rm = TRUE) + 10
    ),
    by = chr
  ]
}

chr_lengths[, chr_num := match(chr, CHR_ORDER)]

if (any(is.na(chr_lengths$chr_num))) {
  extra_chr <- sort(unique(chr_lengths$chr[is.na(chr_num)]))
  extra_map <- data.table(
    chr = extra_chr,
    chr_num_extra = length(CHR_ORDER) + seq_along(extra_chr)
  )
  chr_lengths <- merge(chr_lengths, extra_map, by = "chr", all.x = TRUE)
  chr_lengths[is.na(chr_num), chr_num := chr_num_extra]
  chr_lengths[, chr_num_extra := NULL]
}

# Make sure chromosomes present in peak table are included
missing_chr_lengths <- setdiff(unique(top_all$chr), chr_lengths$chr)
if (length(missing_chr_lengths) > 0) {
  add_chr <- top_all[
    chr %in% missing_chr_lengths,
    .(
      chr_length_cm = max(pos_cm, na.rm = TRUE) + 10
    ),
    by = chr
  ]
  add_chr[, chr_num := match(chr, CHR_ORDER)]
  chr_lengths <- rbind(chr_lengths, add_chr, fill = TRUE)
}

setorder(chr_lengths, chr_num)

chr_lengths[, chr_offset := shift(
  cumsum(chr_length_cm + CHR_GAP_CM),
  fill = 0
)]

chr_lengths[, chr_mid := chr_offset + chr_length_cm / 2]
chr_lengths[, chr_end := chr_offset + chr_length_cm]

top_all <- merge(
  top_all,
  chr_lengths[, .(chr, chr_offset, chr_length_cm, chr_mid, chr_end)],
  by = "chr",
  all.x = TRUE
)

top_all[, cumulative_pos_cm := chr_offset + pos_cm]

setorder(top_all, chr_num, pos_cm, trait_class, raw_trait)

############################################################
# 7. Save combined top-LOD peak table
############################################################

top_all_export <- top_all[
  ,
  .(
    peak_id,
    raw_trait,
    pretty_trait,
    trait_class = as.character(trait_class),
    trait_class_label,
    qtl_source,
    chr,
    pos_cm,
    cumulative_pos_cm,
    lod,
    input_file
  )
]

fwrite(
  top_all_export,
  file.path(OUTDIR, "SUPP_TOP_LOD_peaks_all_traits_KEY.csv")
)

trait_class_summary <- top_all[
  ,
  .(
    n_traits = .N,
    traits = safe_paste(raw_trait),
    max_lod = max(lod, na.rm = TRUE),
    trait_with_max_lod = raw_trait[which.max(lod)]
  ),
  by = .(trait_class, trait_class_label)
]

fwrite(
  trait_class_summary,
  file.path(OUTDIR, "SUPP_TOP_LOD_peaks_trait_class_summary.csv")
)

############################################################
# 8. Plot settings
############################################################

trait_class_colors <- c(
  "herbivore_pressure" = "#009E73",
  "damage"             = "#D55E00",
  "resistance"         = "#0072B2",
  "chemistry"          = "#CC79A7",
  "growth_height"      = "#E69F00",
  "fitness"            = "#000000",
  "other"              = "#999999"
)

names(trait_class_colors) <- c(
  "herbivore_pressure",
  "damage",
  "resistance",
  "chemistry",
  "growth_height",
  "fitness",
  "other"
)

source_shapes <- c(
  "Plant-trait QTL pipeline" = 21,
  "Herbivore-pressure QTL pipeline" = 24
)

chr_bg <- copy(chr_lengths)
chr_bg[, shade := ifelse(chr_num %% 2 == 0, "even", "odd")]

ymax <- max(top_all$lod, na.rm = TRUE)
y_upper <- ymax + max(0.5, ymax * 0.15)

base_peak_plot <- function(label_type = c("peak_id", "raw_trait", "none"),
                           color_by = c("trait_class", "raw_trait")) {
  
  label_type <- match.arg(label_type)
  color_by <- match.arg(color_by)
  
  p <- ggplot() +
    
    geom_rect(
      data = chr_bg[shade == "odd"],
      aes(
        xmin = chr_offset,
        xmax = chr_end,
        ymin = -Inf,
        ymax = Inf
      ),
      inherit.aes = FALSE,
      fill = "grey95",
      color = NA
    ) +
    
    geom_rect(
      data = chr_bg[shade == "even"],
      aes(
        xmin = chr_offset,
        xmax = chr_end,
        ymin = -Inf,
        ymax = Inf
      ),
      inherit.aes = FALSE,
      fill = "grey88",
      alpha = 0.55,
      color = NA
    )
  
  if (color_by == "trait_class") {
    
    p <- p +
      geom_segment(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          xend = cumulative_pos_cm,
          y = 0,
          yend = lod,
          color = trait_class
        ),
        linewidth = 0.35,
        alpha = 0.45
      ) +
      
      geom_point(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          y = lod,
          color = trait_class,
          fill = trait_class,
          shape = qtl_source,
          size = lod
        ),
        stroke = 0.35,
        alpha = 0.92
      ) +
      
      scale_color_manual(
        values = trait_class_colors,
        name = "Trait class",
        labels = c(
          "Herbivore pressure",
          "Damage",
          "Resistance",
          "Chemistry",
          "Growth / height",
          "Fitness",
          "Other"
        ),
        drop = FALSE
      ) +
      
      scale_fill_manual(
        values = trait_class_colors,
        name = "Trait class",
        labels = c(
          "Herbivore pressure",
          "Damage",
          "Resistance",
          "Chemistry",
          "Growth / height",
          "Fitness",
          "Other"
        ),
        drop = FALSE
      )
    
  } else {
    
    # Many colors, one per raw trait.
    raw_traits <- sort(unique(top_all$raw_trait))
    raw_cols <- grDevices::hcl.colors(length(raw_traits), palette = "Dynamic")
    names(raw_cols) <- raw_traits
    
    p <- p +
      geom_segment(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          xend = cumulative_pos_cm,
          y = 0,
          yend = lod,
          color = raw_trait
        ),
        linewidth = 0.30,
        alpha = 0.40
      ) +
      
      geom_point(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          y = lod,
          color = raw_trait,
          shape = qtl_source,
          size = lod
        ),
        stroke = 0.35,
        alpha = 0.92
      ) +
      
      scale_color_manual(
        values = raw_cols,
        name = "Trait"
      )
  }
  
  p <- p +
    scale_shape_manual(
      values = source_shapes,
      name = "QTL source"
    ) +
    
    scale_size_continuous(
      range = c(2.4, 6.5),
      name = "Top LOD"
    ) +
    
    scale_x_continuous(
      breaks = chr_lengths$chr_mid,
      labels = paste0("Chr ", chr_lengths$chr),
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    
    coord_cartesian(
      ylim = c(0, y_upper),
      clip = "off"
    ) +
    
    labs(
      title = "Top-LOD QTL peaks across all traits",
      subtitle = "One point represents the maximum LOD position for one trait; full LOD curves are not shown",
      x = "Chromosome",
      y = "Top LOD score"
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10.5),
      axis.text.x = element_text(face = "bold", angle = 0, vjust = 0.5),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey88", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 20, 10, 10)
    )
  
  if (label_type == "peak_id") {
    p <- p +
      ggrepel::geom_text_repel(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          y = lod,
          label = peak_id,
          color = trait_class
        ),
        size = 2.8,
        max.overlaps = Inf,
        box.padding = 0.25,
        point.padding = 0.15,
        segment.alpha = 0.35,
        show.legend = FALSE
      )
  }
  
  if (label_type == "raw_trait") {
    p <- p +
      ggrepel::geom_text_repel(
        data = top_all,
        aes(
          x = cumulative_pos_cm,
          y = lod,
          label = pretty_trait,
          color = trait_class
        ),
        size = 2.25,
        max.overlaps = Inf,
        box.padding = 0.25,
        point.padding = 0.15,
        segment.alpha = 0.35,
        show.legend = FALSE
      )
  }
  
  p
}

############################################################
# 9. Plot 1: clean version with peak IDs
############################################################

if (MAKE_PEAK_ID_LABEL_PLOT) {
  
  p_peak_id <- base_peak_plot(
    label_type = "peak_id",
    color_by = "trait_class"
  ) +
    labs(
      caption = "Peak IDs are defined in SUPP_TOP_LOD_peaks_all_traits_KEY.csv."
    )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_PEAK_ID_labels.pdf"),
    plot = p_peak_id,
    width = 15,
    height = 8.5,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_PEAK_ID_labels.png"),
    plot = p_peak_id,
    width = 15,
    height = 8.5,
    dpi = 400,
    limitsize = FALSE
  )
}

############################################################
# 10. Plot 2: raw trait labels directly on the plot
############################################################

if (MAKE_RAW_TRAIT_LABEL_PLOT) {
  
  p_raw_labels <- base_peak_plot(
    label_type = "raw_trait",
    color_by = "trait_class"
  ) +
    labs(
      caption = "Labels show trait names. Use the peak-ID version if this plot is too crowded."
    )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_RAW_TRAIT_labels.pdf"),
    plot = p_raw_labels,
    width = 18,
    height = 11,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_RAW_TRAIT_labels.png"),
    plot = p_raw_labels,
    width = 18,
    height = 11,
    dpi = 400,
    limitsize = FALSE
  )
}

############################################################
# 11. Plot 3: one color per raw trait with full trait legend
############################################################

if (MAKE_RAW_TRAIT_LEGEND_PLOT) {
  
  p_trait_legend <- base_peak_plot(
    label_type = "none",
    color_by = "raw_trait"
  ) +
    guides(
      color = guide_legend(
        ncol = 1,
        override.aes = list(size = 3)
      )
    ) +
    theme(
      legend.position = "right",
      legend.text = element_text(size = 6.2)
    ) +
    labs(
      caption = "This version uses one color per trait; the legend can be large but is useful as a supplementary figure."
    )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_RAW_TRAIT_legend.pdf"),
    plot = p_trait_legend,
    width = 20,
    height = 14,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_RAW_TRAIT_legend.png"),
    plot = p_trait_legend,
    width = 20,
    height = 14,
    dpi = 400,
    limitsize = FALSE
  )
}

############################################################
# 12. Plot 4: faceted by chromosome, easier to inspect labels
############################################################

if (MAKE_FACET_BY_CHROMOSOME_PLOT) {
  
  top_all[, chr_label := factor(
    paste0("Chr ", chr),
    levels = paste0("Chr ", chr_lengths$chr)
  )]
  
  p_facet <- ggplot(
    top_all,
    aes(
      x = pos_cm,
      y = lod,
      color = trait_class,
      fill = trait_class,
      shape = qtl_source,
      size = lod
    )
  ) +
    
    geom_segment(
      aes(
        x = pos_cm,
        xend = pos_cm,
        y = 0,
        yend = lod,
        color = trait_class
      ),
      linewidth = 0.35,
      alpha = 0.45
    ) +
    
    geom_point(
      stroke = 0.35,
      alpha = 0.92
    ) +
    
    ggrepel::geom_text_repel(
      aes(label = peak_id),
      size = 2.6,
      max.overlaps = Inf,
      box.padding = 0.20,
      point.padding = 0.12,
      segment.alpha = 0.30,
      show.legend = FALSE
    ) +
    
    facet_wrap(
      ~ chr_label,
      scales = "free_x",
      ncol = 3
    ) +
    
    scale_color_manual(
      values = trait_class_colors,
      name = "Trait class",
      labels = c(
        "Herbivore pressure",
        "Damage",
        "Resistance",
        "Chemistry",
        "Growth / height",
        "Fitness",
        "Other"
      ),
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = trait_class_colors,
      name = "Trait class",
      labels = c(
        "Herbivore pressure",
        "Damage",
        "Resistance",
        "Chemistry",
        "Growth / height",
        "Fitness",
        "Other"
      ),
      drop = FALSE
    ) +
    
    scale_shape_manual(
      values = source_shapes,
      name = "QTL source"
    ) +
    
    scale_size_continuous(
      range = c(2.2, 5.5),
      name = "Top LOD"
    ) +
    
    labs(
      title = "Top-LOD QTL peaks across all traits",
      subtitle = "Faceted chromosome view; one point represents the maximum LOD position for one trait",
      x = "Genetic position within chromosome (cM)",
      y = "Top LOD score",
      caption = "Peak IDs are defined in SUPP_TOP_LOD_peaks_all_traits_KEY.csv."
    ) +
    
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10.5),
      strip.text = element_text(face = "bold"),
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      panel.grid.major.y = element_line(color = "grey88", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_FACET_by_chromosome.pdf"),
    plot = p_facet,
    width = 15,
    height = 12,
    limitsize = FALSE
  )
  
  ggsave(
    filename = file.path(OUTDIR, "SuppFig_TOP_LOD_peaks_all_traits_FACET_by_chromosome.png"),
    plot = p_facet,
    width = 15,
    height = 12,
    dpi = 400,
    limitsize = FALSE
  )
}

############################################################
# 13. Summary
############################################################

summary_dt <- data.table(
  item = c(
    "plant_topLOD_file",
    "herbivore_topLOD_file",
    "genetic_map_file",
    "n_total_top_peaks",
    "n_plant_trait_top_peaks",
    "n_herbivore_trait_top_peaks",
    "n_trait_classes",
    "max_lod",
    "trait_with_max_lod",
    "output_folder"
  ),
  value = c(
    PLANT_TOPLOD_FILE,
    HERB_TOPLOD_FILE,
    ifelse(is.na(GMAP_FILE), "not_found", GMAP_FILE),
    nrow(top_all),
    sum(top_all$qtl_source == "Plant-trait QTL pipeline"),
    sum(top_all$qtl_source == "Herbivore-pressure QTL pipeline"),
    uniqueN(top_all$trait_class),
    max(top_all$lod, na.rm = TRUE),
    top_all$raw_trait[which.max(top_all$lod)],
    OUTDIR
  )
)

fwrite(
  summary_dt,
  file.path(OUTDIR, "SUPP_TOP_LOD_peak_plot_summary.csv")
)

cat("\nSummary:\n")
print(summary_dt)

cat("\nTrait-class summary:\n")
print(trait_class_summary)

cat("\n############################################################\n")
cat("Supplementary top-LOD peak plot finished.\n")
cat("No QTL analyses were rerun.\n")
cat("Output folder:\n")
cat(OUTDIR, "\n")
cat("############################################################\n")
