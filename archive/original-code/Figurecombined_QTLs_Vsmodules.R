############################################################
# 13. ADDITIONAL FIGURES:
# Trait-class module map + full module composition panel
#
# This block adds:
#   Figure1C: trait-class-colored module map
#   Figure1D: module composition panel for ALL TOPREGIONs
#   Figure1E: combined Panel A + Panel B
#
# Requirements:
#   This block assumes the previous script already created:
#     modules
#     members
#     chr_lengths
#     OUTDIR
############################################################

extra_pkgs <- c("patchwork")
for (pkg in extra_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(patchwork)

############################################################
# 13.1 Manual colors for trait classes and module type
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

module_type_fills <- c(
  "Herbivore only"        = "#B7E4B2",
  "Mixed herbivore–plant" = "#8E44AD",
  "Plant only"            = "#D0D0D0"
)

############################################################
# 13.2 Rebuild module type safely
############################################################

modules_for_class <- copy(modules)

modules_for_class[, module_type := fifelse(
  !is.na(n_herbivore_traits) & !is.na(n_plant_traits) &
    n_herbivore_traits > 0 & n_plant_traits > 0,
  "Mixed herbivore–plant",
  fifelse(!is.na(n_herbivore_traits) & n_herbivore_traits > 0 &
            (is.na(n_plant_traits) | n_plant_traits == 0),
          "Herbivore only",
          "Plant only")
)]

modules_for_class[, module_type := factor(
  module_type,
  levels = c("Herbivore only", "Mixed herbivore–plant", "Plant only")
)]

############################################################
# 13.3 Prepare member points colored by TRAIT CLASS
############################################################

members_class <- copy(members)

members_class[, raw_trait_chr := as.character(raw_trait)]
members_class[, trait_class := classify_trait(raw_trait_chr)]

members_class[, trait_class := factor(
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

# Small offsets so points inside the same module do not fully overlap
class_offsets <- unique(members_class[, .(cluster_id, raw_trait_chr, trait_class)])
setorder(class_offsets, cluster_id, trait_class, raw_trait_chr)

class_offsets[, n_traits_cluster := .N, by = cluster_id]
class_offsets[, trait_index := seq_len(.N), by = cluster_id]
class_offsets[, y_offset := ifelse(
  n_traits_cluster == 1,
  0,
  seq(-0.18, 0.18, length.out = n_traits_cluster)
), by = cluster_id]

members_class <- merge(
  members_class,
  class_offsets[, .(cluster_id, raw_trait_chr, y_offset)],
  by = c("cluster_id", "raw_trait_chr"),
  all.x = TRUE
)

members_class[, y_point := chr_num + y_offset]

############################################################
# 13.4 Figure1C: trait-class map
############################################################

p_C_traitclass <- ggplot() +
  
  geom_segment(
    data = chr_lengths,
    aes(
      x = 0,
      xend = chr_length_cm,
      y = chr_num,
      yend = chr_num
    ),
    linewidth = 1.25,
    color = "grey72",
    lineend = "round"
  ) +
  
  geom_rect(
    data = modules_for_class,
    aes(
      xmin = plot_start_cm,
      xmax = plot_end_cm,
      ymin = chr_num - 0.26,
      ymax = chr_num + 0.26,
      fill = module_type
    ),
    color = "black",
    linewidth = 0.25,
    alpha = 0.90
  ) +
  
  geom_point(
    data = members_class,
    aes(
      x = pos_cm,
      y = y_point,
      color = trait_class
    ),
    size = 3.0,
    alpha = 0.95
  ) +
  
  scale_y_reverse(
    breaks = chr_lengths$chr_num,
    labels = paste0("Chr ", chr_lengths$chr),
    expand = expansion(mult = c(0.05, 0.08))
  ) +
  
  scale_x_continuous(
    name = "Genetic position (cM)",
    expand = expansion(mult = c(0.01, 0.04))
  ) +
  
  scale_fill_manual(
    values = module_type_fills,
    name = "Module type",
    drop = FALSE
  ) +
  
  scale_color_manual(
    values = trait_class_colors,
    name = "Trait class",
    drop = FALSE
  ) +
  
  labs(
    title = "Top-LOD QTL modules across traits",
    subtitle = "Rectangles show genomic modules; points show top-LOD traits colored by trait class",
    y = NULL
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    axis.text.y = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor.x = element_blank()
  )

ggsave(
  filename = file.path(OUTDIR, "Figure1C_ALL_TOPLOD_modules_TRAIT_CLASS_colors.pdf"),
  plot = p_C_traitclass,
  width = 13.5,
  height = 8.5
)

ggsave(
  filename = file.path(OUTDIR, "Figure1C_ALL_TOPLOD_modules_TRAIT_CLASS_colors.png"),
  plot = p_C_traitclass,
  width = 13.5,
  height = 8.5,
  dpi = 400
)

############################################################
# 13.5 Build full module composition table for ALL TOPREGIONs
############################################################

members_for_table <- copy(members)

members_for_table[, raw_trait_chr := as.character(raw_trait)]
members_for_table[, trait_class := classify_trait(raw_trait_chr)]

# Nice class labels for the table
class_label_key <- c(
  "herbivore_pressure" = "Herbivore pressure",
  "damage"             = "Damage",
  "resistance"         = "Resistance",
  "chemistry"          = "Chemistry",
  "growth_height"      = "Growth / height",
  "fitness"            = "Fitness",
  "other"              = "Other"
)

members_for_table[, trait_class_label := class_label_key[trait_class]]
members_for_table[is.na(trait_class_label), trait_class_label := "Other"]

# Order modules by chromosome and position
module_order_table <- unique(
  modules_for_class[, .(
    cluster_id,
    chr,
    chr_num,
    region_start_cm,
    region_end_cm,
    n_total_traits,
    n_herbivore_traits,
    n_plant_traits,
    module_type
  )]
)

setorder(module_order_table, chr_num, region_start_cm, region_end_cm)
module_order <- module_order_table$cluster_id

# Collapse variables by module and trait class
composition_long <- members_for_table[
  ,
  .(
    variables = paste(sort(unique(raw_trait_chr)), collapse = "; ")
  ),
  by = .(cluster_id, trait_class, trait_class_label)
]

# Complete all module x class combinations, so the table has stable columns
all_classes <- data.table(
  trait_class = names(class_label_key),
  trait_class_label = unname(class_label_key)
)

composition_grid <- CJ(
  cluster_id = module_order,
  trait_class = names(class_label_key),
  unique = TRUE
)

composition_grid <- merge(
  composition_grid,
  all_classes,
  by = "trait_class",
  all.x = TRUE
)

composition_long <- merge(
  composition_grid,
  composition_long,
  by = c("cluster_id", "trait_class", "trait_class_label"),
  all.x = TRUE
)

composition_long[is.na(variables), variables := ""]

# Add module coordinates and labels
composition_long <- merge(
  composition_long,
  module_order_table,
  by = "cluster_id",
  all.x = TRUE
)

composition_long[, cluster_id := factor(cluster_id, levels = rev(module_order))]

composition_long[, module_label := paste0(
  as.character(cluster_id),
  "\nChr ", chr, ": ",
  round(region_start_cm, 1), "–", round(region_end_cm, 1), " cM"
)]

module_label_order <- unique(
  composition_long[
    order(factor(cluster_id, levels = rev(module_order))),
    .(cluster_id, module_label)
  ]
)

composition_long[, module_label := factor(
  module_label,
  levels = module_label_order$module_label
)]

# Order trait-class columns
composition_long[, trait_class_label := factor(
  trait_class_label,
  levels = c(
    "Herbivore pressure",
    "Damage",
    "Resistance",
    "Chemistry",
    "Growth / height",
    "Fitness",
    "Other"
  )
)]

# Wrap long variable names for plotting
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

composition_long[, variables_wrapped := wrap_text(variables, width = 30)]

# Save full composition table
fwrite(
  composition_long[
    ,
    .(
      cluster_id = as.character(cluster_id),
      chr,
      region_start_cm,
      region_end_cm,
      module_type,
      trait_class,
      trait_class_label = as.character(trait_class_label),
      variables
    )
  ],
  file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_LONG.csv")
)

# Also save a wide table, easier to inspect
composition_wide <- dcast(
  composition_long,
  cluster_id + chr + region_start_cm + region_end_cm + module_type ~ trait_class_label,
  value.var = "variables"
)

fwrite(
  composition_wide,
  file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_WIDE.csv")
)

############################################################
# 13.6 Figure1D: module composition panel for ALL TOPREGIONs
############################################################

# Dynamic height depending on number of TOPREGIONs
n_modules <- length(module_order)
panel_height <- max(8, 0.55 * n_modules + 2.5)

p_D_composition <- ggplot(
  composition_long,
  aes(
    x = trait_class_label,
    y = module_label
  )
) +
  
  geom_tile(
    aes(fill = trait_class),
    color = "grey80",
    linewidth = 0.25,
    alpha = 0.18
  ) +
  
  geom_text(
    aes(label = variables_wrapped),
    size = 2.35,
    lineheight = 0.88,
    hjust = 0.5,
    vjust = 0.5,
    na.rm = TRUE
  ) +
  
  scale_fill_manual(
    values = trait_class_colors,
    guide = "none"
  ) +
  
  labs(
    title = "Variables contained within each TOPREGION module",
    subtitle = "Rows are top-LOD modules; columns group the exact variables by trait class",
    x = NULL,
    y = NULL
  ) +
  
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      face = "bold",
      size = 9.5
    ),
    axis.text.y = element_text(
      face = "bold",
      size = 8.5
    ),
    panel.grid = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave(
  filename = file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_panel.pdf"),
  plot = p_D_composition,
  width = 16,
  height = panel_height
)

ggsave(
  filename = file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_panel.png"),
  plot = p_D_composition,
  width = 16,
  height = panel_height,
  dpi = 400
)

############################################################
# 13.7 Figure1E: combined figure, Panel A + Panel B
############################################################

# Combined version can be very tall because Panel B includes all TOPREGIONs.
# This is useful as a full figure or supplementary figure.

combined_height <- max(14, panel_height + 7)

p_E_combined <- p_C_traitclass / p_D_composition +
  plot_layout(heights = c(1, 1.45)) +
  plot_annotation(tag_levels = "A")

ggsave(
  filename = file.path(OUTDIR, "Figure1E_COMBINED_trait_class_map_plus_ALL_module_composition.pdf"),
  plot = p_E_combined,
  width = 17,
  height = combined_height,
  limitsize = FALSE
)

ggsave(
  filename = file.path(OUTDIR, "Figure1E_COMBINED_trait_class_map_plus_ALL_module_composition.png"),
  plot = p_E_combined,
  width = 17,
  height = combined_height,
  dpi = 400,
  limitsize = FALSE
)

############################################################
# 14. ADD TRACK VERSION FOR TRAIT-CLASS FIGURE
#
# This adds:
#   Figure1C_TRACKS: trait-class-colored map with external tracks
#   Figure1E_TRACKS: combined track map + ALL module composition panel
############################################################

############################################################
# 14.1 Prepare trait-class members with external tracks
############################################################

members_class_tracks <- copy(members)

members_class_tracks[, raw_trait_chr := as.character(raw_trait)]
members_class_tracks[, trait_class := classify_trait(raw_trait_chr)]

members_class_tracks[, trait_class := factor(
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

# One external track per raw trait within each module,
# but colors are shown by trait class.
traitclass_track_dt <- unique(
  members_class_tracks[, .(cluster_id, raw_trait_chr, trait_class)]
)

setorder(traitclass_track_dt, cluster_id, trait_class, raw_trait_chr)

traitclass_track_dt[, n_tracks := .N, by = cluster_id]
traitclass_track_dt[, track_index := seq_len(.N), by = cluster_id]

# Use the same external-track function from the main script
traitclass_track_dt[, y_offset := make_track_offsets(.N), by = cluster_id]

members_class_tracks <- merge(
  members_class_tracks,
  traitclass_track_dt[, .(
    cluster_id,
    raw_trait_chr,
    trait_class,
    track_index,
    n_tracks,
    y_offset
  )],
  by = c("cluster_id", "raw_trait_chr", "trait_class"),
  all.x = TRUE
)

members_class_tracks[, y_track := chr_num + y_offset]

traitclass_track_lines <- unique(
  members_class_tracks[, .(
    cluster_id,
    chr,
    chr_num,
    plot_start_cm,
    plot_end_cm,
    raw_trait_chr,
    trait_class,
    y_track
  )]
)

############################################################
# 14.2 Figure1C_TRACKS: trait-class map with external tracks
############################################################

p_C_traitclass_tracks <- ggplot() +
  
  # chromosome backbones
  geom_segment(
    data = chr_lengths,
    aes(
      x = 0,
      xend = chr_length_cm,
      y = chr_num,
      yend = chr_num
    ),
    linewidth = 1.25,
    color = "grey72",
    lineend = "round"
  ) +
  
  # module rectangles
  geom_rect(
    data = modules_for_class,
    aes(
      xmin = plot_start_cm,
      xmax = plot_end_cm,
      ymin = chr_num - 0.18,
      ymax = chr_num + 0.18,
      fill = module_type
    ),
    color = "black",
    linewidth = 0.25,
    alpha = 0.90
  ) +
  
  # external track lines colored by trait class
  geom_segment(
    data = traitclass_track_lines,
    aes(
      x = plot_start_cm,
      xend = plot_end_cm,
      y = y_track,
      yend = y_track,
      color = trait_class
    ),
    linewidth = 0.55,
    alpha = 0.90,
    show.legend = FALSE
  ) +
  
  # points colored by trait class
  geom_point(
    data = members_class_tracks,
    aes(
      x = pos_cm,
      y = y_track,
      color = trait_class
    ),
    size = 3.0,
    alpha = 0.98
  ) +
  
  scale_y_reverse(
    breaks = chr_lengths$chr_num,
    labels = paste0("Chr ", chr_lengths$chr),
    expand = expansion(mult = c(0.10, 0.13))
  ) +
  
  scale_x_continuous(
    name = "Genetic position (cM)",
    expand = expansion(mult = c(0.01, 0.04))
  ) +
  
  scale_fill_manual(
    values = module_type_fills,
    name = "Module type",
    drop = FALSE
  ) +
  
  scale_color_manual(
    values = trait_class_colors,
    name = "Trait class",
    drop = FALSE
  ) +
  
  labs(
    title = "Top-LOD QTL modules across traits",
    subtitle = "All modules are shown; points are arranged on external tracks and colored by trait class",
    y = NULL
  ) +
  
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 11),
    axis.text.y = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor.x = element_blank()
  )

############################################################
# 14.3 Save track trait-class figure
############################################################

ggsave(
  filename = file.path(OUTDIR, "Figure1C_TRACKS_ALL_TOPLOD_modules_TRAIT_CLASS_colors.pdf"),
  plot = p_C_traitclass_tracks,
  width = 13.5,
  height = 9.2
)

ggsave(
  filename = file.path(OUTDIR, "Figure1C_TRACKS_ALL_TOPLOD_modules_TRAIT_CLASS_colors.png"),
  plot = p_C_traitclass_tracks,
  width = 13.5,
  height = 9.2,
  dpi = 400
)

############################################################
# 14.4 Combined track version: Panel A + Panel B
############################################################

p_E_tracks_combined <- p_C_traitclass_tracks / p_D_composition +
  patchwork::plot_layout(heights = c(1, 1.45)) +
  patchwork::plot_annotation(tag_levels = "A")

ggsave(
  filename = file.path(OUTDIR, "Figure1E_TRACKS_COMBINED_trait_class_map_plus_ALL_module_composition.pdf"),
  plot = p_E_tracks_combined,
  width = 17,
  height = combined_height,
  limitsize = FALSE
)

ggsave(
  filename = file.path(OUTDIR, "Figure1E_TRACKS_COMBINED_trait_class_map_plus_ALL_module_composition.png"),
  plot = p_E_tracks_combined,
  width = 17,
  height = combined_height,
  dpi = 400,
  limitsize = FALSE
)

############################################################
# 14.5 Save track positions for checking
############################################################

fwrite(
  members_class_tracks,
  file.path(OUTDIR, "Figure1C_TRACKS_trait_class_member_positions.csv")
)

fwrite(
  traitclass_track_lines,
  file.path(OUTDIR, "Figure1C_TRACKS_trait_class_track_lines.csv")
)

cat("\nAdditional TRACK trait-class figures saved:\n")
cat(file.path(OUTDIR, "Figure1C_TRACKS_ALL_TOPLOD_modules_TRAIT_CLASS_colors.pdf"), "\n")
cat(file.path(OUTDIR, "Figure1E_TRACKS_COMBINED_trait_class_map_plus_ALL_module_composition.pdf"), "\n")

############################################################
# 13.8 Print output summary
############################################################

cat("\nAdditional trait-class and module-composition figures saved:\n")
cat(file.path(OUTDIR, "Figure1C_ALL_TOPLOD_modules_TRAIT_CLASS_colors.pdf"), "\n")
cat(file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_panel.pdf"), "\n")
cat(file.path(OUTDIR, "Figure1E_COMBINED_trait_class_map_plus_ALL_module_composition.pdf"), "\n\n")

cat("Composition tables saved:\n")
cat(file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_LONG.csv"), "\n")
cat(file.path(OUTDIR, "Figure1D_ALL_TOPREGION_module_composition_WIDE.csv"), "\n")