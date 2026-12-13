# Analysis archive

The active workflow is the [repository entry point](../run.py). The archive records how the authors developed the analyses and figures.

| Analysis | Original file or export |
| --- | --- |
| Field traits, AUC and transformations | `create_derivedphenotypes_for_TEOonly.R`, `transformphenotypes_to_proper_scalefor_QTL.R`, `create_teo_herbivore_pressure_csv.py` |
| Marker naming, genotype probabilities and genome scans | `fix_marker_names_for_Rqtl2.R`, `run_TEO_qtl2_ADVANCED_effects_SNPmarker_pipeline_FIXED.R`, `run_TEO_qtl2_HERBIVORE_PRESSURE_SELECTED_traits.R` |
| Trait visualization and region maps | `Figure1_TableS1_corrected_full_code.R`, `Figurecombined_QTLs_Vsmodules.R`, `10_make_supplementary_topLOD_peak_plot_all_traits.R` |
| Censuses and insect-specific plots | `STEP3_temporal_QTL_dynamics_REFINED_FULL.R`, `STEP4_herbivore_specificity_and_coupling_FULL_NA_SAFE.R`, `STEP4_herbivore_temporal_presentation_FULL.R` |
| Genotype profiles, additive and dominance effects | `02_extract_module_genotypes_and_build_database.R`, `STEP5_additive_dominance_PVE_FULL.R`, `STEP6_with_ANOVA_Tukey_letters.R` |
| Direction of parental effects | `STEP6_parental_effect_direction_FULL.R` |
| Seven primary temporal models and adjusted trends | `STEP8_temporal_fitness_landmark_analysis_V5_TRENDS_MAIN_PDF_ONLY.R` |
| Historical positional randomization | `STEP10_QTL_hotspot_permutation_test_FULL_v2.R` and the original hotspot tables in `data/reference/` |

The original scripts reflect the file layout, local R package choices, and wider exploratory scope of the authors' workspace. Some include hard-coded path examples. `original-outputs/` preserves developmental tables separately from the numerical outputs used in the current text. The checksum manifest records the omission of machine-specific path metadata where applicable. The current inputs and run modes are described in the [main README](../README.md).
