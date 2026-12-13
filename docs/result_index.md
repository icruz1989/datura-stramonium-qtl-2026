# Manuscript results and figures

The files below are written under `build/<mode>/tables/`. The checked archived-mode versions are included in [results/manuscript](../results/manuscript). The stage-specific CSVs are the reproducible data for the panels. The draft PDFs and editable design files preserve the visual assets from manuscript preparation.

| Manuscript item | Regenerated files |
| --- | --- |
| Sample sizes and trait distributions, Table S1 and Figure S1 | `table_S1_phenotype_statistics.csv`, `figure_S1_standardized_traits.csv` |
| QTL peaks and TOPREGION summaries, Figure 1 and Figure S2 | `figure_1_and_S2_maxima.csv`, `topregion_summary.csv`. Genome mode writes the scans, thresholds and support intervals under `scan/`. Original evidence and intervals are in [data/reference](../data/reference). |
| Temporal distributions and focal regions, Figure 2 | `figure_2A_temporal_maxima.csv`, `regional_genotype_means.csv`, `regional_tukey.csv`, `regional_profiles.csv`. Panel B uses TOPREGIONs 5 and 23. |
| Inheritance, Figure 3A–B | `figure_3A_inheritance_points.csv`, `figure_3B_inheritance_counts.csv` |
| Temporal fitness, Figure 3C–D | `temporal_fitness_coefficients.csv`, `figure_3CD_fitness_predictions.csv` |
| Supplementary temporal maximum counts, Figure S3 | `figure_S3_temporal_counts.csv` |
| Insect–region links, Figure S4 | `figure_S4_herbivore_links.csv` |
| Genotype profiles, Figures S5–S6 | `regional_genotype_means.csv`, `regional_profiles.csv`. Select TOPREGIONs 1–12 or 13–23, respectively. |
| Parental directions, Figure S7 | `figure_S7_parental_directions.csv`, `regional_profiles_retained.csv` |
| Positional randomization | `positional_null.csv`, `positional_null_draws.csv` |

## Reconcile the draft artwork before submission

- The fruit observation is *Trichobaris soror* larvae. Use this label in Figure 1B and in the fruit column or heading of Figure 2A.
- Figure 3A–B uses the TOPREGION 12 relative-fitness profile in the corrected numerical output. Its fitness bar contains one TIC-dominant and one overdominant profile. There are 42 profiles in B and 41 estimable profiles in A. The author archive already contains a corrected draft with this assignment. [Figure3_revised_TOPREGION12.pdf](../archive/figures/revision-assets/Figure3_revised_TOPREGION12.pdf)
- For *Lema daturaphila* larvae at S2 in TOPREGION 23, the Tukey comparisons give P = 0.029 for AB versus AA, 0.101 for BB versus AA and 0.964 for BB versus AB. The corresponding letters in AA, AB, BB order are a, b, ab. Use the pairwise results for Figure 2B and Figure S6.
- In Figure S3, the S3 damage maximum has LOD 1.51 and falls below both archived cutoffs. Its cell should lack a dagger. The regenerated count table gives the evidence for all cells.

The figure archive also contains older design sources. Use the files explicitly mapped to the manuscript in the table above when finalizing the graphics. Archived original scripts retain their exploratory and plotting settings for provenance. The main workflow uses `run.py` and the `analysis/` files.
