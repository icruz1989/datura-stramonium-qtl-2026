# Analysis details

## Input preparation

`analysis/prepare_data.py` reads the raw inputs, retains the genotyped plant IDs, normalizes marker names and reports marker diagnostics. It drops monomorphic markers and those with more than 20% missing calls. It flags chi-square segregation P < 10⁻⁸ and marker gaps over 20 cM for inspection. Identical marker patterns were kept in the original scan. The prepared matrix has 19,656 retained markers in 12 linkage groups.

Adjusted logits use `p = (x + 0.5) / 101` for a percentage `x`, then `log(p / (1-p))`. Resistance is the complement of foliar damage. AUC is trapezoidal integration across the five ordered censuses and is scaled to a maximum of 400 before conversion to a percentage for the adjusted logit. Damage and height slopes use ordered census indices. Each herbivore load index is the average of five sample-SD-standardized `log1p` counts in the same census. The components are adult *Lema daturaphila*, adult *Epitrix parvula*, adult *Trichobaris soror*, and *L. daturaphila* larvae and egg clusters. The larval count in fruits is a separate phenotype.

## Genome scans

The R/qtl2 cross has type `f2` and the two parental alleles A and B. The script inserts pseudomarkers at 1-cM intervals, estimates genotype probabilities with error probability 0.002, and uses leave-one-chromosome-out kinship computed on the 1-cM grid. It uses R/qtl2 `scan1()` for continuous traits with at least 30 observations and finite nonzero variance. Survival is present in the matrix and is used for the reproductive outcome. The 49 quantitative profiles comprise 30 plant traits and 19 herbivore traits. The archived plant script also includes an exploratory binary survival scan.

Genome-mode permutations use `scan1perm()` for every scanned trait with the same LOCO matrix and trait-specific thresholds at α = 0.05 and 0.20. The script sets seed 260804 for plant traits and 260805 for herbivore traits. Report peak support within a phenotype. The code uses a 1.5-LOD drop and expands the interval to flanking markers with `find_peaks()`. The frozen archive gives the thresholds and peak evidence used in the manuscript. The archived thresholds file covers the plant scans. Herbivore evidence in archived mode is recovered from the original 0.05 and 0.20 peak tables. [R/qtl2 documentation](https://rqtl.org/qtl2/assets/vignettes/user_guide.html)

## Regions and inheritance

A trait maximum is the highest LOD position in its scan. Adjacent maxima on the same chromosome join the same TOPREGION if the gap is ≤10 cM. The feature is single linkage, so the total region width may exceed 10 cM. IDs follow the archived order of chromosome labels as strings, then positions within the chromosome. This is why TOPREGION 2 is on chromosome 10. Regional genotypes are the most probable genotype at the regional maximum, using posterior probability ≥0.70. Archived mode uses the authors' original regional genotype assignments. Genome mode rebuilds them.

Regional means and SE use the analysis phenotypes standardized across plants within each trait. Additive effect is half the difference between BB and AA means. Dominance is the AB deviation from their midpoint. A homozygote span below 0.10 SD is considered weak. The distance tolerance for inheritance classes is 25% of that span. PVE is the fraction of the analyzed phenotype sum of squares attributable to the assigned genotype classes. Follow-up ANOVA, Tukey comparisons and diagnostics are descriptive. The compact letters in the generated table encode the same pairwise decision rule as the original script. Letter names themselves can differ across implementations.

The archived display tables contain 49 profiles. The 42-profile summaries count each damage/resistance pair once and retain `wi_fitness` on its original scale. In Figure 3A, 41 profiles have estimates for both additive effect and dominance. The `wi_fitness` point is in TOPREGION 12, with *a* = −0.198595 SD, *d* = −0.170791 SD and PVE = 1.761454%. The excluded log-transformed version was in TOPREGION 4. The regional summaries and the positional test use the same profile filter.

## Two distinct randomization procedures

| Procedure | Inputs | Output |
| --- | --- | --- |
| Genome scan | Genotype probabilities, LOCO kinship and each phenotype | 1,000 genome-wide maximum LOD draws per phenotype and its threshold |
| Positional overlap | The 42 retained phenotype maxima and their original linkage groups | 10,000 independent uniform positions within each original linkage group's genetic map range, then groups reformed at 10 cM |

For the positional analysis, the statistics are the largest group size and the number of regions that contain both herbivore and plant maxima. The upper-tail probability is one plus the number of randomized statistics at least as large as the observed statistic, divided by 10,001. The archived-mode values are 0.84151585 and 0.30346965. Historical exports from the exploratory overlap script use different profile sets or nulls and are kept as analysis records.

## Reproductive success

For each plant with known survival and seed count, calculate `W = S × N`, with survival at S5 and the number of seeds. Standardize `log1p(W)`. Each model fits one standardized damage or herbivore-load predictor and concurrent standardized height. Analyze damage at S1–S4 and herbivore load at S1–S3 to keep all predictors before the survival census. Tests use Gaussian linear models, nominal 95% t intervals and Benjamini–Hochberg adjustment across seven focal slopes. Fits for Figure 3C–D hold standardized height at zero. The S5 scores assigned at death enter the mapping models and damage summaries, while the fitness models draw their predictors from earlier censuses.

## Computational checks

The deterministic scan was rerun from the workbook, marker calls and map using R 4.5.0 and R/qtl2 0.46. Its chromosome assignments, TOPREGIONs and LOD scores were compared directly to the original maxima. Regional genotype effects and the seven primary model coefficients were checked against the original exports. Fresh 10-permutation runs over all 49 traits verify the permutation and support-interval code path. Seeded 1,000-permutation reruns also recovered significance for the two reported QTLs. Use the archived outputs to recover the original thresholds and peak calls across all phenotypes. A run at that size is suitable for a multicore workstation or a compute job.
