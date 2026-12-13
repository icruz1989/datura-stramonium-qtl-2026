# Checked results

[manuscript/](manuscript/) contains the archived-mode reproduction. This is the set to use for the current manuscript. It combines the original genome-scan evidence with rerun phenotype, genotype-profile, fitness, and overlap calculations. The original 1,000-permutation evidence and intervals are under [data/reference](../data/reference/).

[genome_scan_verification/](genome_scan_verification/) contains the fresh R/qtl2 scans and a comparison to the original maxima. All 49 phenotypes returned the same chromosome and TOPREGION. The largest LOD difference was about 0.0000021, primarily from numerical precision of a transformed relative-fitness input. One exploratory maximum for *Trichobaris soror* adult counts at S1 had near-identical LOD support at two positions within the same region, 0.977 cM apart.

The small permutation run recorded in that folder verifies execution of the permutation and support-interval code. The included archived 1,000-permutation results provide the thresholds and evidence for the paper.

[primary_qtl_permutations_1000/](genome_scan_verification/primary_qtl_permutations_1000/) contains seeded 1,000-permutation reruns for S1 foliar damage and S3 herbivore load. Both peaks exceeded the rerun 5% threshold. The output tables give the randomization maxima, cutoffs, support intervals and empirical upper-tail probabilities. Run the primary-QTL scope described in the README to regenerate them. For these checks, the plant-trait permutations used two cores and the herbivore permutations used six. The archived thresholds remain the reference for the original analysis and the current manuscript.
