"""Summarize regional persistence, genotype contrasts, and the positional null."""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats

from .prepare_data import GENOTYPES, zscore


def classify_inheritance(means):
    if not np.isfinite(means).all():
        return "Unclassified"
    aa, ab, bb = means
    span = abs(bb - aa)
    tol = 0.25 * span
    if span < 0.10:
        return "Weak homozygote contrast"
    if ab > max(aa, bb) + tol:
        return "Overdominance"
    if ab < min(aa, bb) - tol:
        return "Underdominance"
    if abs(ab - (aa + bb) / 2) <= tol:
        return "Approximately additive"
    return "TEO dominance" if abs(ab - aa) < abs(ab - bb) else "TIC dominance"


def broad_class(row):
    if row.dataset == "herbivore":
        return "Herbivores"
    return {
        "growth_height": "Growth", "damage": "Damage", "resistance": "Resistance",
        "chemistry": "Chemistry", "fitness": "Fitness",
    }[row.trait_class]


def build_class_key(peaks, original):
    return peaks.drop(columns=["trait_class"], errors="ignore").merge(
        original[["dataset", "trait", "trait_class"]], on=["dataset", "trait"],
        validate="one_to_one", how="left",
    )


def mark_evidence(peaks, old_peaks, ref, scan):
    rows = peaks.copy()
    rows["evidence"] = "Below both thresholds"
    # A tied maximum can be reported at a marker or the center of a plateau.
    # Assign evidence from the LOD threshold, independent of the coordinate.
    archive = old_peaks.set_index("trait", verify_integrity=True)
    plant = pd.read_csv(ref / "plant_thresholds.csv").set_index("trait")
    for alpha, label in [("20", "Suggestive"), ("05", "Genome-wide significant")]:
        insect = pd.read_csv(ref / f"herbivore_peaks_alpha_{alpha}.csv")
        for dataset, group in rows.groupby("dataset"):
            path = scan / f"{dataset}_thresholds_alpha_{alpha}.csv" if scan else None
            fresh = {}
            if path and path.is_file():
                fresh = pd.read_csv(path).set_index("trait").lod_threshold.to_dict()
            for i, row in group.iterrows():
                trait = row.trait
                original = archive.loc[trait]
                if trait in fresh:
                    passed = row.lod > fresh[trait]
                elif dataset == "plant_trait":
                    passed = original.lod > plant.at[trait, f"lod_threshold_{alpha}"]
                else:
                    # For archived insect scans only the peak tables were exported.
                    passed = (insect.lodcolumn.eq(trait) & insect.chr.eq(original.chr)
                              & np.isclose(insect.lod, original.lod, rtol=0, atol=1e-8)).any()
                if passed:
                    rows.at[i, "evidence"] = label
    rows["trait_group"] = [broad_class(row) for row in rows.itertuples()]
    rows["retained_profile"] = (rows.trait_class != "resistance") & (rows.trait != "wi_fitness_log1p")
    return rows


def positional_test(peaks, genetic_map, out_dir, n=10_000, seed=260804):
    """Uniform within-linkage-group null with the observed trait count on each LG."""
    positions = peaks.loc[peaks.retained_profile].sort_values(["chr", "pos_cm"], kind="stable")
    chrom = positions.chr.to_numpy()
    same_chromosome = chrom[1:] == chrom[:-1]
    is_herbivore = positions.dataset.eq("herbivore").to_numpy()
    width = len(chrom)

    def count_matrix(pos, herb):
        # Add a row offset so one bincount handles every randomized map.
        group = np.zeros(pos.shape, dtype=int)
        group[:, 1:] = np.cumsum((np.diff(pos, axis=1) > 10) | ~same_chromosome, axis=1)
        slots = group + np.arange(len(pos))[:, None] * width
        total = np.bincount(slots.ravel(), minlength=len(pos) * width).reshape(len(pos), width)
        insect = np.bincount(slots.ravel(), weights=herb.ravel(), minlength=len(pos) * width).reshape(len(pos), width)
        return np.column_stack((total.max(axis=1), ((insect > 0) & (insect < total)).sum(axis=1)))

    observed = count_matrix(positions.pos_cm.to_numpy()[None, :], is_herbivore[None, :])[0]
    endpoints = genetic_map.groupby("chr").pos.agg(["min","max"]).loc[chrom]
    rng = np.random.default_rng(seed)
    permuted = rng.uniform(endpoints["min"].to_numpy(), endpoints["max"].to_numpy(), size=(n, width))
    order = np.argsort(chrom * 1000 + permuted, axis=1)
    simulated = count_matrix(np.take_along_axis(permuted, order, axis=1), is_herbivore[order])
    columns = ["max_traits_per_region", "mixed_region_count"]
    pd.DataFrame(simulated, columns=columns).to_csv(out_dir / "positional_null_draws.csv", index=False)
    result = pd.DataFrame({
        "statistic": columns, "observed": observed, "null_mean": simulated.mean(axis=0),
        "p_upper": (np.sum(simulated >= observed, axis=0) + 1) / (n + 1),
        "n_permutations": n, "n_profiles": width, "rng_seed": seed,
    })
    result.to_csv(out_dir / "positional_null.csv", index=False)
    return result


def tukey_letters(genotypes, significant):
    """Three-group compact-letter display, expressed as maximal compatible sets."""
    if not genotypes:
        return {}
    compatible = []
    for size in range(len(genotypes), 0, -1):
        for group in itertools.combinations(genotypes, size):
            group = frozenset(group)
            if any(group <= earlier for earlier in compatible):
                continue
            if not any(pair <= group for pair in significant):
                compatible.append(group)
    return {g: "".join(chr(97+i) for i, group in enumerate(compatible) if g in group)
            for g in genotypes}


def summarize_profiles(peaks, calls, phenotypes, out_dir):
    phenotype_z = zscore(phenotypes)
    means, profile, pairwise = [], [], []
    for row in peaks.itertuples(index=False):
        trait = row.trait
        region_calls = calls.loc[calls.cluster_id.eq(row.cluster_id)].set_index("genotypes_ids")
        values = phenotype_z[trait].reindex(region_calls.index)
        assignment = region_calls.module_genotype
        group_arrays = {genotype: values[assignment.eq(genotype)].dropna().to_numpy()
                        for genotype in GENOTYPES}
        groups = {g: values for g, values in group_arrays.items() if len(values)}
        pars = dict(cluster_id=row.cluster_id, chr=row.chr, trait=trait,
                    trait_class=row.trait_group, retained_profile=row.retained_profile,
                    evidence=row.evidence, lod=row.lod, peak_cm=row.pos_cm)
        counts = np.array([len(group_arrays[g]) for g in GENOTYPES])
        average = np.array([np.mean(group_arrays[g]) if len(group_arrays[g]) else np.nan for g in GENOTYPES])
        observations = np.concatenate(list(groups.values()))
        grand_mean = observations.mean()
        between = np.nansum(counts * (average - grand_mean) ** 2)
        total = np.sum((observations - grand_mean) ** 2)
        within = max(0., total - between)
        pve = 100 * between / total if total > 0 else np.nan
        aa, ab, bb = average
        n, k = len(observations), len(groups)
        comp = set()
        anova_p = shapiro_p = brown_p = np.nan
        if n >= 3 and k >= 2 and n > k and total > 0:
            if within < 1e-12 * total:
                within = 0.
                anova_p = 0.
            else:
                f = (between / (k-1)) / (within / (n-k))
                anova_p = stats.f.sf(f, k-1, n-k)
            residuals = np.concatenate([v - v.mean() for v in groups.values()])
            if np.ptp(residuals) > 0:
                shapiro_p = stats.shapiro(residuals).pvalue
            deviations = [np.abs(v-np.median(v)) for v in groups.values()]
            if np.ptp(np.concatenate(deviations)) > 0:
                brown_p = stats.levene(*groups.values(), center="median").pvalue
            mse = within / (n-k)
            for g, h in itertools.combinations(groups, 2):
                diff = groups[h].mean() - groups[g].mean()
                denominator = np.sqrt(0.5 * mse * (1 / len(groups[g]) + 1 / len(groups[h])))
                p = stats.studentized_range.sf(abs(diff) / denominator,k,n-k) if denominator else float(diff == 0)
                pairwise.append({**pars, "contrast": f"{h}-{g}", "difference_sd": diff, "tukey_p": p})
                if p < 0.05:
                    comp.add(frozenset((g,h)))
        letters = tukey_letters(list(groups), comp) if np.isfinite(anova_p) else {}
        for g, a, size in zip(GENOTYPES, average, counts):
            se = np.std(group_arrays[g], ddof=1) / np.sqrt(size) if size > 1 else np.nan
            means.append({**pars, "genotype": g, "n": size, "mean_z": a, "se_z": se,
                         "letter": letters.get(g, "")})
        expected_sign = {"Chemistry": 1, "Herbivores": -1, "Damage": -1, "Resistance": 1, "Fitness": 1}.get(row.trait_group,np.nan)
        contrast = bb - aa
        aligned = expected_sign * contrast
        direction = ("Unclassified" if np.isnan(aligned) else "Supports TIC expectation" if aligned > 0.10
                     else "Opposes TIC expectation" if aligned < -0.10 else "Weak / near zero")
        profile.append({
            **pars, **dict(zip(("n_AA","n_AB","n_BB"), counts)),
            **dict(zip(("AA_mean_z","AB_mean_z","BB_mean_z"), average)),
            "additive_z": contrast/2, "dominance_z": ab - (aa + bb)/2, "pve_percent": pve,
            "inheritance": classify_inheritance(average), "BB_minus_AA_z": contrast,
            "expected_TIC_sign": expected_sign, "aligned_BB_minus_AA_z": aligned, "TIC_direction": direction,
            "anova_p": anova_p, "shapiro_p": shapiro_p, "brown_forsythe_p": brown_p,
        })
    profiles = pd.DataFrame(profile)
    profiles.to_csv(out_dir / "regional_profiles.csv", index=False)
    pd.DataFrame(means).to_csv(out_dir / "regional_genotype_means.csv", index=False)
    pd.DataFrame(pairwise).to_csv(out_dir / "regional_tukey.csv", index=False)
    retained = profiles[profiles.retained_profile].copy()
    retained.to_csv(out_dir / "regional_profiles_retained.csv", index=False)
    retained.dropna(subset=["additive_z","dominance_z"]).to_csv(out_dir / "figure_3A_inheritance_points.csv", index=False)
    retained.groupby(["trait_class","inheritance"]).size().rename("n").reset_index().to_csv(
        out_dir / "figure_3B_inheritance_counts.csv",index=False)
    directions = (profiles.groupby(["cluster_id","trait_class"],as_index=False)
                  .agg(median_aligned_effect=("aligned_BB_minus_AA_z", "median"),
                       n_evaluable=("aligned_BB_minus_AA_z", "count"),
                       n_profiles=("trait", "size")))
    directions.to_csv(out_dir / "figure_S7_parental_directions.csv",index=False)
    return profiles


def write_peak_tables(peaks, out_dir):
    peaks = peaks.copy()
    peaks["position_band_start_cm"] = peaks.groupby("cluster_id").pos_cm.transform("min")
    peaks["position_band_end_cm"] = peaks.groupby("cluster_id").pos_cm.transform("max")
    peaks["n_datasets_in_region"] = peaks.groupby("cluster_id").dataset.transform("nunique")
    peaks.to_csv(out_dir / "figure_1_and_S2_maxima.csv", index=False)
    time = peaks.trait.str.removesuffix("_zmean").str.extract(r"_(15|30|45)$")[0]
    damage_census = peaks.trait.str.extract(r"^dam([1-5])_logit$")[0]
    census = time.map({"15":"S1","30":"S2","45":"S3"}).fillna("S" + damage_census)
    census = census.fillna(peaks.trait.map({"damage_AUC_logit":"AUC","damage_slope":"Slope","log1p_adult_ts_fruits":"Fruits"}))
    peaks["census"] = census
    # Classify the biological measurement explicitly. The fruits field is larval.
    channel = {
        "herbivore_pressure": "Composite herbivore load", "log1p_adult_ep": "E. parvula adults",
        "log1p_adult_ld": "L. daturaphila adults", "log1p_larva_ld": "L. daturaphila larvae",
        "log1p_cluster_ld": "L. daturaphila egg clusters", "log1p_adult_ts": "T. soror adults",
        "log1p_adult_ts_fruits": "T. soror larvae in fruits",
    }
    base = peaks.trait.str.replace(r"_zmean$", "", regex=True).str.replace(r"_(15|30|45)$","",regex=True)
    peaks["channel"] = base.map(channel)
    peaks.loc[peaks.trait_class.eq("damage"),"channel"] = "Foliar damage"
    timeline = peaks[peaks.census.notna()].copy()
    insects = timeline[timeline.dataset.eq("herbivore")]
    assert len(timeline) == 26 and timeline.channel.notna().all()
    assert insects.census.value_counts().to_dict() == {"S1": 6, "S2": 6, "S3": 6, "Fruits": 1}
    assert insects.cluster_id.nunique() == 14
    assert set(insects.loc[insects.channel.eq("Composite herbivore load"), "census"]) == {"S1", "S2", "S3"}
    timeline.to_csv(out_dir / "figure_2A_temporal_maxima.csv", index=False)
    panel = timeline[~timeline.census.isin(["Fruits","Slope"])].copy()
    panel["supported"] = panel.evidence.ne("Below both thresholds")
    (panel.groupby(["trait_group","cluster_id","census"],as_index=False)
     .agg(n_maxima=("trait","size"), any_supported=("supported","any"))).to_csv(
        out_dir / "figure_S3_temporal_counts.csv", index=False)
    (timeline.loc[timeline.dataset.eq("herbivore"), ["cluster_id","chr","channel"]]
     .drop_duplicates()).to_csv(out_dir / "figure_S4_herbivore_links.csv",index=False)
    summary = peaks.groupby("cluster_id", as_index=False).agg(
        chr=("chr","first"), start_cm=("pos_cm","min"), end_cm=("pos_cm","max"),
        n_trait_maxima=("trait","size"), n_datasets=("dataset","nunique"),
        n_retained_profiles=("retained_profile","sum"), main_lod=("lod","max"))
    summary.to_csv(out_dir / "topregion_summary.csv", index=False)
    return summary
