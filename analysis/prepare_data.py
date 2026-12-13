"""Build the manuscript analysis inputs from the field workbook and marker files."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.stats import chi2

DAYS = (15, 30, 45)
CHEMISTRY = (
    "ratio_3-hydroxy-6-tigloyloxytropane", "Ratio_anisodamine", "ratio_atropine",
    "ratio_triterpenoid", "ratio_scopolamine", "ratio_phenylacetaldehyde",
    "ratio_pyrroline", "tot_ratio_alkaloids",
)
DAMAGE = tuple(f"dam{s}" for s in range(1, 6))
RESISTANCE = tuple(f"r{s}" for s in range(1, 6))
HEIGHT = tuple(f"alt{s}" for s in range(5))
HERBIVORE_COUNTS = (
    *(f"{taxon}_{day}" for taxon in ("adult_ld", "adult_ep", "adult_ts") for day in DAYS),
    "adult_ts_fruits",
    *(f"{taxon}_{day}" for taxon in ("larva_ld", "cluster_ld") for day in DAYS),
)
PLANT_PASSTHROUGH = (*HEIGHT[1:], "rgr", "height_slope")
GENOTYPES = ("AA", "AB", "BB")


def zscore(values):
    """Use the sample SD computed over the available values."""
    return (values - values.mean()) / values.std(ddof=1)


def adjusted_logit(percent):
    return logit((percent + 0.5) / 101)


def slope_with_missing(values, time):
    observed = np.isfinite(values)
    if observed.sum() < 2:
        return np.nan
    x = time[observed]
    x = x - x.mean()
    return np.dot(x, values[observed]) / (x @ x)


def auc_with_missing(values):
    time = np.flatnonzero(np.isfinite(values))
    if len(time) < 2:
        return np.nan
    return np.trapezoid(values[time], x=time)


def marker_name(name):
    safe = re.sub(r"^X(?=\d)", "", str(name).strip())
    safe = re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9_]+", "_", safe)).strip("_")
    return safe if re.match(r"^[A-Za-z_]", safe) else "m_" + safe


def prepare_markers(raw_dir, out_dir):
    calls = pd.read_csv(raw_dir / "genotypes.csv", dtype=str, na_values=["-", "."])
    calls = calls.rename(columns={calls.columns[0]: "genotypes_ids"}).set_index("genotypes_ids")
    genetic_map = pd.read_csv(raw_dir / "linkage_map.csv", dtype={"marker": str})
    genetic_map.insert(0, "marker_original", genetic_map["marker"])
    genetic_map["marker"] = genetic_map["marker"].map(marker_name)
    calls.columns = calls.columns.map(marker_name)
    if calls.index.has_duplicates or not calls.columns.is_unique or genetic_map.marker.duplicated().any():
        raise ValueError("Plant IDs and normalized marker names must be unique")
    if set(calls.columns) != set(genetic_map.marker):
        raise ValueError("Genotype markers and linkage-map markers must match")
    if not (calls.isin(GENOTYPES) | calls.isna()).all().all():
        raise ValueError("Unexpected genotype code. Expected AA, AB, BB or missing.")
    genetic_map = genetic_map.sort_values(["chr", "pos"], kind="stable")
    for genotype in GENOTYPES:
        genetic_map[f"n_{genotype}"] = (calls[genetic_map.marker] == genotype).sum(axis=0).to_numpy()
    count = genetic_map[[f"n_{g}" for g in GENOTYPES]].to_numpy()
    typed = count.sum(axis=1)
    classes = (count > 0).sum(axis=1)
    expected = typed[:, None] * np.array([0.25, 0.50, 0.25])
    with np.errstate(divide="ignore", invalid="ignore"):
        statistic = np.sum((count - expected) ** 2 / expected, axis=1)
    genetic_map["missing_fraction"] = 1 - typed / len(calls)
    genetic_map["segregation_p"] = np.where((typed >= 10) & (classes >= 2), chi2.sf(statistic, 2), np.nan)
    genetic_map["flag_distortion"] = genetic_map.segregation_p < 1e-8
    genetic_map["retained"] = (classes >= 2) & (genetic_map.missing_fraction <= 0.20)
    kept = genetic_map.loc[genetic_map.retained, ["marker", "chr", "pos"]].copy()
    genetic_map.to_csv(out_dir / "marker_qc.csv", index=False)
    gaps = kept.assign(previous=kept.groupby("chr").marker.shift(),
                       gap_cm=kept.groupby("chr").pos.diff())
    gaps[gaps.gap_cm > 20].to_csv(out_dir / "map_gaps_over_20cM.csv", index=False)
    genetic_map[["marker_original", "marker"]].to_csv(out_dir / "marker_name_key.csv", index=False)
    kept.to_csv(out_dir / "linkage_map.csv", index=False)
    calls[kept.marker].to_csv(out_dir / "genotypes.csv")
    return calls.index


def read_field_book(raw_dir, ids):
    phenotypes = pd.read_excel(raw_dir / "phenotypes_teo_qtl_2021.xlsx", sheet_name="Sheet1")
    phenotypes = phenotypes.dropna(subset=["plant_ID"]).copy()
    if phenotypes.plant_ID.duplicated().any() or (phenotypes.plant_ID % 1 != 0).any():
        raise ValueError("Workbook plant_ID must be unique and integer valued")
    phenotypes["genotypes_ids"] = phenotypes.plant_ID.astype(int).astype(str) + "_sorted"
    phenotypes = phenotypes.set_index("genotypes_ids")
    phenotypes = phenotypes.rename(columns={"cluster_ld45": "cluster_ld_45"})
    matched = phenotypes.reindex(ids).copy()
    # Historical input uses the fixed denominator documented in the workbook.
    matched["rgr"] = (matched.alt4 - matched.alt0) / 45
    matched["wi_fitness"] = matched.seeds / 16.5
    matched["height_slope"] = [slope_with_missing(row, np.arange(5)) for row in matched[list(HEIGHT)].to_numpy()]
    matched["damage_slope"] = [slope_with_missing(row, np.arange(1, 6)) for row in matched[list(DAMAGE)].to_numpy()]
    matched["damage_AUC"] = [auc_with_missing(row) for row in matched[list(DAMAGE)].to_numpy()]
    matched["resistance_AUC"] = [auc_with_missing(row) for row in matched[list(RESISTANCE)].to_numpy()]
    matched["survival_binary"] = matched.survival.map({"alive": 1.0, "dead": 0.0})
    matched["damage_S5_assigned_due_to_death"] = matched.survival_binary.eq(0)
    valid_damage = matched[list(DAMAGE)].stack()
    if not valid_damage.between(0, 100).all() or not matched.loc[matched.damage_S5_assigned_due_to_death, "dam5"].eq(100).all():
        raise ValueError("Damage data or S5 mortality scores violate the documented field coding")
    np.testing.assert_allclose(matched[list(RESISTANCE)], 100 - matched[list(DAMAGE)].to_numpy(), atol=1e-8)
    # The file retains the legacy variable name adult_ts_fruits.
    # It represents larval counts and the name is kept for matching the archived analyses.
    return matched, phenotypes


def build_traits(matched):
    plant = matched[list(PLANT_PASSTHROUGH)].copy()
    for col in (*DAMAGE, *RESISTANCE):
        plant[f"{col}_logit"] = adjusted_logit(matched[col])
    for col in ("damage_AUC", "resistance_AUC"):
        plant[f"{col}_logit"] = adjusted_logit(100 * matched[col].clip(0, 400) / 400)
    plant["damage_slope"] = matched.damage_slope
    for col in CHEMISTRY:
        name = col.replace("-", "_")
        plant[f"log1p_{name}"] = np.log1p(matched[col])
    plant["seeds_log1p"] = np.log1p(matched.seeds)
    plant["survival_binary"] = matched.survival_binary
    plant["wi_fitness"] = matched.wi_fitness
    plant["wi_fitness_log1p"] = np.log1p(matched.wi_fitness)
    herb = np.log1p(matched[list(HERBIVORE_COUNTS)]).add_prefix("log1p_")
    for day in DAYS:
        components = [f"log1p_{name}_{day}" for name in ("adult_ld", "adult_ep", "adult_ts", "larva_ld", "cluster_ld")]
        herb[f"herbivore_pressure_{day}_zmean"] = zscore(herb[components]).mean(axis=1, skipna=False)
    return plant, herb


def prepare(project_dir: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_dir = project_dir / "data" / "raw"
    ids = prepare_markers(raw_dir, out_dir)
    field, all_field = read_field_book(raw_dir, ids)
    plant, herbivore = build_traits(field)
    plant.to_csv(out_dir / "plant_traits.csv")
    herbivore.to_csv(out_dir / "herbivore_traits.csv")
    field.to_csv(out_dir / "phenotypes_matched.csv")
    return field, all_field, plant, herbivore
