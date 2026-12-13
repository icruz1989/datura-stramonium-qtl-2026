"""Check the regenerated tables against the frozen manuscript sources."""
from __future__ import annotations

import hashlib
import json
import platform

import numpy as np
import pandas as pd


def verify_source_files(project_dir):
    manifest = pd.read_csv(project_dir / "docs" / "source_manifest.csv")
    for source in manifest.itertuples(index=False):
        path = project_dir / source.path
        if not path.is_file() or path.stat().st_size != source.bytes:
            raise ValueError(f"Input missing or wrong size: {source.path}")
        with path.open("rb") as handle:
            sha256 = hashlib.file_digest(handle,"sha256").hexdigest()
        if sha256 != source.sha256:
            raise ValueError(f"Input differs from the archived version: {source.path}")


def check_frame(actual, ref, filename, atol):
    saved = pd.read_csv(ref / filename, index_col="genotypes_ids")
    if set(saved.columns) != set(actual.columns) or set(saved.index) != set(actual.index):
        raise ValueError(f"Trait names or sample IDs differ from {filename}")
    ordered = actual.reindex_like(saved)
    np.testing.assert_allclose(ordered, saved, atol=atol, rtol=2e-7)


def verify(project, results, inputs, analysis_dir, scan_dir):
    ref = project / "data" / "reference"
    field, all_field, plant, herb = inputs
    profiles, fitness, positional = results
    check_frame(plant,ref,"plant_scan_traits.csv", atol=7e-6)
    check_frame(herb,ref,"herbivore_scan_traits.csv", atol=1e-8)
    marker = pd.read_csv(analysis_dir / "inputs" / "marker_qc.csv")
    assert len(all_field) == 185 and len(field) == 163 and field.plant_ID.notna().sum() == 162
    assert int(field.damage_S5_assigned_due_to_death.sum()) == 56
    assert field.survival_binary.count() == 161 and int(field.survival_binary.sum()) == 105
    assert (field.seeds == 0).sum() == 61
    assert (field.cluster_ld_45 > 0).sum() == 1
    assert int(marker.retained.sum()) == 19656 and marker.chr.nunique() == 12
    np.testing.assert_allclose([field[c].median() for c in ["dam1","dam4","dam5"]],[0.2,99.5,41.0])
    prior_fitness = pd.read_csv(ref / "fitness_coefficients_as_archived.csv")
    prior_fitness = prior_fitness.loc[prior_fitness.q_BH_primary_integrated_7tests.notna()].copy()
    prior_fitness["model"] = np.where(prior_fitness.term.str.startswith("damage"),"damage","herbivore_load")
    comparison = fitness.merge(prior_fitness,on=["model","census"],suffixes=("_new","_old"),validate="one_to_one")
    assert len(comparison) == 7
    for col in ["estimate","std_error","conf_low","conf_high"]:
        np.testing.assert_allclose(comparison[f"{col}_new"],comparison[f"{col}_old"],atol=1e-8,rtol=2e-7)
    np.testing.assert_allclose(comparison.q_BH_primary,comparison.q_BH_primary_integrated_7tests,atol=1e-7,rtol=2e-6)
    archived_profiles = pd.read_csv(ref / "regional_profiles_as_archived.csv")
    regional = profiles.merge(archived_profiles, left_on=["cluster_id","trait"], right_on=["Region","Trait"],
                              suffixes=("_rebuilt","_archived"), validate="one_to_one")
    assert len(regional) == 49 and regional.inheritance.eq(regional.Inheritance_class).all()
    for g in ["AA","AB","BB"]:
        np.testing.assert_array_equal(regional[f"n_{g}_rebuilt"], regional[f"n_{g}_archived"].fillna(0))
    for rebuilt, original in [
        ("additive_z","Additive_effect_a_z"), ("dominance_z","Dominance_deviation_d_z"),
        ("pve_percent","PVE_percent"), ("anova_p","Omnibus_p"),
    ]:
        np.testing.assert_allclose(regional[rebuilt], regional[original], atol=1e-6, rtol=1e-7)
    retained = profiles[profiles.retained_profile]
    expected = {
        "Approximately additive":7,"TEO dominance":12,"TIC dominance":4,
        "Overdominance":15,"Underdominance":1,"Weak homozygote contrast":2,"Unclassified":1,
    }
    assert len(retained) == 42 and retained.inheritance.value_counts().to_dict() == expected
    assert retained.cluster_id.nunique() == 23
    eligible = retained[retained.aligned_BB_minus_AA_z.notna()]
    assert eligible.TIC_direction.value_counts().to_dict() == {
        "Opposes TIC expectation":21,"Supports TIC expectation":12,"Weak / near zero":2,
    }
    point = retained.loc[retained.trait.eq("wi_fitness")].iloc[0]
    assert point.cluster_id == "TOPREGION_12" and point.inheritance == "TIC dominance"
    np.testing.assert_allclose([point.additive_z,point.dominance_z,point.pve_percent],
                               [-0.1985947759732565,-0.170791,1.76145437793832], atol=3e-6)
    expected_p = [0.8415158484,0.3034696530]
    discrepancy = np.abs(positional.p_upper.to_numpy() - expected_p).max()
    # A near-tied maximum can move within its region in a fresh scan.
    assert discrepancy < (0.035 if scan_dir else 5e-9)

    if scan_dir is None:
        tiers = retained.set_index("trait").evidence
        assert tiers["log1p_ratio_3_hydroxy_6_tigloyloxytropane"] == "Suggestive"
        assert set(tiers[tiers.eq("Genome-wide significant")].index) == {
            "dam1_logit", "herbivore_pressure_45_zmean"
        }
        assert tiers["dam3_logit"] == "Below both thresholds"
    comparison_result = {}
    if scan_dir:
        regenerated = pd.read_csv(scan_dir / "top_lod_regions.csv")
        saved = pd.read_csv(ref / "top_lod_regions.csv")
        matched = regenerated.merge(saved,on=["dataset","trait"],suffixes=("_new","_old"),validate="one_to_one")
        assert len(matched) == 49
        assert matched.chr_new.eq(matched.chr_old).all() and matched.cluster_id_new.eq(matched.cluster_id_old).all()
        np.testing.assert_allclose(matched.lod_new,matched.lod_old,atol=1e-5,rtol=1e-7)
        matched["difference_cm"] = matched.pos_cm_new - matched.pos_cm_old
        matched["difference_lod"] = matched.lod_new - matched.lod_old
        matched.to_csv(analysis_dir / "scan_comparison.csv",index=False)
        comparison_result = {
            "n_scan_maxima":len(matched), "max_abs_lod_delta":float(matched.difference_lod.abs().max()),
            "max_abs_position_delta_cm":float(matched.difference_cm.abs().max()),
        }
    assigned = retained[retained.trait.isin(["dam1_logit","herbivore_pressure_45_zmean"])]
    report = {
        "python":platform.python_version(), "numpy":np.__version__, "pandas":pd.__version__,
        "field_records":len(all_field), "genotyped_plants":len(field), "matched_plants":162,
        "markers_retained":19656, "topregions":23, "retained_profiles":42,
        "inheritance_counts":expected,"n_primary_fitness_models":len(comparison),
        "n_regional_profiles_checked_against_archive":len(regional),
        "archived_significant_top_peaks_in_current_run":assigned[["trait","chr","peak_cm","lod","evidence"]].to_dict("records"),
        "positional_p_upper":positional.set_index("statistic").p_upper.to_dict(),
        **comparison_result,
    }
    (analysis_dir / "verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    return report
