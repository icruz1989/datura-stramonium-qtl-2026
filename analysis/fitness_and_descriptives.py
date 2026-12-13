"""Reproduce the seven primary fitness models and descriptive phenotypes."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from .prepare_data import CHEMISTRY, DAYS, HERBIVORE_COUNTS, HEIGHT, DAMAGE, RESISTANCE, zscore


def bh_adjust(p_values):
    p = np.asarray(p_values)
    order = np.argsort(p)
    sorted_adjusted = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    adjusted = np.empty_like(p)
    adjusted[order] = sorted_adjusted.clip(0, 1)
    return adjusted


def temporal_fitness(field, plant, herb, out_dir):
    outcome = zscore(np.log1p(field.survival_binary * field.seeds))
    coefs, predictions = [], []
    for endpoint, n_censuses in [("damage",4), ("herbivore_load",3)]:
        for census in range(1,n_censuses+1):
            day = 15*census
            predictor = plant[f"dam{census}_logit"] if endpoint == "damage" else herb[f"herbivore_pressure_{day}_zmean"]
            # Standardize each predictor over its observed census sample first.
            model_data = pd.DataFrame({"response":outcome, "height":zscore(plant[f"alt{census}"]),
                                       "focal":zscore(predictor)})
            valid = model_data.dropna()
            X = np.column_stack((np.ones(len(valid)), valid[["height","focal"]]))
            y = valid.response.to_numpy()
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            df = len(y) - X.shape[1]
            covariance = np.linalg.inv(X.T @ X) * np.sum((y - X @ beta)**2) / df
            se = np.sqrt(np.diag(covariance))
            t95 = stats.t.ppf(0.975, df)
            for name,b,s in zip(("intercept","height",endpoint),beta,se):
                coefs.append({"census": f"S{census}", "day":day, "model":endpoint, "term":name,
                              "focal": name==endpoint, "n":len(y), "estimate":b, "std_error":s,
                              "p_value": 2*stats.t.sf(abs(b/s),df),
                              "conf_low": b-t95*s, "conf_high": b+t95*s})
            points = np.linspace(valid.focal.min(), valid.focal.max(), 150)
            design = np.column_stack((np.ones(len(points)),np.zeros(len(points)),points))
            fitted = design @ beta
            mean_se = np.sqrt(np.einsum("ij,jk,ik->i",design,covariance,design))
            predictions.extend({"census":f"S{census}","day":day,"model":endpoint,"predictor_z":x,
                                "fit":fit,"conf_low":low,"conf_high":high}
                               for x,fit,low,high in zip(points,fitted,fitted-t95*mean_se,fitted+t95*mean_se))
    results = pd.DataFrame(coefs)
    results.loc[results.focal,"q_BH_primary"] = bh_adjust(results.loc[results.focal,"p_value"])
    results.to_csv(out_dir / "temporal_fitness_coefficients.csv",index=False)
    pd.DataFrame(predictions).to_csv(out_dir / "figure_3CD_fitness_predictions.csv",index=False)
    return results[results.focal].copy()


def phenotype_statistics(field, plant, herb, out_dir, dictionary_file):
    # Report sample moments on the original scale, except the composite indices.
    series = pd.concat([field, herb.filter(regex=r"^herbivore_pressure_")], axis=1)
    traits = (
        "height_slope","rgr",*HEIGHT[1:],*CHEMISTRY,
        *(f"herbivore_pressure_{day}_zmean" for day in DAYS),
        *HERBIVORE_COUNTS,*DAMAGE,"damage_AUC","damage_slope",*RESISTANCE,
        "resistance_AUC","seeds","wi_fitness",
    )
    rows = []
    for trait in traits:
        s = series[trait].dropna()
        rows.append({"variable":trait,"n":len(s),"mean":s.mean(),"median":s.median(),
                     "sd":s.std(ddof=1),"min":s.min(),"max":s.max()})
    table = pd.DataFrame(rows)
    dictionary = pd.read_csv(dictionary_file)
    definitions = dictionary[["variable", "definition", "scale_or_unit", "transformation"]]
    definitions = definitions.assign(variable=definitions.variable.replace({"cluster_ld45":"cluster_ld_45"}))
    table = table.merge(definitions, on="variable", how="left", validate="one_to_one")
    assert table.definition.notna().all()
    table = table[["variable","definition","scale_or_unit","transformation","n","mean","median","sd","min","max"]]
    table.to_csv(out_dir / "table_S1_phenotype_statistics.csv",index=False)
    raw_z = zscore(pd.concat([plant.drop(columns=["survival_binary","wi_fitness_log1p"]),herb],axis=1))
    raw_z.to_csv(out_dir / "figure_S1_standardized_traits.csv")
    return table
