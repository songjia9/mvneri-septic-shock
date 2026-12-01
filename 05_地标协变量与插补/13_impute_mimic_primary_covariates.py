"""Apply the archived MIMIC-IV imputation engine to one analysis variant."""
import argparse
import json
from pathlib import Path

import miceforest as mf
import numpy as np
import pandas as pd

WORK = Path(__file__).resolve().parents[1]


def run(variant):
    data = pd.read_csv(WORK / f"private/{variant}_mimic.csv")
    assert len(data) == 4540 and data.stay_id.is_unique
    continuous = ("age", "sofa_non_cv", "baseline_lactate", "map_mmhg", "charlson", "fluid_balance_ml")
    categories = ["trajectory_class", "gender", "icu_death", "hosp_death"]
    if "infection_site" in data:
        categories.append("infection_site")
    variables = ["trajectory_class", "age", "gender", "sofa_non_cv", "baseline_lactate", "map_mmhg", "charlson"]
    if "infection_site" in data:
        variables.append("infection_site")
    variables.extend(["fluid_balance_ml", "icu_death", "hosp_death"])
    cutpoints = {}
    for name in continuous:
        lo, hi = data[name].quantile([0.01, 0.99])
        cutpoints[name] = [float(lo), float(hi)]
        data[name] = data[name].clip(lo, hi)
    inputs = data[variables].copy()
    for name in categories:
        inputs[name] = inputs[name].astype("category")
    missing = inputs.isna().sum()
    targets = ["sofa_non_cv", "map_mmhg", "baseline_lactate"]
    assert set(missing.index[missing > 0]) == set(targets)
    assert missing.max() / len(data) <= 0.4
    schema = {name: [v for v in variables if v != name] for name in targets}
    kernel = mf.ImputationKernel(
        inputs, num_datasets=10, variable_schema=schema, mean_match_candidates=5,
        save_all_iterations_data=True, random_state=20261015,
    )
    kernel.mice(10, verbose=True, num_threads=4, verbosity=-1)
    for i in range(10):
        completed = kernel.complete_data(dataset=i)
        assert completed[targets].notna().all().all()
        result = data.copy()
        for name in targets:
            keep = data[name].notna()
            assert np.array_equal(completed.loc[keep, name], data.loc[keep, name])
            result[name] = completed[name].to_numpy()
        result.to_csv(WORK / f"private/{variant}_mimic_imp{i+1:02d}.csv", index=False)
    audit = {
        "variant": variant, "engine": "miceforest", "version": mf.__version__,
        "n": len(data), "seed": 20261015, "datasets": 10, "iterations": 10,
        "mean_match_candidates": 5, "predictor_schema": schema, "missing": missing.to_dict(),
        "winsor_cutpoints": cutpoints,
    }
    (WORK / f"results/{variant}_mimic_imputation.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("variant", choices=["main", "strict", "culture"])
    run(parser.parse_args().variant)
