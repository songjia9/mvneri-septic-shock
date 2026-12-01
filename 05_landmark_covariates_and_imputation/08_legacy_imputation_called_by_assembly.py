"""Reuse the V8 random-forest MICE settings in the relabelled MIMIC cohort."""
import json
from pathlib import Path

import miceforest as mf
import pandas as pd

root = Path(__file__).resolve().parents[1]
work = root / "private/Figure_3_4"
source = pd.read_csv(work / "MIMIC_landmark.csv")
assert source.stay_id.is_unique
continuous = [
    "age", "sofa_non_cv", "baseline_lactate", "map_mmhg",
    "charlson", "fluid_balance_ml",
]
cutpoints = {}
for name in continuous:
    lo, hi = source[name].quantile([0.01, 0.99])
    cutpoints[name] = {"p01": float(lo), "p99": float(hi)}
    source[name] = source[name].clip(lower=lo, upper=hi)
predictors = ["trajectory_class", "age", "gender", "sofa_non_cv",
              "baseline_lactate", "map_mmhg", "charlson", "infection_site",
              "fluid_balance_ml", "icu_death", "hosp_death"]
targets = ["sofa_non_cv", "map_mmhg"]
input_data = source[predictors].copy()
for name in ("trajectory_class", "gender", "infection_site", "icu_death", "hosp_death"):
    input_data[name] = input_data[name].astype("category")
missing = input_data.isna().sum().to_dict()
assert all(missing[name] == 0 for name in predictors if name not in targets)
assert all(0 < missing[name] / len(source) <= 0.4 for name in targets)
schema = {name: [p for p in predictors if p != name] for name in targets}
kernel = mf.ImputationKernel(
    input_data, num_datasets=10, variable_schema=schema, mean_match_candidates=5,
    save_all_iterations_data=True, random_state=20261015,
)
kernel.mice(10, verbose=True, num_threads=4, verbosity=-1)
for i in range(10):
    completed = kernel.complete_data(dataset=i)
    result = source.copy()
    for name in targets:
        result[name] = completed[name].to_numpy()
    assert result[targets].notna().all().all()
    result.to_csv(work / f"MIMIC_imp{i+1:02d}.csv", index=False)
audit = {"n": len(source), "engine": "miceforest", "version": mf.__version__,
         "seed": 20261015, "datasets": 10, "iterations": 10, "predictors": predictors,
         "imputed_columns": targets, "missing": missing, "winsor_cutpoints": cutpoints}
(root / "audit/Figure_4_MIMIC_MI.json").write_text(json.dumps(audit, indent=2) + "\n")
