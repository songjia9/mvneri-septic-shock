"""Re-impute the approved sensitivity cohorts without changing their labels."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import miceforest as mf
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1]
REV = OUT.parent / "V14_地标前协变量修正_20261128"
SENS = OUT.parent / "R1-M2_新版十项敏感性分析/private/MI"
TARGETED = Path("/tmp/vneri-two-sensitivity.n8hcV7/MI")
NAMES = ["classic_vneri", "early48", "posterior_ge_08", "ge10", "kotani7",
         "v8_frozen", "arterial", "c005", "strict40"]
FIXED = ["stay_id", "trajectory_class", "icu_death", "hosp_death",
         "icu_time_days", "hosp_time_days", "hosp_time_valid"]


def fit(name):
    index = NAMES.index(name)
    strict = name == "strict40"
    n_draws = 40 if strict else 10
    path = OUT / "private" / name
    path.mkdir(mode=0o700, exist_ok=True)
    main = pd.read_csv(REV / "private/main_mimic.csv")
    if strict:
        src = pd.read_csv(REV / "private/strict_mimic.csv")
        settings = json.loads((REV / "results/strict_mimic_imputation.json").read_text())
        seed = settings["seed"]
    else:
        inputs = TARGETED if name in ("arterial", "c005") else SENS
        src = pd.read_csv(inputs / name / "raw.csv").drop(columns=["infection_site"], errors="ignore")
        summary = main[["stay_id", "baseline_lactate"]].set_index("stay_id")
        assert src.stay_id.isin(summary.index).all()
        src["baseline_lactate"] = src.stay_id.map(summary.baseline_lactate)
        settings = json.loads((REV / "results/main_mimic_imputation.json").read_text())
        if name in ("arterial", "c005"):
            old = json.loads((TARGETED / name / "receipt.json").read_text())
            seed = old["seed"]
        else:
            seed = 20261124 + index
    assert src.stay_id.is_unique
    check = src[FIXED].merge(main[FIXED], on="stay_id", suffixes=("", "_main"), validate="one_to_one")
    assert len(check) == len(src)
    for var in FIXED[2:]:
        assert np.allclose(check[var], check[f"{var}_main"], equal_nan=True)
    src.to_csv(path / "raw.csv", index=False)
    for var, (lo, hi) in settings["winsor_cutpoints"].items():
        src[var] = src[var].clip(lo, hi)
    # Match the main run's predictor column order.
    names = ["trajectory_class", "age", "gender", "sofa_non_cv", "baseline_lactate",
             "map_mmhg", "charlson", "fluid_balance_ml", "icu_death", "hosp_death"]
    values = src[names].copy()
    for name_cat in ("trajectory_class", "gender", "icu_death", "hosp_death"):
        values[name_cat] = values[name_cat].astype("category")
    missing = values.isna().sum()
    targets = [v for v in ("sofa_non_cv", "map_mmhg", "baseline_lactate") if missing[v]]
    assert set(targets) == set(missing[missing > 0].index) and missing.max() / len(values) <= 0.4
    schema = {v: [p for p in names if p != v] for v in targets}
    kernel = mf.ImputationKernel(values, num_datasets=n_draws, variable_schema=schema,
                                 mean_match_candidates=5, save_all_iterations_data=True,
                                 random_state=seed)
    kernel.mice(10, num_threads=2, verbose=False, verbosity=-1)
    for i in range(n_draws):
        completed = kernel.complete_data(i)
        result = src.copy()
        for v in targets:
            obs = values[v].notna()
            assert np.array_equal(completed.loc[obs, v], values.loc[obs, v])
            result[v] = completed[v].to_numpy()
        assert result[names].notna().all().all()
        result.to_csv(path / f"imp{i+1:02d}.csv", index=False)
    receipt = dict(analysis=name, n=len(src), draws=n_draws, iterations=10, seed=seed,
                   missing=missing.to_dict(), predictor_schema=schema)
    (OUT / f"results/mi_{name}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"{name}: {len(src)} patients, {n_draws} completed data sets", flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=3) as pool:
        list(pool.map(fit, sys.argv[1:] or NAMES))
