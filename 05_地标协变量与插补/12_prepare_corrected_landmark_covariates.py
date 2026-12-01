"""Build audited landmark inputs without modifying the V14 analysis archive."""
import argparse
import csv
from datetime import datetime, timedelta
import json
import math
import mmap
from pathlib import Path
import re

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
ANALYSIS = Path(__file__).resolve().parents[1]
PRIVATE = ANALYSIS / "private"
MODEL = ROOT / "修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4"
DATA = ROOT / "数据和代码"
FLUID = DATA / "septic_shock_mimiciv/fluid_heterogeneity_v1_1"
DAY = pd.Timedelta(hours=24)


def measurements(frame, *time_columns):
    for name in time_columns:
        frame[name] = pd.to_datetime(frame[name], format="mixed")
    return frame


def change_summary(old, new):
    return {
        "n": len(old),
        "old_missing": int(old.isna().sum()),
        "new_missing": int(new.isna().sum()),
        "changed_where_both_observed": int((old.notna() & new.notna() & old.ne(new)).sum()),
    }


def mimic():
    base = pd.read_csv(MODEL / "MIMIC_landmark.csv")
    clocks = measurements(pd.read_csv(FLUID / "inputs/cohort_times.csv", usecols=["stay_id", "tv"]), "tv")
    labs = measurements(pd.read_csv(FLUID / "audit/lactate_source_records.csv"), "charttime")
    labs = labs.merge(clocks[clocks.stay_id.isin(base.stay_id)], on="stay_id", validate="many_to_one")
    old = labs.groupby("stay_id").lactate.max()
    assert (base.stay_id.map(old) == base.baseline_lactate).all()
    restricted = labs[labs.charttime <= labs.tv + DAY].groupby("stay_id").lactate.max()
    main = base.assign(baseline_lactate=base.stay_id.map(restricted))
    assert len(main) == 4540 and main.stay_id.is_unique
    summary = {"mimic_landmark_lactate": change_summary(base.baseline_lactate, main.baseline_lactate)}
    main.drop(columns="infection_site").to_csv(PRIVATE / "main_mimic.csv", index=False)

    pre = measurements(pd.read_csv(PRIVATE / "mimic_strict_pre_tv.csv"), "lactate_time")
    pre = pre.merge(clocks, on="stay_id", validate="one_to_one")
    assert (pre.lactate_time < pre.tv).all() and (pre.lactate_time >= pre.tv - DAY).all()
    strict = main.assign(baseline_lactate=main.stay_id.map(pre.set_index("stay_id").lactate_pre_tv))
    strict.drop(columns="infection_site").to_csv(PRIVATE / "strict_mimic.csv", index=False)
    summary["mimic_strict_lactate"] = change_summary(main.baseline_lactate, strict.baseline_lactate)

    positive = measurements(
        pd.read_csv(PRIVATE / "mimic_culture_at_landmark.csv"), "charttime", "storetime"
    ).merge(clocks, on="stay_id", validate="one_to_one")
    assert (positive[["charttime", "storetime"]].le(positive.tv + DAY, axis=0)).all().all()
    specimen = positive.specimen.fillna("").str.lower()
    positive["classification"] = "other"
    for pattern, site in (
        ("peritoneal|ascit|bile|abdominal", "abdominal"), ("blood", "bloodstream"),
        ("urine", "urinary"), ("sputum|tracheal|bronch|bal", "lung"),
    ):
        positive.loc[specimen.str.contains(pattern, regex=True), "classification"] = site
    culture = main.assign(
        infection_site=main.stay_id.map(positive.set_index("stay_id").classification).fillna("unknown")
    )
    raw_culture = culture.infection_site.copy()
    assert raw_culture.value_counts().get("lung") == 1
    culture["infection_site"] = raw_culture.replace({"lung": "other"})
    culture.to_csv(PRIVATE / "culture_mimic.csv", index=False)
    transitions = pd.crosstab(base.infection_site.rename("V14"), culture.infection_site.rename("revised"))
    transitions.to_csv(ANALYSIS / "results/mimic_culture_transition.csv")
    summary["mimic_culture"] = {
        "n": len(culture), "n_matching_positive": len(positive),
        "changed_category": int(base.infection_site.ne(culture.infection_site).sum()),
        "old_counts": base.infection_site.value_counts().to_dict(),
        "unmerged_counts": raw_culture.value_counts().to_dict(),
        "new_counts": culture.infection_site.value_counts().to_dict(),
    }
    return summary


def hirid():
    base = pd.read_csv(MODEL / "HiRID_trajectory.csv")
    baseline = measurements(
        pd.read_csv(DATA / "model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv",
                    usecols=["patientid", "t_suspicion", "tv_datetime"]),
        "t_suspicion", "tv_datetime",
    )
    original = measurements(
        pd.read_csv(DATA / "hirid_q4_v1_3_results/hirid_q4_lactate.csv"), "lactate_time"
    )
    inputs = base[["patientid", "baseline_lactate"]].merge(baseline, validate="one_to_one").merge(
        original, validate="one_to_one"
    )
    assert (inputs.baseline_lactate == inputs.lactate_max).all()
    affected = inputs[inputs.lactate_time > inputs.tv_datetime + DAY]
    assert len(affected) == 19
    windows = {
        str(row.patientid).encode(): (row.t_suspicion.to_pydatetime() - timedelta(days=1),
                                     row.tv_datetime.to_pydatetime() + timedelta(days=1))
        for row in affected.itertuples()
    }
    files = sorted(Path("/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv").glob("part-*.csv"))
    assert len(files) == 250, "Incomplete raw HiRID observation archive"
    # An old eligible selection remains maximal in its preferred specimen source.
    # For affected stays, reproduce the archived selector on the full clipped window.
    pattern = re.compile(rb",(?:24000524|24000732|24000485)\r?$", re.MULTILINE)
    best = {}
    observed = dict.fromkeys(windows, 0)
    for number, file in enumerate(files, 1):
        with file.open("rb") as handle, mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as chunk:
            for match in pattern.finditer(chunk):
                start = chunk.rfind(b"\n", 0, match.start()) + 1
                line = chunk[start:match.end()].rstrip(b"\r")
                key = line.split(b",", 3)[2]
                if key not in windows:
                    continue
                at, _, _, status, _, _, value, variable = next(csv.reader([line.decode("utf-8")]))
                at = datetime.fromisoformat(at)
                observed[key] += 1
                if int(status) & 34 or not windows[key][0] <= at <= windows[key][1]:
                    continue
                value = float(value)
                if not math.isfinite(value) or value < 0:
                    continue
                # Arterial first, then maximum concentration, then earliest draw.
                order = (variable != "24000524", -value, at)
                if key not in best or order < best[key]:
                    best[key] = order
        if number % 25 == 0:
            print(f"HiRID observation partitions verified: {number}/{len(files)}", flush=True)
    assert all(observed.values()), "Raw scan did not identify every affected patient"
    revised_values = {int(key): -best[key][1] if key in best else math.nan for key in windows}
    corrected = base.copy()
    replace = corrected.patientid.isin(revised_values)
    corrected.loc[replace, "baseline_lactate"] = corrected.loc[replace, "patientid"].map(revised_values)
    corrected.to_csv(PRIVATE / "main_hirid.csv", index=False)
    monitor = pd.read_csv(ROOT / "修改_1/R1-M2_HiRID尺度与近似地标/private/post_landmark_monitoring.csv")
    landmark = base.patientid.isin(monitor.patientid) & base.icu_death.notna()
    assert landmark.sum() == 1563 and base.loc[landmark, "icu_death"].sum() == 281
    details = affected[["patientid", "lactate_time", "lactate_source", "baseline_lactate"]].copy()
    details["revised_lactate"] = details.patientid.map(revised_values)
    details["revised_time"] = details.patientid.map({int(key): record[2] for key, record in best.items()})
    details["revised_is_arterial"] = details.patientid.map({int(key): not record[0] for key, record in best.items()})
    details.to_csv(PRIVATE / "hirid_lactate_source_audit.csv", index=False)
    return {"hirid_lactate": change_summary(base.baseline_lactate, corrected.baseline_lactate),
            "hirid_landmark_lactate": change_summary(base.loc[landmark, "baseline_lactate"],
                                                      corrected.loc[landmark, "baseline_lactate"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("database", choices=["mimic", "hirid"])
    database = parser.parse_args().database
    summary = {"mimic": mimic, "hirid": hirid}[database]()
    (ANALYSIS / f"results/{database}_covariate_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
