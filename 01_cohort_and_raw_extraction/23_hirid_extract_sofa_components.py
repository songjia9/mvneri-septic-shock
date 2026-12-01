#!/usr/bin/env python3
"""HiRID Q3b baseline non-cardiovascular SOFA near each tv.

The cohort-definition SOFA remains in the previously validated
hirid_q3b_sofa.csv. This pass independently anchors raw observations to tv,
which prevents truncation when t_suspicion and tv are far apart.
"""

import csv
from collections import Counter
from datetime import timedelta

import q3b_hirid_sofa_v1_3_corrected as q3b

OUT = q3b.OUT / "hirid_q3b_sofa_baseline.csv"
NON_CV_VID = {vid: name for vid, name in q3b.VID.items()
              if name not in {"map_inv", "map_noninv"}}
ORGAN_NAMES = ("resp", "coag", "liver", "cns", "renal")


def choose_baseline(tv_time, data, urine):
    rolled = {name: q3b.rolling_max(data[name]) for name in
              ("resp", "coag", "liver", "cns", "renal_creat")}
    urine_roll = q3b.rolling_urine(urine)
    candidates = []
    # Index k evaluates at tv-48h+k; k=24..49 is tv-24h through tv+1h.
    for k in range(24, 50):
        creat = rolled["renal_creat"][k]
        urine_score = urine_roll[k]
        renal = max((x for x in (creat, urine_score) if x != q3b.MISSING),
                    default=q3b.MISSING)
        parts = (rolled["resp"][k], rolled["coag"][k], rolled["liver"][k],
                 rolled["cns"][k], renal)
        n_present = sum(x != q3b.MISSING for x in parts)
        if n_present:
            # Closest to tv; prefer a pre-tv evaluation in an exact tie.
            candidates.append((abs(k - 48), k > 48, k, parts, n_present))
    if not candidates:
        return None
    _, _, k, parts, n_present = min(candidates)
    at = tv_time - timedelta(hours=48) + timedelta(hours=k)
    total = sum(x for x in parts if x != q3b.MISSING)
    return total, at, parts, n_present


def main():
    tv = q3b.load_tv()
    print(f"Q3b baseline: tv admissions={len(tv)}", flush=True)
    scores, events, urine, scan_counts = q3b.scan_observation(tv, target_vid=NON_CV_VID)
    # The covariate window ends at tv+1h. Prevent a later FiO2/GCS component
    # from pairing backward into the chosen score across that boundary.
    last_allowed_second = 73 * 3600  # origin=tv-72h
    for series in events.values():
        for name, values in series.items():
            series[name] = [item for item in values if item[0] <= last_allowed_second]
    pair_counts = q3b.add_pairs(scores, events)
    q3b.OUT.mkdir(parents=True, exist_ok=True)
    counts = Counter()
    with OUT.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "tv_datetime", "sofa_non_cv", "sofa_time",
                         "n_missing_organs", *ORGAN_NAMES])
        for pid, at in sorted(tv.items(), key=lambda item: int(item[0])):
            selected = choose_baseline(at, scores.get(pid, q3b.new_scores()),
                                       urine.get(pid, {}))
            if selected is None:
                writer.writerow([pid, at.isoformat(sep=" "), "", "", 5, "", "", "", "", ""])
                counts["all_five_organs_missing"] += 1
                continue
            total, when, parts, n_present = selected
            writer.writerow([pid, at.isoformat(sep=" "), total,
                             when.isoformat(sep=" "), 5 - n_present,
                             *("" if x == q3b.MISSING else x for x in parts)])
            counts["scored"] += 1
            counts["sofa_ge2"] += total >= 2
            counts["exact_tv_time"] += when == at
            counts[f"missing_{5 - n_present}_organs"] += 1
    print(f"[baseline] {dict(counts)}", flush=True)
    print(f"[baseline] output={OUT}", flush=True)


if __name__ == "__main__":
    main()
