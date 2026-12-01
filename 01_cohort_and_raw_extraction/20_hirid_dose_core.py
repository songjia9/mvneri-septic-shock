#!/usr/bin/env python3
"""HiRID Q2: infusion-interval pressor rates for the Q1 tv cohort.

The later row's givendose is the amount administered since the preceding
record of the same patient, pharmaid and infusionid. Rates are deliberately
not normalized by body weight: NE/EPI are µg/min, VASO is U/min.
"""

import csv
import glob
import heapq
import math
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path("/path/to/VNERi/数据和代码")
PHARMA_GLOB = "/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv"
TV_CSV = ROOT / "hirid_q1_results/hirid_q1_tv.csv"
OUT_DIR = ROOT / "hirid_q2_results"
OUT_RATES = OUT_DIR / "hirid_q2_pressor_rates.csv"
OUT_EXTREMES = OUT_DIR / "hirid_q2_extreme_rates.csv"

PRESSORS = {
    "1000656": ("NE", "ug"),
    "1000657": ("NE", "ug"),
    "1000462": ("NE", "ug"),
    "1000649": ("EPI", "ug"),
    "1000650": ("EPI", "ug"),
    "112": ("VASO", "u"),
    "113": ("VASO", "u"),
}
ROUTES = {"cv-inf", "iv-inf"}
MAX_INTERVAL_MIN = 24 * 60
FIELDS = ["patientid", "pharmaid", "drug", "infusionid", "interval_start",
          "interval_end", "minutes", "givendose", "doseunit", "rate_per_min",
          "rate_unit", "rate_status"]


def normalized_unit(value):
    return (value or "").strip().lower().replace("µ", "u").replace("μ", "u").replace(" ", "")


def iso(value):
    return value.isoformat(sep=" ") if value is not None else ""


def quantile(values, p):
    """Linear interpolation, matching ordinary continuous percentile reports."""
    if not values:
        return None
    x = (len(values) - 1) * p
    lo = math.floor(x)
    hi = math.ceil(x)
    return values[lo] + (values[hi] - values[lo]) * (x - lo)


def fmt(number):
    return "" if number is None else format(number, ".12g")


def load_tv():
    if not TV_CSV.is_file():
        raise FileNotFoundError(f"Missing required Q1 cohort: {TV_CSV}")
    with TV_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "patientid" not in reader.fieldnames:
            raise ValueError("Q1 tv CSV has no patientid column")
        ids = {row["patientid"].strip() for row in reader if row["patientid"].strip()}
    if not ids:
        raise ValueError("Q1 tv cohort is empty")
    return ids


def scan_records(files, tv_ids):
    # Keep zero-dose boundaries: a positive later row may follow a zero start.
    recs = defaultdict(list)
    count = Counter()
    required = {"patientid", "pharmaid", "givenat", "givendose", "doseunit",
                "route", "infusionid", "recordstatus"}
    for idx, path in enumerate(files, 1):
        with open(path, encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError(f"Unexpected pharma schema in {path}: {reader.fieldnames}")
            for row in reader:
                vid = row["pharmaid"].strip()
                if vid not in PRESSORS:
                    continue
                pid = row["patientid"].strip()
                if pid not in tv_ids:
                    continue
                count["pressor_rows_in_tv_cohort"] += 1
                if row["route"].strip().lower() not in ROUTES:
                    count["excluded_noninfusion_route"] += 1
                    continue
                try:
                    status = int(row["recordstatus"].strip())
                except ValueError:
                    count["excluded_bad_recordstatus"] += 1
                    continue
                if status & (2 | 32):
                    count["excluded_invalid_or_not_administered"] += 1
                    continue
                try:
                    at = datetime.fromisoformat(row["givenat"].strip())
                    dose = float(row["givendose"].strip())
                except ValueError:
                    count["excluded_bad_time_or_dose"] += 1
                    continue
                if not math.isfinite(dose) or dose < 0:
                    count["excluded_negative_or_nonfinite_dose"] += 1
                    continue
                infid = row["infusionid"].strip()
                if infid in {"", "0", "0.0"}:
                    count["excluded_missing_or_zero_infusionid"] += 1
                    continue
                recs[(pid, vid, infid)].append((at, dose, row["doseunit"].strip()))
                count["valid_infusion_rows_including_zero"] += 1
                if dose == 0:
                    count["zero_dose_boundary_rows"] += 1
        if idx % 50 == 0 or idx == len(files):
            print(f"  scanned {idx}/{len(files)} partitions", flush=True)
    return recs, count


def write_rates(recs):
    counts = Counter()
    distributions = defaultdict(list)
    extreme_heaps = defaultdict(list)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with OUT_RATES.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for (pid, vid, infid), rows in recs.items():
            drug, expected = PRESSORS[vid]
            rate_unit = "U/min" if drug == "VASO" else "µg/min"
            rows.sort(key=lambda row: row[0])
            prior = None
            for at, dose, unit in rows:
                minutes = None if prior is None else (at - prior).total_seconds() / 60
                record = {"patientid": pid, "pharmaid": vid, "drug": drug,
                          "infusionid": infid, "interval_start": iso(prior),
                          "interval_end": iso(at), "minutes": fmt(minutes),
                          "givendose": fmt(dose), "doseunit": unit,
                          "rate_per_min": "", "rate_unit": rate_unit,
                          "rate_status": ""}
                if prior is None:
                    status = "no_prior_record"
                elif minutes <= 0:
                    status = "nonpositive_interval"
                elif minutes > MAX_INTERVAL_MIN:
                    status = "interval_over_24h"
                elif normalized_unit(unit) != expected:
                    status = "unexpected_doseunit"
                elif dose == 0:
                    status = "zero_dose"
                    record["rate_per_min"] = "0"
                else:
                    status = "valid_positive"
                    rate = dose / minutes
                    record["rate_per_min"] = fmt(rate)
                    distributions[drug].append(rate)
                    candidate = (rate, pid, vid, infid, iso(prior), iso(at), minutes, dose, unit)
                    heap = extreme_heaps[drug]
                    if len(heap) < 20:
                        heapq.heappush(heap, candidate)
                    elif candidate > heap[0]:
                        heapq.heapreplace(heap, candidate)
                record["rate_status"] = status
                writer.writerow(record)
                counts[status] += 1
                counts[f"{drug}_{status}"] += 1
                # Preserve the actual preceding time, including zero-dose rows.
                prior = at

    with OUT_EXTREMES.open("w", encoding="utf-8-sig", newline="") as handle:
        fieldnames = ["drug", "rate_per_min", "rate_unit", "patientid", "pharmaid",
                      "infusionid", "interval_start", "interval_end", "minutes",
                      "givendose", "doseunit"]
        writer = csv.writer(handle)
        writer.writerow(fieldnames)
        for drug in sorted(extreme_heaps):
            unit = "U/min" if drug == "VASO" else "µg/min"
            for rate, pid, vid, infid, start, end, mins, dose, doseunit in sorted(extreme_heaps[drug], reverse=True):
                writer.writerow([drug, fmt(rate), unit, pid, vid, infid, start, end,
                                 fmt(mins), fmt(dose), doseunit])
    return counts, distributions


def main():
    ids = load_tv()
    files = sorted(glob.glob(PHARMA_GLOB))
    if not files:
        raise FileNotFoundError(f"No pharma partitions match {PHARMA_GLOB}")
    print(f"Q2 HiRID; Q1 tv admissions={len(ids)}; pharma partitions={len(files)}", flush=True)
    recs, scan_counts = scan_records(files, ids)
    print(f"Scan counts: {dict(scan_counts)}; infusion keys={len(recs)}", flush=True)
    status_counts, distributions = write_rates(recs)
    print(f"Interval counts: {dict(status_counts)}", flush=True)
    print("Drug, valid_positive_n, P1, P50, P99, max, unit", flush=True)
    for drug in ("NE", "EPI", "VASO"):
        values = distributions[drug]
        values.sort()
        unit = "U/min" if drug == "VASO" else "µg/min"
        print(f"{drug},{len(values)},{fmt(quantile(values, .01))},"
              f"{fmt(quantile(values, .5))},{fmt(quantile(values, .99))},"
              f"{fmt(values[-1] if values else None)},{unit}", flush=True)
    print(f"Rates: {OUT_RATES}\nTop-20 rates per drug: {OUT_EXTREMES}", flush=True)


if __name__ == "__main__":
    main()
