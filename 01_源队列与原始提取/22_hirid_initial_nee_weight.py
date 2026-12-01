#!/usr/bin/env python3
"""HiRID Q3 Parts A-C: nearest weight and hourly NEE, primary v1.3 cohort.

Uses only Python stdlib. For 50 GB of observation CSV, mmap searches the
terminal variable-id field before parsing matching weight lines. This is a
read-only projection; the original data files are never changed.
"""

import csv
import glob
import math
import mmap
import statistics
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path("/path/to/VNERi/数据和代码")
OBS_GLOB = "/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv"
TV_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_tv.csv"
RATES_CSV = ROOT / "hirid_q2_v1_3_exclude_1000462/hirid_q2_pressor_rates.csv"
OUT = ROOT / "hirid_q3_v1_3_parts_abc"
WEIGHT_ID = "10000400"
HR_ID = "200"                   # Checked against local variable reference
DAP_IDS = ("120", "620")        # Invasive and noninvasive diastolic BP
EXPECTED_IDS = {"1000656", "1000657", "1000649", "1000650", "112", "113"}
ZERO_STATUS = "zero_dose"
POSITIVE_STATUS = "valid_positive"


def percentile(values, proportion):
    if not values:
        return None
    x = (len(values) - 1) * proportion
    low, high = math.floor(x), math.ceil(x)
    return values[low] + (values[high] - values[low]) * (x - low)


def display(value, places=6):
    return "NA" if value is None else f"{value:.{places}f}"


def cell(value):
    return "" if value is None else format(value, ".12g")


def load_tv():
    if not TV_CSV.is_file():
        raise FileNotFoundError(TV_CSV)
    tv = {}
    with TV_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {"patientid", "tv_datetime"}.issubset(reader.fieldnames):
            raise ValueError("Q1 tv CSV schema mismatch")
        for row in reader:
            pid = row["patientid"].strip()
            if pid in tv:
                raise ValueError(f"Duplicate patientid in Q1 tv: {pid}")
            tv[pid] = datetime.fromisoformat(row["tv_datetime"].strip())
    return tv


def scan_weights(files, tv):
    data = defaultdict(list)
    counts = Counter()
    needle = b",10000400"
    for index, path in enumerate(files, 1):
        with open(path, "rb") as handle:
            with mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                start = 0
                while True:
                    found = mm.find(needle, start)
                    if found == -1:
                        break
                    end = mm.find(b"\n", found)
                    if end == -1:
                        end = len(mm)
                    line_start = mm.rfind(b"\n", 0, found) + 1
                    line = mm[line_start:end].decode("utf-8-sig").rstrip("\r")
                    start = end + 1
                    try:
                        row = next(csv.reader([line]))
                    except csv.Error:
                        counts["bad_csv_line"] += 1
                        continue
                    # datetime,entertime,patientid,status,stringvalue,type,value,variableid
                    if len(row) != 8 or row[-1].strip() != WEIGHT_ID:
                        counts["needle_false_hit_or_schema_error"] += 1
                        continue
                    counts["all_weight_raw"] += 1
                    pid = row[2].strip()
                    if pid not in tv:
                        continue
                    counts["tv_weight_raw"] += 1
                    try:
                        status = int(row[3].strip())
                        at = datetime.fromisoformat(row[0].strip())
                        value = float(row[6].strip())
                    except ValueError:
                        counts["bad_status_time_or_value"] += 1
                        continue
                    if status & (2 | 32):
                        counts["invalid_or_not_measured_status"] += 1
                        continue
                    if not math.isfinite(value) or value <= 0 or value > 300:
                        counts["out_of_range_or_nonfinite_weight"] += 1
                        continue
                    if status & 1:
                        counts["status_out_of_range_but_numeric_in_range"] += 1
                    data[pid].append((at, value, status))
                    counts["usable_weight_rows"] += 1
        if index % 25 == 0 or index == len(files):
            print(f"  observation scanned {index}/{len(files)} partitions", flush=True)
    return data, counts


def select_weight(data, tv):
    result = {}
    age_hours = []
    counts = Counter()
    for pid, rows in data.items():
        # Nearest absolute time; before-tv record wins an exact-distance tie.
        at, value, status = min(rows, key=lambda item: (abs((item[0] - tv[pid]).total_seconds()),
                                                        item[0] > tv[pid], item[0]))
        delta_hours = (at - tv[pid]).total_seconds() / 3600
        result[pid] = (value, at, delta_hours, status, len(rows))
        age_hours.append(abs(delta_hours))
        counts["post_tv"] += at > tv[pid]
        counts["pre_or_at_tv"] += at <= tv[pid]
        counts["distance_over_24h"] += abs(delta_hours) > 24
        counts["distance_over_7d"] += abs(delta_hours) > 7 * 24
    return result, sorted(age_hours), counts


def read_hourly_rates(tv):
    if not RATES_CSV.is_file():
        raise FileNotFoundError(RATES_CSV)
    rates = defaultdict(lambda: defaultdict(list))
    zero_hours = set()
    counts = Counter()
    with RATES_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"patientid", "pharmaid", "drug", "interval_start", "interval_end",
                    "rate_per_min", "rate_status"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"Q2 CSV schema mismatch: {reader.fieldnames}")
        for row in reader:
            pid = row["patientid"].strip()
            if pid not in tv:
                continue
            vid = row["pharmaid"].strip()
            if vid not in EXPECTED_IDS:
                counts["excluded_other_pharmaid"] += 1
                continue
            status = row["rate_status"].strip()
            if status not in {POSITIVE_STATUS, ZERO_STATUS}:
                counts[f"skip_{status}"] += 1
                continue
            try:
                start = datetime.fromisoformat(row["interval_start"].strip())
                end = datetime.fromisoformat(row["interval_end"].strip())
            except ValueError:
                counts["bad_interval_time"] += 1
                continue
            if end <= start:
                counts["nonpositive_interval_after_q2"] += 1
                continue
            midpoint = start + (end - start) / 2
            hour = int((midpoint - tv[pid]).total_seconds() // 3600)
            if not 0 <= hour < 24:
                counts["outside_tv_24h"] += 1
                continue
            key = (pid, hour)
            if status == ZERO_STATUS:
                zero_hours.add(key)
                counts["zero_boundary_in_24h"] += 1
                continue
            rate = float(row["rate_per_min"])
            if not math.isfinite(rate) or rate <= 0:
                counts["invalid_positive_rate"] += 1
                continue
            drug = row["drug"].strip().upper()
            if drug not in {"NE", "EPI", "VASO"}:
                counts["bad_drug"] += 1
                continue
            rates[key][drug].append(rate)
            counts[f"positive_{drug}_in_24h"] += 1
    return rates, zero_hours, counts


def main():
    tv = load_tv()
    print(f"Q3 Parts A-C primary v1.3: tv admissions={len(tv)}", flush=True)
    obs_files = sorted(glob.glob(OBS_GLOB))
    if not obs_files:
        raise FileNotFoundError(OBS_GLOB)
    print(f"[A] Weight ID {WEIGHT_ID}; observation partitions={len(obs_files)}", flush=True)
    weight_rows, weight_scan = scan_weights(obs_files, tv)
    selected, weight_age, weight_counts = select_weight(weight_rows, tv)
    OUT.mkdir(parents=True, exist_ok=True)
    weight_path = OUT / "hirid_q3_weight.csv"
    with weight_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "weight_kg", "weight_datetime", "hours_from_tv",
                         "status", "n_usable_weight_records"])
        for pid in sorted(tv, key=int):
            if pid in selected:
                value, at, delta, status, n = selected[pid]
                writer.writerow([pid, cell(value), at.isoformat(sep=" "), cell(delta), status, n])
            else:
                writer.writerow([pid, "", "", "", "", 0])
    weights = sorted(item[0] for item in selected.values())
    print(f"  weights={len(selected)}/{len(tv)} ({len(selected)/len(tv):.2%}); "
          f"P1/P50/P99={display(percentile(weights,.01),2)}/"
          f"{display(percentile(weights,.5),2)}/{display(percentile(weights,.99),2)} kg", flush=True)
    print(f"  weight scan={dict(weight_scan)}; selection={dict(weight_counts)}", flush=True)

    print("[B] Bin v1.3 Q2 interval rates by midpoint relative to tv", flush=True)
    rates, zero_hours, bin_counts = read_hourly_rates(tv)
    print(f"  bin counts={dict(bin_counts)}; hours with positive rate={len(rates)}; "
          f"hours with zero boundary={len(zero_hours)}", flush=True)

    nee_path = OUT / "hirid_q3_nee_hourly.csv"
    records = []
    outcomes = Counter()
    for pid, hour in sorted(set(rates) | zero_hours, key=lambda x: (int(x[0]), x[1])):
        drug_rates = rates.get((pid, hour), {})
        ne_raw = statistics.median(drug_rates.get("NE", [])) if drug_rates.get("NE") else 0.0
        epi_raw = statistics.median(drug_rates.get("EPI", [])) if drug_rates.get("EPI") else 0.0
        vaso = statistics.median(drug_rates.get("VASO", [])) if drug_rates.get("VASO") else 0.0
        has_positive = bool(ne_raw or epi_raw or vaso)
        value = selected.get(pid)
        if value is None:
            nee = ne_kg = epi_kg = None
            outcomes["hours_missing_weight"] += 1
        else:
            kg = value[0]
            ne_kg, epi_kg = ne_raw / kg, epi_raw / kg
            nee = ne_kg + epi_kg + 2.5 * vaso
            outcomes["hours_with_nee"] += 1
            outcomes["hours_positive_nee"] += nee > 0
            outcomes["hours_zero_nee"] += nee == 0
        outcomes["hours_positive_input"] += has_positive
        outcomes["hours_zero_only"] += not has_positive
        records.append((pid, hour, nee, ne_kg, epi_kg, vaso, ne_raw, epi_raw,
                        int(has_positive), len(drug_rates.get("NE", [])),
                        len(drug_rates.get("EPI", [])), len(drug_rates.get("VASO", []))))
    with nee_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "hour", "nee", "ne_ugkgmin", "epi_ugkgmin",
                         "vaso_umin", "ne_ugmin", "epi_ugmin", "has_positive_rate",
                         "n_ne_intervals", "n_epi_intervals", "n_vaso_intervals"])
        for pid, hour, nee, ne_kg, epi_kg, vaso, ne_raw, epi_raw, has_pos, n_ne, n_epi, n_vaso in records:
            writer.writerow([pid, hour, cell(nee), cell(ne_kg), cell(epi_kg),
                             cell(vaso), cell(ne_raw), cell(epi_raw), has_pos,
                             n_ne, n_epi, n_vaso])
    positive = sorted(item[2] for item in records if item[2] is not None and item[2] > 0)
    print(f"[C] NEE hourly rows={len(records)}; {dict(outcomes)}", flush=True)
    print("  positive NEE P1/P50/P99/max=" + "/".join(display(x) for x in
          (percentile(positive,.01), percentile(positive,.5),
           percentile(positive,.99), positive[-1] if positive else None)) +
          f"; n={len(positive)}", flush=True)
    print(f"outputs={weight_path}, {nee_path}; HR_ID={HR_ID}, DAP_IDS={DAP_IDS} "
          "(reference checked, not extracted in Parts A-C)", flush=True)


if __name__ == "__main__":
    main()
