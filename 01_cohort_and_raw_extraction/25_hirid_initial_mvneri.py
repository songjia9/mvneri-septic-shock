#!/usr/bin/env python3
"""HiRID Q3 Parts D/E: hourly DAP/HR, mVNERi, and two-hour windows.

The 50 GB observation CSV is read without changing it. A terminal-variable-ID
regex projects only IDs 120, 620 and 200 before decoding numeric records.
All computations use the Q1/Q2/Q3 primary v1.3 inputs.
"""

import csv
import glob
import math
import mmap
import re
import statistics
from array import array
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path("/path/to/VNERi/数据和代码")
OBS_GLOB = "/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv"
TV_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_tv.csv"
NEE_CSV = ROOT / "hirid_q3_v1_3_parts_abc/hirid_q3_nee_hourly.csv"
OUT = ROOT / "hirid_q3d_v1_3_results"
DAP_INV = "120"
DAP_NONINV = "620"
HR = "200"
DAP_RANGE = (20, 120)
HR_RANGE = (30, 200)
ID_PATTERN = re.compile(rb",(?:120|620|200)\r?(?:\n|$)")


def scalar(value):
    return "" if value is None else format(value, ".12g")


def quantile(values, fraction):
    if not values:
        return None
    x = (len(values) - 1) * fraction
    lo, hi = math.floor(x), math.ceil(x)
    return values[lo] + (values[hi] - values[lo]) * (x - lo)


def fmt(value, digits=4):
    return "NA" if value is None else f"{value:.{digits}f}"


def load_tv():
    if not TV_CSV.is_file():
        raise FileNotFoundError(TV_CSV)
    tv = {}
    with TV_CSV.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            pid = row["patientid"].strip()
            if pid in tv:
                raise ValueError(f"Duplicate tv patientid: {pid}")
            tv[pid] = datetime.fromisoformat(row["tv_datetime"].strip())
    return tv


def scan_vitals(files, tv):
    # Exact medians require retaining values within each patient-hour-source.
    # Compact numeric arrays avoid Python-float overhead for dense monitor data.
    grouped = defaultdict(lambda: array("d"))
    counts = Counter()
    for index, path in enumerate(files, 1):
        with open(path, "rb") as handle:
            with mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                for match in ID_PATTERN.finditer(mm):
                    counts["matching_variable_rows_all"] += 1
                    first = mm.rfind(b"\n", 0, match.start()) + 1
                    line = mm[first:match.end()].rstrip(b"\r\n")
                    cols = line.split(b",")
                    if len(cols) != 8:
                        try:
                            cols = [x.encode() for x in next(csv.reader([line.decode("utf-8-sig")]))]
                        except (csv.Error, UnicodeDecodeError):
                            counts["bad_csv_line"] += 1
                            continue
                    if len(cols) != 8:
                        counts["bad_column_count"] += 1
                        continue
                    vid = cols[7].decode("ascii", "ignore").strip()
                    if vid not in {DAP_INV, DAP_NONINV, HR}:
                        counts["bad_variable_id"] += 1
                        continue
                    pid = cols[2].decode("ascii", "ignore").strip()
                    if pid not in tv:
                        continue
                    counts["matching_variable_rows_tv"] += 1
                    try:
                        status = int(cols[3].strip())
                        at = datetime.fromisoformat(cols[0].decode("ascii").strip())
                        value = float(cols[6].strip())
                    except ValueError:
                        counts["bad_status_time_or_value"] += 1
                        continue
                    if status & (2 | 32):
                        counts["invalid_or_not_measured"] += 1
                        continue
                    if not math.isfinite(value):
                        counts["nonfinite_value"] += 1
                        continue
                    if vid == HR:
                        if not HR_RANGE[0] <= value <= HR_RANGE[1]:
                            counts["HR_outside_range"] += 1
                            continue
                    elif not DAP_RANGE[0] <= value <= DAP_RANGE[1]:
                        counts["DAP_outside_range"] += 1
                        continue
                    hour = int((at - tv[pid]).total_seconds() // 3600)
                    if not 0 <= hour < 24:
                        counts["outside_tv_24h"] += 1
                        continue
                    grouped[(pid, hour, vid)].append(value)
                    counts[f"accepted_{vid}"] += 1
        if index % 25 == 0 or index == len(files):
            print(f"  observation scanned {index}/{len(files)} partitions", flush=True)
    return grouped, counts


def build_vitals(grouped):
    by_hour = defaultdict(dict)
    for (pid, hour, vid), values in grouped.items():
        by_hour[(pid, hour)][vid] = statistics.median(values)
    records = {}
    counts = Counter()
    for key, vals in by_hour.items():
        dap = vals.get(DAP_INV)
        source = "invasive" if dap is not None else ""
        if dap is None:
            dap = vals.get(DAP_NONINV)
            source = "noninvasive" if dap is not None else ""
        hr = vals.get(HR)
        records[key] = (dap, source, hr, len(grouped.get((*key, DAP_INV), ())),
                        len(grouped.get((*key, DAP_NONINV), ())), len(grouped.get((*key, HR), ())))
        counts[f"DAP_{source}"] += dap is not None
        counts["HR_present"] += hr is not None
        counts["DAP_and_HR"] += dap is not None and hr is not None
        counts["no_DAP"] += dap is None
        counts["no_HR"] += hr is None
        counts["both_DAP_sources"] += DAP_INV in vals and DAP_NONINV in vals
    return records, counts


def load_nee():
    if not NEE_CSV.is_file():
        raise FileNotFoundError(NEE_CSV)
    data = {}
    counts = Counter()
    with NEE_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {"patientid", "hour", "nee"}.issubset(reader.fieldnames):
            raise ValueError("Q3 Part C hourly NEE schema mismatch")
        for row in reader:
            key = (row["patientid"].strip(), int(row["hour"].strip()))
            if key in data:
                raise ValueError(f"Duplicate hourly NEE key: {key}")
            raw = row["nee"].strip()
            value = float(raw) if raw else None
            if value is not None and not math.isfinite(value):
                raise ValueError(f"Nonfinite NEE at {key}")
            data[key] = value
            counts["all_nee_rows"] += 1
            counts["nee_positive"] += value is not None and value > 0
            counts["nee_zero"] += value == 0 if value is not None else False
            counts["nee_missing"] += value is None
    return data, counts


def main():
    tv = load_tv()
    files = sorted(glob.glob(OBS_GLOB))
    if not files:
        raise FileNotFoundError(OBS_GLOB)
    print(f"Q3 Parts D/E v1.3: tv admissions={len(tv)}, observation partitions={len(files)}", flush=True)
    grouped, scan_counts = scan_vitals(files, tv)
    vitals, coverage = build_vitals(grouped)
    print(f"[D] source scan={dict(scan_counts)}", flush=True)
    print(f"[D] vital hours={len(vitals)}; coverage={dict(coverage)}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    vital_path = OUT / "hirid_q3d_vitals_hourly.csv"
    with vital_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "hour", "dap", "dap_source", "hr",
                         "n_dap_invasive", "n_dap_noninvasive", "n_hr"])
        for (pid, hour), (dap, src, hr, n_i, n_n, n_h) in sorted(vitals.items(),
                                                               key=lambda x: (int(x[0][0]), x[0][1])):
            writer.writerow([pid, hour, scalar(dap), src, scalar(hr), n_i, n_n, n_h])

    nee, nee_counts = load_nee()
    mv = {}
    gaps = Counter()
    for key, value in nee.items():
        if value is None:
            gaps["missing_NEE"] += 1
            continue
        if value <= 0:
            gaps["nonpositive_NEE"] += 1
            continue
        vital = vitals.get(key)
        if vital is None:
            gaps["no_vital_record"] += 1
            continue
        dap, source, hr, *_ = vital
        if dap is None:
            gaps["missing_DAP"] += 1
        if hr is None:
            gaps["missing_HR"] += 1
        if dap is None or hr is None:
            continue
        mv[key] = (dap / (value * hr), dap, source, hr, value)
    print(f"[E] NEE input={dict(nee_counts)}; missingness={dict(gaps)}; "
          f"mVNERi hours={len(mv)}", flush=True)

    mv_path = OUT / "hirid_q3d_mvneri_hourly.csv"
    with mv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "hour", "mvneri", "dap", "dap_source", "hr", "nee"])
        for (pid, hour), (value, dap, src, hr, nee_value) in sorted(mv.items(),
                                                                   key=lambda x: (int(x[0][0]), x[0][1])):
            writer.writerow([pid, hour, scalar(value), scalar(dap), src,
                             scalar(hr), scalar(nee_value)])

    windows = defaultdict(list)
    for (pid, hour), (value, *_rest) in mv.items():
        windows[(pid, hour // 2 + 1)].append(value)
    win_rows = [(pid, window, statistics.median(values), len(values))
                for (pid, window), values in windows.items()]
    win_rows.sort(key=lambda x: (int(x[0]), x[1]))
    win_path = OUT / "hirid_q3d_mvneri_windows.csv"
    with win_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "window", "mvneri_med", "n_hours"])
        for pid, window, value, n_hours in win_rows:
            writer.writerow([pid, window, scalar(value), n_hours])

    distribution = sorted(item[0] for item in mv.values())
    by_patient = Counter(pid for pid, _window in windows)
    trajectory = {pid for pid, n in by_patient.items() if n >= 6}
    print("[E] mVNERi P1/P50/P99/max=" + "/".join(fmt(x) for x in
          (quantile(distribution,.01), quantile(distribution,.5),
           quantile(distribution,.99), distribution[-1] if distribution else None)) +
          f"; n={len(distribution)}", flush=True)
    print(f"[E] valid windows={len(win_rows)}; admissions with any window={len(by_patient)}; "
          f"admissions with >=6 windows={len(trajectory)}/{len(tv)}", flush=True)
    print(f"outputs={vital_path}, {mv_path}, {win_path}", flush=True)


if __name__ == "__main__":
    main()
