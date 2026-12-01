#!/usr/bin/env python3
"""HiRID Q4: combine two-dose infection, 24h SOFA, tv, and lactate.

Input definitions follow the user's Q4 v1 script. The 50 GB observation table
is scanned read-only for three terminal lactate variable IDs. An arterial
value has priority when any arterial lactate exists in the ±24h window.
"""

import csv
import glob
import math
import mmap
import re
from collections import Counter
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path("/path/to/VNERi/数据和代码")
ABX_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_abx_96h_screen.csv"
SOFA_CSV = ROOT / "hirid_q3b_v1_3_results/hirid_q3b_sofa.csv"
TV_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_tv.csv"
WINDOWS_CSV = ROOT / "hirid_q3d_v1_3_results/hirid_q3d_mvneri_windows.csv"
OBS_GLOB = "/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv"
OUT = ROOT / "hirid_q4_v1_3_results"
ART = "24000524"
VEN = {"24000732", "24000485"}
PATTERN = re.compile(rb",(?:24000524|24000732|24000485)\r?(?:\n|$)")


def load_inputs():
    anchors = {}
    with ABX_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"patientid", "qualifies_2_doses_96h", "t_suspicion"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"ABX screen schema mismatch: {reader.fieldnames}")
        for row in reader:
            if row["qualifies_2_doses_96h"].strip() != "1" or not row["t_suspicion"].strip():
                continue
            pid = row["patientid"].strip()
            if pid in anchors:
                raise ValueError(f"Duplicate ABX patientid: {pid}")
            anchors[pid] = datetime.fromisoformat(row["t_suspicion"].strip())
    sofa = {}
    with SOFA_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"patientid", "sofa_max_window", "sepsis3"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"SOFA schema mismatch: {reader.fieldnames}")
        for row in reader:
            pid = row["patientid"].strip()
            if pid in sofa:
                raise ValueError(f"Duplicate SOFA patientid: {pid}")
            if pid not in anchors:
                raise ValueError(f"SOFA patientid missing ABX anchor: {pid}")
            score = int(row["sofa_max_window"].strip())
            positive = int(row["sepsis3"].strip())
            if positive != int(score >= 2):
                raise ValueError(f"SOFA threshold mismatch: {pid}")
            if positive:
                sofa[pid] = score
            else:
                sofa[pid] = None
    if set(sofa) != set(anchors):
        raise ValueError("SOFA and ABX patientid sets differ")
    tv = {}
    with TV_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"patientid", "tv_datetime", "tv_drug"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"TV schema mismatch: {reader.fieldnames}")
        for row in reader:
            pid = row["patientid"].strip()
            if pid in tv:
                raise ValueError(f"Duplicate TV patientid: {pid}")
            tv[pid] = (datetime.fromisoformat(row["tv_datetime"].strip()), row["tv_drug"].strip())
    return anchors, sofa, tv


def keep_max(old, value, at):
    if old is None or value > old[0] or (value == old[0] and at < old[1]):
        return (value, at)
    return old


def scan_lactate(anchors, sepsis):
    files = sorted(glob.glob(OBS_GLOB))
    if len(files) != 250:
        raise ValueError(f"Expected 250 observation partitions, found {len(files)}")
    maxima = {}  # pid -> [arterial max or None, venous max or None]
    counts = Counter()
    for index, path in enumerate(files, 1):
        with open(path, "rb") as handle:
            with mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                for match in PATTERN.finditer(mm):
                    counts["matching_id_all"] += 1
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
                    if vid != ART and vid not in VEN:
                        counts["bad_variable_id"] += 1
                        continue
                    pid = cols[2].decode("ascii", "ignore").strip()
                    if pid not in sepsis:
                        continue
                    counts["matching_id_sepsis"] += 1
                    try:
                        status = int(cols[3].strip())
                        at = datetime.fromisoformat(cols[0].decode("ascii").strip())
                        value = float(cols[6].strip())
                    except ValueError:
                        counts["bad_status_time_value"] += 1
                        continue
                    if status & (2 | 32):
                        counts["invalid_or_not_measured"] += 1
                        continue
                    if not math.isfinite(value) or value < 0:
                        counts["nonfinite_or_negative"] += 1
                        continue
                    if abs((at - anchors[pid]).total_seconds()) > 24 * 3600:
                        counts["outside_suspicion_24h"] += 1
                        continue
                    source_idx = 0 if vid == ART else 1
                    pair = maxima.get(pid)
                    if pair is None:
                        pair = [None, None]
                        maxima[pid] = pair
                    pair[source_idx] = keep_max(pair[source_idx], value, at)
                    counts["accepted_arterial" if source_idx == 0 else "accepted_venous"] += 1
        if index % 25 == 0 or index == len(files):
            print(f"  observation scanned {index}/{len(files)} partitions", flush=True)
    print(f"[lactate scan] {dict(counts)}", flush=True)
    return maxima, counts


def main():
    anchors, sofa, tv = load_inputs()
    sepsis = {pid: score for pid, score in sofa.items() if score is not None}
    tv_window = {pid for pid in sepsis if pid in tv and
                 abs((tv[pid][0] - anchors[pid]).total_seconds()) <= 24 * 3600}
    print(f"Q4 v1.3: two-dose={len(anchors)}, Sepsis-3={len(sepsis)}, "
          f"tv={len(tv)}, sepsis+tv={len(set(sepsis)&set(tv))}, "
          f"sepsis+tv in ±24h={len(tv_window)}", flush=True)
    maxima, scan_counts = scan_lactate(anchors, sepsis)
    selected = {}
    source_counts = Counter()
    for pid, (art, ven) in maxima.items():
        if art is not None:
            selected[pid] = (art[0], art[1], "arterial")
            source_counts["selected_arterial"] += 1
        elif ven is not None:
            selected[pid] = (ven[0], ven[1], "venous")
            source_counts["selected_venous"] += 1
        if art is not None and ven is not None:
            source_counts["both_sources"] += 1
            if art[0] <= 2 < ven[0]:
                source_counts["venous_gt2_arterial_le2"] += 1
    cohort_ids = sorted(
        (pid for pid in tv_window if pid in selected and selected[pid][0] > 2),
        key=int,
    )
    discordant_exclusions = {
        pid for pid in tv_window
        if pid in maxima
        and maxima[pid][0] is not None
        and maxima[pid][1] is not None
        and maxima[pid][0][0] <= 2 < maxima[pid][1][0]
    }
    if discordant_exclusions.intersection(cohort_ids):
        raise AssertionError("Discordant lactate admissions entered the shock cohort")

    OUT.mkdir(parents=True, exist_ok=True)
    screening_lactate_path = OUT / "hirid_q4_lactate_screen_audit.csv"
    with screening_lactate_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "lactate_max", "lactate_time", "lactate_source"])
        for pid, (value, at, source) in sorted(selected.items(), key=lambda item: int(item[0])):
            writer.writerow([pid, format(value, ".12g"), at.isoformat(sep=" "), source])
    lactate_path = OUT / "hirid_q4_lactate.csv"
    with lactate_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "lactate_max", "lactate_time", "lactate_source"])
        for pid in cohort_ids:
            value, at, source = selected[pid]
            writer.writerow([pid, format(value, ".12g"), at.isoformat(sep=" "), source])
    audit_path = OUT / "hirid_q4_lactate_source_audit.csv"
    with audit_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "arterial_max", "venous_max", "selected_source",
                         "venous_gt2_arterial_le2"])
        for pid, (art, ven) in sorted(maxima.items(), key=lambda item: int(item[0])):
            writer.writerow([pid, "" if art is None else format(art[0], ".12g"),
                             "" if ven is None else format(ven[0], ".12g"),
                             selected[pid][2], int(art is not None and ven is not None and art[0] <= 2 < ven[0])])
    cohort_path = OUT / "hirid_q4_shock_cohort.csv"
    with cohort_path.open("w", encoding="utf-8-sig", newline="") as handle:
        fields = ["patientid", "t_suspicion", "sofa_max", "tv_datetime",
                  "lactate_max", "lactate_time", "lactate_source"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for pid in cohort_ids:
            lac = selected[pid]
            writer.writerow({"patientid": pid, "t_suspicion": anchors[pid].isoformat(sep=" "),
                             "sofa_max": sofa[pid], "tv_datetime": tv[pid][0].isoformat(sep=" "),
                             "lactate_max": format(lac[0], ".12g"),
                             "lactate_time": lac[1].isoformat(sep=" "),
                             "lactate_source": lac[2]})
    valid_windows = Counter()
    with WINDOWS_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        if not {"patientid", "window", "mvneri_med", "n_hours"}.issubset(fields or []):
            raise ValueError(f"Q3d windows schema mismatch: {fields}")
        for row in reader:
            if row["mvneri_med"].strip():
                valid_windows[row["patientid"].strip()] += 1
    trajectory_ids = {pid for pid in cohort_ids if valid_windows[pid] >= 6}
    if discordant_exclusions.intersection(trajectory_ids):
        raise AssertionError("Discordant lactate admissions entered trajectory analysis")
    trajectory_path = OUT / "hirid_q4_trajectory_windows.csv"
    with WINDOWS_CSV.open(encoding="utf-8-sig", newline="") as source, \
            trajectory_path.open("w", encoding="utf-8-sig", newline="") as target:
        reader = csv.DictReader(source)
        writer = csv.DictWriter(target, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            if row["patientid"].strip() in trajectory_ids and row["mvneri_med"].strip():
                writer.writerow(row)
    n_lac = len(selected)
    n_lac_gt2 = sum(value > 2 for value, _, _ in selected.values())
    n_tv_lac = len(tv_window & selected.keys())
    n_cohort = len(cohort_ids)
    print(f"[funnel] two-dose={len(anchors)}; sepsis={len(sepsis)}; sepsis+tv={len(set(sepsis)&set(tv))}; "
          f"sepsis+tv_window={len(tv_window)}; sepsis+lactate={n_lac}; "
          f"sepsis+lactate_gt2={n_lac_gt2}; tv_window+lactate={n_tv_lac}; shock={n_cohort}", flush=True)
    print(f"[sources] {dict(source_counts)}", flush=True)
    print(f"[trajectory] valid_windows>=6 and shock={len(trajectory_ids)}", flush=True)
    print(f"[outputs] {lactate_path}; {cohort_path}; {trajectory_path}; "
          f"{screening_lactate_path}; {audit_path}", flush=True)


if __name__ == "__main__":
    main()
