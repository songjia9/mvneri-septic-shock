#!/usr/bin/env python3
"""HiRID Q3b: 24-hour rolling SOFA around the two-dose infection anchor.

Uses the frozen v1.3 Q1 and Q3 inputs. Missing organ scores contribute zero,
matching the conservative convention in the supplied Q3b draft. The current
preliminary run intentionally omits dobutamine 426 and caps unsupported PF<200
at respiratory SOFA 2. Neither approximation should be hidden in reporting.
"""

import bisect
import csv
import glob
import math
import mmap
import re
from collections import Counter, defaultdict, deque
from datetime import datetime, timedelta
from pathlib import Path

ROOT = Path("/path/to/VNERi/数据和代码")
ABX_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_abx_96h_screen.csv"
TV_CSV = ROOT / "hirid_q1_v1_3_exclude_1000462/hirid_q1_tv.csv"
NEE_CSV = ROOT / "hirid_q3_v1_3_parts_abc/hirid_q3_nee_hourly.csv"
OBS_GLOB = "/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv"
OUT = ROOT / "hirid_q3b_v1_3_results"

VID = {
    "20000200": "pao2", "2010": "fio2", "20000110": "platelet",
    "20004300": "bilirubin", "110": "map_inv", "610": "map_noninv",
    "10000100": "gcs_v", "10000200": "gcs_m", "10000300": "gcs_e",
    "20000600": "creatinine", "10020000": "urine",
}
ID_PATTERN = re.compile(rb",(?:" + b"|".join(x.encode() for x in VID) + rb")\r?(?:\n|$)")
SLOTS = 96  # t_suspicion -72h through +24h, at one-hour resolution
MISSING = 255
DIRECT = ("coag", "liver", "renal_creat", "map_inv", "map_noninv")
ORGANS = ("resp", "coag", "liver", "cardio", "cns", "renal")


def new_scores():
    return {name: bytearray([MISSING]) * SLOTS for name in
            (*DIRECT, "resp", "cns", "pressor")}


def put_max(arr, hour, score):
    if arr[hour] == MISSING or score > arr[hour]:
        arr[hour] = score


def load_anchors():
    anchors = {}
    with ABX_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        needed = {"patientid", "t_suspicion", "qualifies_2_doses_96h"}
        if not needed.issubset(reader.fieldnames or []):
            raise ValueError(f"ABX screen columns differ: {reader.fieldnames}")
        for row in reader:
            if row["qualifies_2_doses_96h"].strip() != "1" or not row["t_suspicion"].strip():
                continue
            pid = row["patientid"].strip()
            if pid in anchors:
                raise ValueError(f"Duplicate ABX patientid {pid}")
            anchors[pid] = datetime.fromisoformat(row["t_suspicion"].strip())
    return anchors


def load_tv():
    with TV_CSV.open(encoding="utf-8-sig", newline="") as handle:
        return {row["patientid"].strip(): datetime.fromisoformat(row["tv_datetime"].strip())
                for row in csv.DictReader(handle)}


def coag_score(v):
    return 0 if v >= 150 else 1 if v >= 100 else 2 if v >= 50 else 3 if v >= 20 else 4


def liver_score(v):
    v /= 17.1
    return 0 if v < 1.2 else 1 if v < 2 else 2 if v < 6 else 3 if v < 12 else 4


def creat_score(v):
    v /= 88.4
    return 0 if v < 1.2 else 1 if v < 2 else 2 if v < 3.5 else 3 if v < 5 else 4


def pf_score(pao2, fio2):
    ratio = pao2 / fio2
    # Respiratory support cannot be established from this observation-only run.
    return 0 if ratio >= 400 else 1 if ratio >= 300 else 2


def gcs_score(total):
    return 0 if total >= 15 else 1 if total >= 13 else 2 if total >= 10 else 3 if total >= 6 else 4


def select_nearest(times, target, tolerance_seconds, prefer_high=False):
    if not times:
        return None
    i = bisect.bisect_left(times, (target, -math.inf))
    candidates = [times[j] for j in (i - 1, i) if 0 <= j < len(times)]
    within = [x for x in candidates if abs(x[0] - target) <= tolerance_seconds]
    if not within:
        return None
    # At an exact time tie, use the value giving the worse organ score.
    return min(within, key=lambda x: (abs(x[0] - target), -x[1] if prefer_high else x[1]))[1]


def scan_observation(anchors, target_vid=None):
    target_vid = VID if target_vid is None else target_vid
    id_pattern = re.compile(rb",(?:" + b"|".join(x.encode() for x in target_vid) + rb")\r?(?:\n|$)")
    files = sorted(glob.glob(OBS_GLOB))
    if len(files) != 250:
        raise ValueError(f"Expected 250 observation partitions, found {len(files)}")
    bases = {pid: anchor - timedelta(hours=72) for pid, anchor in anchors.items()}
    scores = {}
    event = defaultdict(lambda: defaultdict(list))
    urine = defaultdict(dict)
    counts = Counter()
    for index, path in enumerate(files, 1):
        with open(path, "rb") as handle:
            with mmap.mmap(handle.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                for match in id_pattern.finditer(mm):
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
                    if vid not in target_vid:
                        counts["bad_variable_id"] += 1
                        continue
                    pid = cols[2].decode("ascii", "ignore").strip()
                    if pid not in bases:
                        continue
                    counts["matching_id_qualified"] += 1
                    try:
                        status = int(cols[3].strip())
                        dt = datetime.fromisoformat(cols[0].decode("ascii").strip())
                        value = float(cols[6].strip())
                    except ValueError:
                        counts["bad_status_time_value"] += 1
                        continue
                    if status & (2 | 32):
                        counts["invalid_or_not_measured"] += 1
                        continue
                    if not math.isfinite(value):
                        counts["nonfinite_value"] += 1
                        continue
                    sec = (dt - bases[pid]).total_seconds()
                    if not 0 <= sec <= 96 * 3600:
                        counts["outside_scan_window"] += 1
                        continue
                    hour = min(95, int(sec // 3600))
                    name = target_vid[vid]
                    if name == "fio2":
                        fraction = value / 100 if value >= 1 else value
                        if not 0 < fraction <= 1:
                            counts["invalid_fio2"] += 1
                            continue
                        event[pid][name].append((sec, fraction))
                    elif name == "pao2":
                        if value <= 0:
                            counts["invalid_pao2"] += 1
                            continue
                        event[pid][name].append((sec, value))
                    elif name.startswith("gcs_"):
                        upper = {"gcs_v": 5, "gcs_m": 6, "gcs_e": 4}[name]
                        if value != int(value) or not 1 <= value <= upper:
                            counts["invalid_gcs_part"] += 1
                            continue
                        event[pid][name].append((sec, int(value)))
                    elif name == "urine":
                        if value < 0:
                            counts["invalid_urine"] += 1
                            continue
                        old = urine[pid].get(hour)
                        if old is None or sec >= old[0]:
                            urine[pid][hour] = (sec, value)
                    else:
                        if value < 0 or (name.startswith("map_") and value == 0):
                            counts["invalid_direct_value"] += 1
                            continue
                        s = (coag_score(value) if name == "platelet" else
                             liver_score(value) if name == "bilirubin" else
                             creat_score(value) if name == "creatinine" else
                             1 if value < 70 else 0)
                        target = {"platelet": "coag", "bilirubin": "liver",
                                  "creatinine": "renal_creat"}.get(name, name)
                        data = scores.get(pid)
                        if data is None:
                            data = new_scores()
                            scores[pid] = data
                        put_max(data[target], hour, s)
                    counts[f"accepted_{name}"] += 1
        if index % 25 == 0 or index == len(files):
            print(f"  observation scanned {index}/{len(files)} partitions", flush=True)
    print(f"[scan] {dict(counts)}", flush=True)
    return scores, event, urine, counts


def add_pairs(scores, event):
    counts = Counter()
    for pid, series in event.items():
        data = scores.setdefault(pid, new_scores())
        fio2 = sorted(series.get("fio2", []))
        for sec, pao2 in series.get("pao2", []):
            f = select_nearest(fio2, sec, 3600, prefer_high=True)
            if f is None:
                counts["unpaired_pao2"] += 1
                continue
            put_max(data["resp"], min(95, int(sec // 3600)), pf_score(pao2, f))
            counts["paired_pao2"] += 1
        verbal = sorted(series.get("gcs_v", []))
        eye = sorted(series.get("gcs_e", []))
        for sec, motor in series.get("gcs_m", []):
            v = select_nearest(verbal, sec, 7200)
            e = select_nearest(eye, sec, 7200)
            if v is None or e is None:
                counts["incomplete_gcs"] += 1
                continue
            put_max(data["cns"], min(95, int(sec // 3600)), gcs_score(v + motor + e))
            counts["complete_gcs"] += 1
    print(f"[pairs] {dict(counts)}", flush=True)
    return counts


def add_pressors(scores, anchors, tv):
    counts = Counter()
    bases = {pid: anchor - timedelta(hours=72) for pid, anchor in anchors.items()}
    with NEE_CSV.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        needed = {"patientid", "hour", "ne_ugkgmin", "epi_ugkgmin"}
        if not needed.issubset(reader.fieldnames or []):
            raise ValueError(f"NEE columns differ: {reader.fieldnames}")
        for row in reader:
            pid = row["patientid"].strip()
            if pid not in anchors or pid not in tv:
                continue
            at = tv[pid] + timedelta(hours=int(row["hour"]), minutes=30)
            sec = (at - bases[pid]).total_seconds()
            if not 0 <= sec <= 96 * 3600:
                counts["outside_scan_window"] += 1
                continue
            try:
                ne = float(row["ne_ugkgmin"] or 0)
                epi = float(row["epi_ugkgmin"] or 0)
            except ValueError:
                counts["bad_dose"] += 1
                continue
            if not math.isfinite(ne) or not math.isfinite(epi):
                counts["nonfinite_dose"] += 1
                continue
            dose = max(ne, epi)
            if dose <= 1e-12:
                if dose > 0:
                    counts["roundoff_dose_ignored"] += 1
                continue
            put_max(scores.setdefault(pid, new_scores())["pressor"],
                    min(95, int(sec // 3600)), 4 if dose > 0.1 else 3)
            counts["positive_pressor_hours"] += 1
    print(f"[pressor] {dict(counts)}", flush=True)
    return counts


def rolling_max(raw):
    result = [MISSING] * 73
    q = deque()
    for i, val in enumerate(raw):
        while q and q[0] <= i - 24:
            q.popleft()
        if val != MISSING:
            while q and raw[q[-1]] <= val:
                q.pop()
            q.append(i)
        if i >= 23:
            result[i - 23] = raw[q[0]] if q else MISSING
    return result


def rolling_urine(hourly):
    sums = [0.0] * 97
    n = [0] * 97
    for h in range(96):
        value = hourly.get(h)
        sums[h + 1] = sums[h] + (value[1] if value is not None else 0)
        n[h + 1] = n[h] + (value is not None)
    out = [MISSING] * 73
    for end in range(24, 97):
        if n[end] - n[end - 24] >= 18:
            total = sums[end] - sums[end - 24]
            out[end - 24] = 4 if total < 200 else 3 if total < 500 else 0
    return out


def score_patient(pid, anchor, data, urine):
    rolled = {name: rolling_max(data[name]) for name in data}
    # Invasive MAP takes priority within each hour; then the 24-hour worst is used.
    map_hour = bytearray(data["map_inv"])
    for h in range(SLOTS):
        if map_hour[h] == MISSING:
            map_hour[h] = data["map_noninv"][h]
    map_roll = rolling_max(map_hour)
    urine_roll = rolling_urine(urine)
    best = None
    for k in range(73):
        cardio_values = (map_roll[k], rolled["pressor"][k])
        cardio = max((x for x in cardio_values if x != MISSING), default=MISSING)
        renal_values = (rolled["renal_creat"][k], urine_roll[k])
        renal = max((x for x in renal_values if x != MISSING), default=MISSING)
        parts = (rolled["resp"][k], rolled["coag"][k], rolled["liver"][k],
                 cardio, rolled["cns"][k], renal)
        total = sum(x for x in parts if x != MISSING)
        if best is None or total > best[0]:
            best = (total, k, parts)
    total, k, parts = best
    at = anchor - timedelta(hours=48) + timedelta(hours=k)
    return total, at, parts


def main():
    anchors = load_anchors()
    tv = load_tv()
    print(f"Q3b v1.3: two-dose qualified={len(anchors)}, tv={len(tv)}, overlap={len(anchors.keys() & tv.keys())}", flush=True)
    scores, event, urine, scan_counts = scan_observation(anchors)
    pair_counts = add_pairs(scores, event)
    pressor_counts = add_pressors(scores, anchors, tv)
    OUT.mkdir(parents=True, exist_ok=True)
    out_path = OUT / "hirid_q3b_sofa.csv"
    positive = Counter()
    distributions = Counter()
    with out_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["patientid", "t_suspicion", "sofa_max_window", "t_sofa_max", "sofa_time",
                         "n_missing_organs", "sepsis3", "has_tv", *ORGANS])
        for pid, anchor in sorted(anchors.items(), key=lambda item: int(item[0])):
            total, at, parts = score_patient(pid, anchor,
                                            scores.get(pid, new_scores()),
                                            urine.get(pid, {}))
            is_positive = int(total >= 2)
            is_tv = int(pid in tv)
            n_missing = sum(x == MISSING for x in parts)
            writer.writerow([pid, anchor.isoformat(sep=" "), total,
                             at.isoformat(sep=" "), at.isoformat(sep=" "),
                             n_missing, is_positive, is_tv,
                             *("" if x == MISSING else x for x in parts)])
            positive["all"] += is_positive
            positive["tv"] += is_positive and is_tv
            distributions[("all", total)] += 1
            distributions[("tv", total)] += is_tv
    overlap = len(anchors.keys() & tv.keys())
    print(f"[result] Sepsis-3 all={positive['all']}/{len(anchors)} ({positive['all']/len(anchors):.2%}); "
          f"tv overlap={positive['tv']}/{overlap} ({positive['tv']/overlap:.2%})", flush=True)
    print(f"[result] SOFA distribution={dict(sorted(distributions.items()))}", flush=True)
    print(f"[result] output={out_path}", flush=True)
    print("[limitation] dobutamine 426 not scanned; pressor doses from tv 0-23h only; "
          "PF<200 capped at 2 without respiratory support evidence", flush=True)


if __name__ == "__main__":
    main()
