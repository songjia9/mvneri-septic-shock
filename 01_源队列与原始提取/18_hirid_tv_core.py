#!/usr/bin/env python3
"""HiRID Q1: valid pressor infusion tv and IV antibiotic events (standard library)."""

import csv
import glob
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from pathlib import Path


ROOT = Path("/path/to/VNERi/数据和代码")
PHARMA_GLOB = "/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv"
GENERAL_CSV = Path("/path/to/physionet-data/HiRID_database/hirid/reference/general_table.csv")
ABX_DICT_CSV = ROOT / "hirid_q0d_antibiotic_dict_reviewed.csv"
OUT_DIR = ROOT / "hirid_q1_results"

PRESSORS = {
    "1000656": "NE", "1000657": "NE", "1000462": "NE",
    "1000649": "EPI", "1000650": "EPI",
    "112": "VASO", "113": "VASO",
}
INFUSION_ROUTES = {"cv-inf", "iv-inf"}
ABX_IV_ROUTES = {"cv-inf", "iv-inf", "cv-inj", "iv-inj", "iv", "cv"}
REQUIRED = (
    "patientid", "pharmaid", "givenat", "givendose", "route",
    "infusionid", "recordstatus",
)


def timestamp(raw):
    return datetime.fromisoformat(raw.strip())


def active_status(raw):
    status = int(raw)
    return not (status & 2 or status & 32)


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with ABX_DICT_CSV.open(encoding="utf-8-sig", newline="") as handle:
        abx_rows = [r for r in csv.DictReader(handle)
                    if r["verdict"].startswith("纳入")]
    abx_names = {r["variableid"]: r["variable_name"] for r in abx_rows}
    assert len(abx_names) == 41, "复核版抗菌药字典应有 41 个纳入 ID"
    with GENERAL_CSV.open(encoding="utf-8-sig", newline="") as handle:
        admissions = {r["patientid"] for r in csv.DictReader(handle)}
    files = sorted(glob.glob(PHARMA_GLOB))
    if not files:
        raise FileNotFoundError(PHARMA_GLOB)

    print("Q1 HiRID tv 与抗菌药事件提取（终审 v1.2 修正运行版）", flush=True)
    print(f"pharma 分区 {len(files)}；抗菌药字典 {len(abx_names)} ID；总 ICU admission {len(admissions)}", flush=True)

    # Zero-dose rows establish duration, but they cannot alone establish tv.
    # The first positive-dose timestamp is the conservative observed onset.
    pressor_groups = {}  # key -> [first_dt, last_dt, first_pos, last_pos, n_pos]
    abx_groups = {}      # key -> [first_valid_dt, first_positive_dt]
    counts = Counter()

    for file_no, fp in enumerate(files, 1):
        with open(fp, encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            missing = set(REQUIRED) - set(header)
            if missing:
                raise ValueError(f"{fp} 缺列: {sorted(missing)}")
            col = {name: header.index(name) for name in REQUIRED}
            for row_no, row in enumerate(reader, 2):
                vid = row[col["pharmaid"]]
                is_pressor = vid in PRESSORS
                is_abx = vid in abx_names
                if not (is_pressor or is_abx):
                    continue
                if is_pressor:
                    counts["pressor_candidate_rows"] += 1
                if is_abx:
                    counts["abx_candidate_rows"] += 1

                route = row[col["route"]].strip().lower()
                pressor_route = is_pressor and route in INFUSION_ROUTES
                abx_route = is_abx and route in ABX_IV_ROUTES
                if is_abx and abx_route:
                    counts["abx_iv_route_rows"] += 1
                if not (pressor_route or abx_route):
                    if is_pressor:
                        counts["pressor_noninfusion_rows"] += 1
                    continue

                try:
                    valid = active_status(row[col["recordstatus"]])
                except (TypeError, ValueError):
                    counts["bad_status_rows"] += 1
                    continue
                if not valid:
                    if is_pressor:
                        counts["pressor_invalid_or_not_administered"] += 1
                    if is_abx:
                        counts["abx_invalid_or_not_administered"] += 1
                    continue
                try:
                    dt = timestamp(row[col["givenat"]])
                    dose = float(row[col["givendose"]])
                except (TypeError, ValueError):
                    counts["bad_datetime_or_dose_rows"] += 1
                    continue
                pid = row[col["patientid"]].strip()
                if not pid:
                    counts["missing_patientid_rows"] += 1
                    continue
                infid = row[col["infusionid"]].strip()
                has_unique_infusion_id = bool(infid and infid != "0")

                if pressor_route:
                    if not has_unique_infusion_id:
                        counts["pressor_missing_infusionid"] += 1
                    else:
                        key = (pid, vid, infid)
                        if key not in pressor_groups:
                            pressor_groups[key] = [dt, dt, dt if dose > 0 else None,
                                                   dt if dose > 0 else None,
                                                   int(dose > 0)]
                        else:
                            group = pressor_groups[key]
                            group[0] = min(group[0], dt)
                            group[1] = max(group[1], dt)
                            if dose > 0:
                                group[2] = min(group[2], dt) if group[2] else dt
                                group[3] = max(group[3], dt) if group[3] else dt
                                group[4] += 1
                        counts["pressor_valid_route_rows"] += 1

                if abx_route:
                    if dose <= 0:
                        counts["abx_zero_or_negative_dose_rows"] += 1
                    # ID 0 is a reused sentinel for many independent drug
                    # administrations; it must not collapse days of dosing.
                    group_id = (infid if has_unique_infusion_id else
                                f"missing:{file_no}:{row_no}")
                    key = (pid, vid, group_id)
                    if key not in abx_groups:
                        abx_groups[key] = [dt, dt if dose > 0 else None]
                    else:
                        group = abx_groups[key]
                        group[0] = min(group[0], dt)
                        if dose > 0:
                            group[1] = min(group[1], dt) if group[1] else dt
                    if dose > 0:
                        counts["abx_valid_positive_rows"] += 1
                        if not has_unique_infusion_id:
                            counts["abx_positive_missing_infusionid"] += 1

        if file_no % 50 == 0:
            print(f"已扫描 {file_no}/{len(files)} 分区", flush=True)

    # A positive dose after a prior valid timestamp establishes a positive,
    # nonzero-duration interval. This is required for all seven candidates.
    # Using the first zero-dose row as tv can move tv days too early when a
    # recorded infusion remains at zero before the first positive interval.
    segments = defaultdict(list)
    for (pid, vid, _infid), (first, last, first_positive, last_positive, n_positive) in pressor_groups.items():
        if n_positive and last > first and last_positive and last_positive > first:
            segments[pid].append((first_positive, PRESSORS[vid], vid))
        else:
            counts["pressor_noncontinuous_groups"] += 1
    tv_rows = []
    tie_rows = []
    for pid, infusions in segments.items():
        first = min(item[0] for item in infusions)
        first_items = [item for item in infusions if item[0] == first]
        drugs_at_first = sorted({item[1] for item in first_items})
        drug = "+".join(drugs_at_first)
        vids = "+".join(sorted({item[2] for item in first_items if item[1] in drugs_at_first}))
        tv_rows.append((pid, first.isoformat(sep=" "), drug, vids, len(infusions)))
        if len(drugs_at_first) > 1:
            tie_rows.append((pid, first.isoformat(sep=" "), "+".join(drugs_at_first)))
    tv_rows.sort(key=lambda x: int(x[0]))
    write_csv(OUT_DIR / "hirid_q1_tv.csv",
              ["patientid", "tv_datetime", "tv_drug", "tv_pharmaid", "n_segments"], tv_rows)
    write_csv(OUT_DIR / "hirid_q1_tv_ties.csv",
              ["patientid", "tv_datetime", "tied_drugs"], tie_rows)
    drug_counts = Counter(row[2] for row in tv_rows)

    # Infusion IDs represent a single administration, even when many dose rows
    # are recorded. Use first positive dose as the conservative event time.
    by_patient_drug = defaultdict(list)
    for (pid, vid, _infid), (_first_valid, first_positive) in abx_groups.items():
        if first_positive is None:
            continue
        by_patient_drug[(pid, vid)].append(first_positive)

    events = []
    for (pid, vid), times in by_patient_drug.items():
        times.sort()
        start = previous = times[0]
        for dt in times[1:]:
            if dt - previous <= timedelta(hours=1):
                previous = dt
                continue
            events.append((pid, start, vid, abx_names[vid]))
            start = previous = dt
        events.append((pid, start, vid, abx_names[vid]))
    events.sort(key=lambda x: (int(x[0]), x[1], x[2]))
    write_csv(OUT_DIR / "hirid_q1_abx_events.csv",
              ["patientid", "event_datetime", "pharmaid", "drug_name"],
              ((pid, dt.isoformat(sep=" "), vid, name)
               for pid, dt, vid, name in events))

    by_patient = defaultdict(list)
    for pid, dt, _vid, _name in events:
        by_patient[pid].append(dt)
    screen_rows = []
    screen_counts = Counter()
    qualified = set()
    for pid in sorted(admissions | set(by_patient), key=int):
        times = sorted(by_patient[pid])
        pair = next(((times[i], times[i + 1]) for i in range(len(times) - 1)
                     if times[i + 1] - times[i] <= timedelta(hours=96)), None)
        if pair:
            category = "qualified_2_doses_96h"
            qualified.add(pid)
        elif len(times) == 0:
            category = "no_abx_event"
        elif len(times) == 1:
            category = "single_event"
        else:
            category = "multiple_unpaired_events"
        screen_counts[category] += 1
        screen_rows.append((pid, len(times), int(pair is not None),
                            pair[0].isoformat(sep=" ") if pair else "",
                            pair[1].isoformat(sep=" ") if pair else "", category))
    write_csv(OUT_DIR / "hirid_q1_abx_96h_screen.csv",
              ["patientid", "n_abx_events", "qualifies_2_doses_96h",
               "t_suspicion", "second_dose_datetime", "screen_category"], screen_rows)

    print("\n扫描与筛选", flush=True)
    print(f"升压药候选原始行 {counts['pressor_candidate_rows']:,}；有效输注途径/状态行 {counts['pressor_valid_route_rows']:,}", flush=True)
    print(f"升压药非输注途径 {counts['pressor_noninfusion_rows']:,}；失效或未实施 {counts['pressor_invalid_or_not_administered']:,}；无持续正剂量区间的键 {counts['pressor_noncontinuous_groups']:,}", flush=True)
    print(f"抗菌药字典原始行 {counts['abx_candidate_rows']:,}；静脉途径行 {counts['abx_iv_route_rows']:,}；有效正剂量行 {counts['abx_valid_positive_rows']:,}", flush=True)
    print(f"抗菌药失效或未实施 {counts['abx_invalid_or_not_administered']:,}；零或负剂量 {counts['abx_zero_or_negative_dose_rows']:,}；给药事件 {len(events):,}", flush=True)
    print(f"infusionid 缺失或为 0：升压药 {counts['pressor_missing_infusionid']:,} 行；抗菌药正剂量 {counts['abx_positive_missing_infusionid']:,} 行", flush=True)
    print(f"tv admission {len(tv_rows):,}；tv_drug {dict(drug_counts)}", flush=True)
    print(f"不同药物在首次正剂量时点并列 {len(tie_rows):,} admission", flush=True)
    print(f"B2 两剂/96h {screen_counts['qualified_2_doses_96h']:,}；仅一剂 {screen_counts['single_event']:,}；多剂但不配对 {screen_counts['multiple_unpaired_events']:,}；无 IV 抗菌药事件 {screen_counts['no_abx_event']:,}", flush=True)
    print(f"tv 与 B2 达标交集 {len(set(segments) & qualified):,}", flush=True)
    print(f"输出目录 {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
