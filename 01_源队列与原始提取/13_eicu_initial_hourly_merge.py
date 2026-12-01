"""Combine original infusion rates with interval-averaged I/O dose estimates.

I/O intervals are only assigned to an hour if every minute of that hour has
positive, computable vasopressor coverage. The first I/O entry cannot supply
a rate. No charting gap >8h or interval <15min is bridged. Every default-bag
minute and every uncomputable interval is preserved in the audit output.
"""

from __future__ import annotations

from collections import Counter, defaultdict
import argparse
from pathlib import Path
import csv
import json

HERE = Path(__file__).resolve().parent
DRUGS = ("NE", "EPI", "DOP", "PHE", "VASO")
LIMITS = {"NE": 5.0, "EPI": 5.0, "DOP": 50.0, "PHE": 20.0, "VASO": 1.0}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--explicit-only", action="store_true",
                    help="Treat default-bag intervals as unknown for sensitivity analysis")
parser.add_argument("--outdir", type=Path, default=HERE)
args = parser.parse_args()
OUT = args.outdir.resolve()
OUT.mkdir(parents=True, exist_ok=True)
POSITIVE_SOURCES = {"explicit_bag"} if args.explicit_only else {"explicit_bag", "default_bag"}


def read_csv(name: str) -> list[dict[str, str]]:
    with (HERE / name).open(newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write_csv(name: str, rows: list[dict], fields: list[str]) -> None:
    with (OUT / name).open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


index = read_csv("index_raw.csv")
io_index = {r["patientunitstayid"]: r for r in index
            if r["shock_inclusion_basis"] == "added_io_positive_305"}
assert len(io_index) == 304

all_intervals = read_csv("io_rate_intervals.csv")
by_stay: dict[str, list[dict[str, str]]] = defaultdict(list)
for row in all_intervals:
    assert row["patientunitstayid"] in io_index
    by_stay[row["patientunitstayid"]].append(row)
assert set(by_stay) == set(io_index)

io_hourly: list[dict] = []
io_sustained: list[dict] = []
source_counts = Counter(row["dose_source"] for row in all_intervals)
source_stays: dict[str, set[str]] = defaultdict(set)
for row in all_intervals:
    source_stays[row["dose_source"]].add(row["patientunitstayid"])

for stay_id, person in io_index.items():
    tv = int(float(person["tv_offset"]))
    per_drug = {drug: [0.0] * 1440 for drug in DRUGS}
    default_by_drug = {drug: [False] * 1440 for drug in DRUGS}
    explicit_by_drug = {drug: [False] * 1440 for drug in DRUGS}
    has_rate = [False] * 1440
    unknown = [False] * 1440
    default = [False] * 1440
    explicit = [False] * 1440

    for row in by_stay[stay_id]:
        if not row["start_min"]:
            continue
        start = max(0, int(float(row["start_min"])) - tv)
        end = min(1440, int(float(row["end_min"])) - tv)
        if end <= start:
            continue
        source = row["dose_source"]
        if source in POSITIVE_SOURCES:
            rate = float(row["rate_std"])
            assert rate > 0 and row["drug"] in DRUGS
            drug_rates = per_drug[row["drug"]]
            for minute in range(start, end):
                if drug_rates[minute] > 0 and abs(drug_rates[minute] - rate) > 1e-8:
                    raise ValueError((stay_id, row["drug"], minute, "overlap"))
                drug_rates[minute] = rate
                has_rate[minute] = True
                if source == "default_bag":
                    default[minute] = True
                    default_by_drug[row["drug"]][minute] = True
                else:
                    explicit[minute] = True
                    explicit_by_drug[row["drug"]][minute] = True
        elif source not in {"charted_zero", "first_no_interval"}:
            for minute in range(start, end):
                unknown[minute] = True

    longest = current = 0
    for minute in range(1440):
        if has_rate[minute] and not unknown[minute]:
            current += 1
            longest = max(longest, current)
        else:
            current = 0
    io_sustained.append({
        "patientunitstayid": stay_id,
        "longest_pressor_episode_min": longest,
        "sustained_12h": int(longest >= 720),
    })

    for hour in range(24):
        lo, hi = 60 * hour, 60 * (hour + 1)
        covered = sum(has_rate[lo:hi])
        bad = sum(unknown[lo:hi])
        computable = covered == 60 and bad == 0
        rates = {drug.lower(): sum(per_drug[drug][lo:hi]) / 60
                 if computable else 0.0 for drug in DRUGS}
        flags = {f"{drug.lower()}_flag": "io_mixed_bags"
                 if any(default_by_drug[drug][lo:hi]) and any(explicit_by_drug[drug][lo:hi])
                 else "io_default_bag" if any(default_by_drug[drug][lo:hi])
                 else "io_explicit_bag" if any(explicit_by_drug[drug][lo:hi]) else ""
                 for drug in DRUGS}
        flags = {name: (value if rates[name.removesuffix("_flag")] > 0 else "")
                 for name, value in flags.items()}
        io_hourly.append({
            "patientunitstayid": stay_id,
            "hr": hour,
            **rates,
            **flags,
            "nee_computable": int(computable),
            "extreme_flag": int(any(rates[d.lower()] > LIMITS[d] for d in DRUGS)),
            "io_covered_min": covered,
            "io_unknown_min": bad,
            "io_default_min": sum(default[lo:hi]),
            "io_explicit_min": sum(explicit[lo:hi]),
            "dose_source": ("io_mixed_bags" if any(default[lo:hi]) and any(explicit[lo:hi])
                            else "io_default_bag" if any(default[lo:hi])
                            else "io_explicit_bag" if any(explicit[lo:hi])
                            else "io_no_interval"),
        })

io_fields = ["patientunitstayid", "hr", "ne", "epi", "dop", "phe", "vaso",
             "ne_flag", "epi_flag", "dop_flag", "phe_flag", "vaso_flag",
             "nee_computable", "extreme_flag", "io_covered_min", "io_unknown_min",
             "io_default_min", "io_explicit_min", "dose_source"]
write_csv("io_pressor_hourly.csv", io_hourly, io_fields)
write_csv("io_sustained_pressor.csv", io_sustained,
          ["patientunitstayid", "longest_pressor_episode_min", "sustained_12h"])

original = read_csv("pressor_hourly_infusion.csv")
old_fields = list(original[0])
io_map = {(r["patientunitstayid"], str(r["hr"])): r for r in io_hourly}
combined = []
for row in original:
    key = (row["patientunitstayid"], row["hr"])
    if key in io_map:
        row = {col: io_map[key][col] for col in old_fields}
    combined.append(row)
assert len(combined) == 2235 * 24
write_csv("pressor_hourly.csv", combined, old_fields)

old_sustained = read_csv("sustained_pressor_infusion.csv")
io_sustained_map = {r["patientunitstayid"]: r for r in io_sustained}
combined_sustained = [io_sustained_map.get(row["patientunitstayid"], row)
                      for row in old_sustained]
assert len(combined_sustained) == 2235
write_csv("sustained_pressor.csv", combined_sustained, list(old_sustained[0]))

eligible_hours = Counter(r["patientunitstayid"] for r in io_hourly
                         if r["nee_computable"] == 1)
audit = {
    "mode": "explicit_only" if args.explicit_only else "explicit_plus_default",
    "io_stays": len(io_index),
    "io_chart_rows": len(all_intervals),
    "intervals_by_status": dict(source_counts),
    "stays_by_status": {k: len(v) for k, v in source_stays.items()},
    "io_stays_with_any_computable_hour": len(eligible_hours),
    "io_stays_with_six_computable_hours": sum(n >= 6 for n in eligible_hours.values()),
    "io_stays_sustained_12h": sum(r["sustained_12h"] for r in io_sustained),
    "io_stays_sustained_and_six_hours": sum(
        r["sustained_12h"] and eligible_hours[r["patientunitstayid"]] >= 6
        for r in io_sustained
    ),
    "io_hourly_computable": sum(r["nee_computable"] for r in io_hourly),
    "io_hourly_default": sum(r["nee_computable"] and r["io_default_min"] > 0
                              for r in io_hourly),
    "io_hourly_explicit_only": sum(r["nee_computable"] and r["io_default_min"] == 0
                                    for r in io_hourly),
}
(OUT / "io_reconstruction_audit.json").write_text(
    json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
)
print(json.dumps(audit, ensure_ascii=False))
