import csv
import sys
from datetime import datetime
from pathlib import Path

data = Path("数据和代码")
out = Path("修改_1/B1-1_地标增量与简化轨迹对照_20261128/private")
sys.dont_write_bytecode = True
sys.path.insert(0, str(data.resolve()))
import q3b_hirid_sofa_v1_3_corrected as sofa

with (data / "model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv").open(encoding="utf-8-sig") as f:
    times = {r["patientid"]: datetime.fromisoformat(r["tv_datetime"]) for r in csv.DictReader(f)}
scores, events, urine, _ = sofa.scan_observation(times)
sofa.add_pairs(scores, events)
with (out / "hirid_sofa.csv").open("w") as f:
    writer = csv.writer(f)
    writer.writerow(["id", "sofa_24max", "sofa_24end", "sofa_end_gap", "sofa_hours"])
    for pid in sorted(times, key=int):
        raw = scores.get(pid, sofa.new_scores())
        rolled = {part: sofa.rolling_max(raw[part]) for part in ("resp", "coag", "liver", "cns", "renal_creat")}
        urine_scores = sofa.rolling_urine(urine.get(pid, {}))
        values = {}
        for hour in range(48, 73):
            renal = max((v for v in (urine_scores[hour], rolled["renal_creat"][hour]) if v != sofa.MISSING),
                        default=sofa.MISSING)
            parts = [rolled[part][hour] for part in ("resp", "coag", "liver", "cns")] + [renal]
            parts = [v for v in parts if v != sofa.MISSING]
            if parts:
                values[hour] = sum(parts)
        last = max(values, default=None)
        writer.writerow([pid, max(values.values(), default=None), values.get(last),
                         72 - last if last is not None else None, len(values)])
