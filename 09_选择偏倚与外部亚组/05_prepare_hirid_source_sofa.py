import csv
import sys
from datetime import datetime
from pathlib import Path

data = Path("数据和代码").resolve()
target = Path("修改_1/B1-2_选择偏倚与中心聚类_20261128/private")
sys.path.insert(0, str(data))
sys.dont_write_bytecode = True
import q3b_hirid_sofa_v1_3_corrected as sofa

with (data / "hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv").open(encoding="utf-8-sig") as stream:
    clocks = {r["patientid"]: datetime.fromisoformat(r["tv_datetime"]) for r in csv.DictReader(stream)}
assert len(clocks) == 4746
scores, events, urine, _ = sofa.scan_observation(clocks)
sofa.add_pairs(scores, events)
def value(pid):
    tick = 48
    raw = scores.get(pid, sofa.new_scores())
    parts = [sofa.rolling_max(raw[key])[tick] for key in ("resp","coag","liver","cns","renal_creat")]
    parts[-1] = max((z for z in (parts[-1],sofa.rolling_urine(urine.get(pid,{}))[tick]) if z != sofa.MISSING),
                    default=sofa.MISSING)
    valid = [z for z in parts if z != sofa.MISSING]
    return sum(valid) if valid else None

with (target / "hirid_baseline_sofa.tmp").open("w") as stream:
    writer = csv.writer(stream)
    writer.writerow(["id","sofa"])
    writer.writerows((pid,value(pid)) for pid in clocks)
(target / "hirid_baseline_sofa.tmp").replace(target / "hirid_baseline_sofa.csv")
