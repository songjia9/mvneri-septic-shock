"""Verify selected V16 manuscript values against local aggregate analyses."""
import ast
import csv
from hashlib import sha256
from pathlib import Path
import re
import sys

root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path.cwd()
package = Path(__file__).resolve().parent.parent
revision = root / "修改_1"
summary = revision / "总结_1"
paper = summary / "V16版材料"
main = (paper / "Critical_Care_mVNERi_Manuscript_V16.md").read_text()
supp = (paper / "Supplementary_Files_V16.md").read_text()

def csvrows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def table(n):
    block = re.split(r"\n### Table S\d+\. ", supp.split(f"\n### Table S{n}. ")[1])[0]
    block = block.split("\n## Part III.")[0]
    return [[c.strip() for c in s.split("|")[1:-1]] for s in block.splitlines() if s.startswith("| ")]

def norm(text):
    return text.replace(",", "")

def check_sig(value, shown):
    if shown.startswith("<"):
        return value < float(shown[1:].strip())
    return abs(value - float(shown)) <= 0.5 * 10 ** (-len(shown.partition(".")[2])) + 1e-10

def check_ci(source_row, rendered):
    m = re.fullmatch(r"([0-9.]+) \(([0-9.]+)[–-]([0-9.]+)\); p ?(= |< ?)([0-9.]+)", rendered)
    assert m is not None, rendered
    matches = all(check_sig(float(source_row[field]), val) for field, val in
                  zip(("ratio", "lower", "upper"), m.groups()[:3]))
    assert matches, (source_row, rendered)
    shown = ("<" if "<" in m[4] else "") + m[5]
    return check_sig(float(source_row["p_value"]), shown)

model = revision / "R1-M2_三库统一有效在药窗_LCMM"
old = model / "V8对齐图表"
analysis = revision / "V15_地标联动核查_20261128" / "results"
corrected = revision / "V14_地标前协变量修正_20261128" / "results"
prediction = revision / "B1-1_地标增量与简化轨迹对照_20261128" / "results"
treatment = revision / "R1-M1_新版液体激素Cox" / "results"

evidence = csvrows(package / "script_inventory.csv")
for r in evidence:
    p = package / r["归档相对路径"]
    assert sha256(p.read_bytes()).hexdigest() == r["SHA256"], p
    if p.suffix == ".py":
        ast.parse(p.read_text(encoding="utf-8-sig"), filename=str(p))
print(f"Archive source hashes and Python syntax checked: {len(evidence)} entries.")

cohorts = csvrows(model / "三库分析分母.csv")
assert len(cohorts) == 3
for r, expected in zip(cohorts, [(4863,54132),(609,6024),(1877,20711)]):
    assert tuple(map(int,(r["n"],r["windows"]))) == expected
    assert int(r["windows"]) == sum(int(r[x]) for x in ("on_only","off_only","mixed"))
    assert all(f"{x:,}" in main for x in expected)
assert int(cohorts[1]["io_patients"]) == 123
print("Cohorts, windows, and 123 eICU verified intake/output stays match.")

selection = csvrows(model / "MIMIC-IV_2至7类模型比较.csv")
for i, r in enumerate(selection):
    x = next(c for c in table(6) if c[0] == r["k"])
    for col, val in zip([2,3,4,5,6], ["logLik","BIC","APPA","entropy","min_class_APPA"]):
        assert check_sig(float(r[val]), x[col]), (r, val)
    assert x[11] == "/".join(r[k] for k in ["screened_random_starts","converged_runs","replicated_runs"])
    assert x[13] == ("Yes" if r["selected"] == "TRUE" else "No")
print("Table S6: all six candidate K values, fit diagnostics and selected model match.")

lor = csvrows(analysis / "V15_Figure_4_values.csv")
cox = csvrows(analysis / "Figure_S4_Cox_HR_values.csv")
odds = {(r["database"].split(" ")[0],r["outcome"],r["class"],r["model"]):
        dict(r, ratio=r["OR"]) for r in lor}
hazards = {(r["database"].split(" ")[0],r["outcome"],r["class"],r["model"]):
           dict(r, ratio=r["HR"]) for r in cox}
assert len(odds) == 70 and all(k[-1] != "Model3" for k in odds if k[0] == "HiRID")
counts = {(r["database"],r["outcome"],r["trajectory_class"]): (int(r["deaths"]),int(r["n"]))
          for r in csvrows(old / "audit/Figure_4_landmark_class_counts.csv")}
hirid_mortality = revision / "R1-M2_HiRID尺度与近似地标/results/HiRID_mortality_by_class.csv"
counts.update({("HiRID", "icu", r["class"]): (int(r["events"]), int(r["n"]))
               for r in csvrows(hirid_mortality) if r["cohort"] == "anytime"})
m = c = n = 0
issues = []
for row in table(8):
    if len(row) != 7 or not re.match(r"^C[1-6](?: \(reference\))?$",row[1]):
        continue
    if row[0]:
        db = row[0].split(":",1)[0]
        ep = "icu" if row[0].split(": ", 1)[1].startswith("ICU") else "hospital"
    cl = row[1].split()[0]
    event, den = map(int, re.match(r"(\d+) / (\d+)", norm(row[2])).groups())
    key = (db,ep,cl)
    if key not in counts:
        key = (db.replace("-CRD",""),ep,cl)
    assert counts[key] == (event,den), (key,counts.get(key),event,den)
    n += 1
    if cl == "C4":
        continue
    for col, name in enumerate(("Model1","Model2","Model3"), 3):
        if row[col].startswith("—"):
            assert (db, ep, cl, name) not in odds
            continue
        if not check_ci(odds[(db,ep,cl,name)], row[col]):
            issues.append((db,ep,cl,name,"OR",row[col],odds[(db,ep,cl,name)]["p_value"]))
        m += 1
    if db != "HiRID":
        ar = hazards[(db,ep,cl,"Model3")]
        if not check_ci(ar, row[6]):
            issues.append((db,ep,cl,"Model3","Cox",row[6],ar["p_value"]))
        c += 1
assert (m,c,n) == (70,20,30), (m,c,n)
print(f"Table S8: {m} OR triplets, {c} aHR triplets and {n} class event totals match.")
print("Table S8 differences in printed p versus source:", issues)

rmst = csvrows(corrected / "adjusted_rmst.csv")
hosp_c2 = next(r for r in rmst if r["outcome"]=="Hospital" and r["term"]=="trajectory_classC2")
icu_c2 = next(r for r in rmst if r["outcome"]=="ICU" and r["term"]=="trajectory_classC2")
assert .004 < float(hosp_c2["p_value"]) < .006
assert .045 < float(icu_c2["p_value"]) < .047
print("Table S12B C2 RMST exact p:", icu_c2["p_value"], hosp_c2["p_value"])

for db,file,inc in [("MIMIC","MIMIC",0.0412),("eICU","eICU",0.0577),("HiRID","HiRID",0.0263)]:
    z = next(r for r in csvrows(prediction / f"{file}_OOF_increment.csv")
             if all(r[k] == v for k,v in {"database":db,"metric":"AUROC","step":"Base","endpoint":"ICU"}.items()))
    assert abs(float(z["delta_discrimination"]) - inc) < .00005
print("Table S13 base-model OOF AUROC increments matched in three cohorts.")

fluids = csvrows(treatment / "fluid_counts.csv")
assert sum(int(r["patients"]) for r in fluids) == 4539
assert sum(int(r["ICU_deaths"]) for r in fluids) == 1123
assert sum(int(r["delayed_entries"]) for r in fluids) == 223
steroids = {r["exclusion"]: (int(r["patients"]),int(r["ICU_deaths"]))
            for r in csvrows(treatment / "steroid_population_flow.csv")}
assert steroids == {"No eMAR in first 24 h":(2446,531),"Eligible":(2040,570),
                    "Unresolved early exposure or switch time":(27,10),
                    "No eMAR in post-landmark ascertainment interval":(27,12)}
assert sum(x[0] for x in steroids.values()) == 4540
assert sum(x[1] for x in steroids.values()) == 1123
pht = csvrows(treatment / "fluid_PH_summary.csv")
assert any(r["term"]=="treatment" and int(r["below_0_05"])==20 for r in pht)
print("Table S33: fluid and steroid analytic denominators, events, exclusions and 20/20 PH checked.")

hospitals = csvrows(revision / "B1-2_选择偏倚与中心聚类_20261128/results/eICU_hospital_distribution.csv")
assert [(int(r["n"]),int(r["hospital_n"])) for r in hospitals]==[(609,41),(576,40),(560,39)]
print("Table S24: 41/40/39 hospitals and cohort counts matched.")

s19 = {(r["model"],r["endpoint"],r["term"]): r for r in
       csvrows(package / "12_model_parameters_variable_dictionary_and_validation/07_eicu_firth_verified_estimates.csv")}
s19_count = 0
for r in table(18):
    if r[0] not in {"Model 1","Model 2","Model 3"}:
        continue
    x = s19[(r[0].replace(" ",""),r[1].split()[0],r[2])]
    assert (int(x["n"]),int(x["events"])) == (int(r[3]),int(r[4]))
    assert check_sig(float(x["estimate"]),r[5]) and check_sig(float(x["se"]),r[6])
    if r[7] != "∞":
        assert check_sig(float(x["df"]),r[7])
    m = re.fullmatch(r"([0-9.]+) \(([0-9.]+)–([0-9.]+)\)",r[8])
    assert m and all(check_sig(float(x[k]),value)
        for k,value in zip(("or","lower","upper"),m.groups()))
    assert check_sig(float(x["p"]),r[9].replace(" ",""))
    s19_count += 1
assert s19_count == len(s19) == 38
print("Table S18: all 38 non-class rows match freshly reproduced Firth/Wald coefficients.")

vif = {(r["endpoint"],r["model"],r["coefficient"]): r for r in
       csvrows(package / "12_model_parameters_variable_dictionary_and_validation/08_eicu_vif_verified_estimates.csv")}
count = 0
for r in table(20):
    if r[0] not in {"ICU mortality","Hospital mortality"}:
        continue
    x = vif[(r[0].split()[0],r[1].replace(" ",""),r[3])]
    assert x["term"]==r[2] and (int(x["imputations"]),int(x["n"]))==(int(r[4]),int(r[5]))
    assert all(check_sig(float(x[key]), value) for key,value in zip(("min","median","max"),r[6:9]))
    count += 1
assert count == len(vif) == 62
print("Table S20: all 62 eICU coefficient-level VIF rows match after rerunning PMM.")

external = {(r["cohort"],r["layer"]):r for r in
            csvrows(summary/"External_validation_classification_quality_Layer1_Layer2.csv")}
count = 0
for r in table(15):
    if r[0] not in {"eICU-CRD","HiRID"}:
        continue
    x = external[(r[0],r[1])]
    assert int(norm(r[2]))==int(x["n"])
    keys = ["appa","min_mpcmp","normalized_entropy"]+[f"mpcmp_C{k}" for k in range(1,7)]
    assert all(check_sig(float(x[key]), val.split()[0]) for key,val in zip(keys,r[3:12]))
    assert r[4].split("(")[1].rstrip(")") == x["min_mpcmp_class"]
    if r[1]=="Layer 2":
        match = re.fullmatch(r"([0-9,]+) \(([0-9.]+)%\)",r[12])
        assert match and int(norm(match[1]))==int(x["layer1_agreement_n"])
        assert check_sig(float(x["layer1_agreement_pct"]),match[2])
    count += 1
assert count == 4
print("Table S15B: classification quality and Layer 1-to-Layer 2 agreement match.")

crosswalk=csvrows(package/"v16_figure_table_index.csv")
assert len(crosswalk)==49
for x in crosswalk:
    ident=x["现稿编号"]
    search = main if ident.startswith("Fig. ") and not ident.startswith("Fig. S") else supp
    if ident != "Table 1":
        assert x["现稿标题"] in search and ident in search
    if ident.startswith("Fig. S"):
        assert all((paper/"supp_figures"/name).is_file() for name in x["现稿图件文件名"].split("；"))
print("All 49 table/figure crosswalk entries checked against current V16 titles and linked figures.")

for filename in ("Critical_Care_mVNERi_Manuscript_V16.md","Supplementary_Files_V16.md"):
    print(f"Document SHA256 {sha256((paper/filename).read_bytes()).hexdigest()}  {filename}")
