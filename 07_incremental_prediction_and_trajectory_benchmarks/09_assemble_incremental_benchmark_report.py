import csv
from pathlib import Path

root = Path("修改_1/B1-1_地标增量与简化轨迹对照_20261128").resolve()
results = root / "results"
database = {"MIMIC": "MIMIC-IV", "eICU": "eICU-CRD", "HiRID": "HiRID"}
steps = {"Base": "基础模型", "T12_mVNERi": "+ T12 mVNERi",
         "T12_and_drug": "+ T12 NEE 和停药状态", "Full_max": "+ 最大非心血管 SOFA 和乳酸",
         "Full_endpoint": "改用地标末次非心血管 SOFA"}
methods = {"Firth": "Firth Logistic", "Cox": "Cox", "Logistic": "Logistic"}
endpoints = {"ICU": "ICU 死亡", "Hospital": "住院死亡"}

def read(stem):
    with (results / (stem + ".csv")).open() as f:
        return list(csv.DictReader(f))

def table(headers, rows):
    row = lambda cells: "| " + " | ".join(map(str,cells)) + " |"
    return "\n".join((row(headers), row(["---"] * len(headers)), *(row(x) for x in rows)))

def link(stem, label):
    return f"[{label}](<{results / (stem + '.csv')}>)"

def fmt(x, places=4):
    return f"{float(x):.{places}f}" if x else "—"

def pv(x):
    return f"{float(x):.3g}" if x else "—"

def interval(row):
    return f"{fmt(row['ratio'],3)} ({fmt(row['ci_low'],3)}–{fmt(row['ci_high'],3)})"

def ratio_label(method):
    return "aHR" if method == "Cox" else "aOR"

def unique(rows, **criteria):
    matched = [r for r in rows if all(r[k] == v for k, v in criteria.items())]
    assert len(matched) == 1, criteria
    return matched[0]

report = ["# B1-1｜24 小时地标增量预后分析与六类轨迹对照", ""]
report.append("""## 1. 分析人群与地标协变量

MIMIC-IV 的 ICU 死亡分析纳入 4,540 例（1,123 例死亡），住院死亡 Logistic 同样纳入 4,540 例（1,366 例死亡），住院死亡 Cox 纳入随访时间有效的 4,539 例。eICU-CRD 的 ICU 死亡纳入 576 例（166 例死亡），住院死亡使用共同有效集 560 例（205 例死亡）。HiRID 近似地标纳入 1,563 次 ICU 入科（281 例 ICU 死亡），使用可获得协变量的 Model 2 和二元死亡结局。

T12 为 Tv 后 22–24 小时。T12 mVNERi 取已用于 LCMM 的第 12 窗实测值。T12 NEE 取该窗可配对小时的有效 NEE 中位数。两项连续值经对数变换进入模型。MIMIC-IV 按原始输注边界确定地标给药状态。eICU-CRD 的输注记录按经审核的 120 分钟延续规则判断，只有小时级估算且缺少边界证据的液体出入量路径计入状态不明。HiRID 的精确边界只验证到 1 次仍在用药，回归用“可确认已停药”与其余入科人次对照。

首 24 小时非心血管 SOFA 取地标前小时滚动五器官分的最高值，另用地标前最后一项可评估小时分复算。HiRID 保留现行呼吸分项近似。乳酸取 Tv 至地标内最大值，经对数变换入模。MIMIC-IV 与 eICU-CRD 按可获得的入库或修订时间约束乳酸记录。HiRID 的乳酸按测量时间约束。""")
rows=[]
for db,name in database.items():
    q = read(f"{db}_missingness")
    status = {v["drug_state"]: int(v["N"]) for v in read(f"{db}_landmark_drug_state")}
    miss = {v["variable"]: int(v["missing"]) for v in q}
    n = int(q[0]["n"])
    rows.append([name,f"{n:,}",*(f"{miss[k]:,} ({miss[k]/n:.1%})" for k in
                 ("t12_m","t12_nee","sofa_24max","lactate_24h")),
                 status["On"],status["Off"],status["Unknown"]])
report.append(table(["数据库","地标 N","T12 mVNERi 缺失","T12 NEE 缺失","最大 SOFA 缺失","24 h 乳酸缺失",
                     "仍在用药","确认停药","状态不明"], rows))
report.append("""## 2. 逐步调整后轨迹类别的增量

每一步在同一人群上比较包含与不包含六类轨迹的嵌套模型。关联模型沿用已归档基线协变量插补，新协变量通过预测均值匹配补齐，共 10 个插补数据集。效应量采用 Firth Logistic（MIMIC-IV、eICU-CRD）、普通 Logistic（HiRID）或 Cox，并合并回归系数与方差。全局 P 值来自 5 自由度的轨迹项似然比检验，按 D2 合并。二元结局的似然比基于普通最大似然，表中相应效应量仍来自各库指定的 Logistic 方法。

预测指标来自五折留出结果。MIMIC-IV 每折采用仅由该折训练患者拟合的 LCMM，独立给留出患者赋类。外部两库采用冻结转移标签和各库内部五折的结局模型。预测缺失值用训练折中位数填补，训练样本支持的缺失指示变量与其余协变量一并进入模型。AUROC 和 Harrell C 按折内可比较对数加权。Brier 差为“含轨迹 − 无轨迹”，负值表示误差下降。Logistic Brier 对应完整二元结局，Cox 报告 ICU 14 天和住院 30 天的 IPCW Brier。Cox 将存活出科或出院按删失处理，其预测目标为原因别模型的净风险。eICU-CRD Cox 的稀疏感染部位系数出现边界收敛警告。""")
for db,name in database.items():
    rows = []
    likelihood = read(f"{db}_LRT_D2")
    effects = read(f"{db}_adjusted_effects")
    inc = read(f"{db}_OOF_increment")
    for ep, elabel in endpoints.items():
        for method in ("Firth","Logistic","Cox"):
            for step, slabel in steps.items():
                r = [x for x in inc if x["endpoint"] == ep and x["method"] == method and x["step"] == step]
                if not r:
                    continue
                r = r[0]
                l = unique(likelihood, endpoint=ep, method="Logistic" if method=="Firth" else method, step=step)
                rows.append([elabel, methods[method], slabel, f"{int(r['events']):,}/{int(r['n']):,}",pv(l["p_lrt"]),
                             f"{fmt(r['discrimination_without'])} → {fmt(r['discrimination_with'])}",
                             f"{float(r['delta_discrimination']):+.4f}",
                             f"{fmt(r['brier_without'])} → {fmt(r['brier_with'])}",f"{float(r['delta_brier']):+.4f}"])
    report.extend([f"### {name}", table(["结局","模型","累计调整","事件/N","LRT P","AUROC 或 C","ΔAUROC 或 ΔC",
                   "Brier","ΔBrier"],rows), ""])
    rows = [[endpoints[r["endpoint"]], methods[r["method"]], r["term"],
             interval(r), pv(r["p"])] for r in effects if r["step"] == "Full_max" and r["term"] != "C2 vs C3"]
    report.append("首 24 小时最大非心血管 SOFA 规格下的分类效应以 C4 为参照。")
    report.extend([table(["结局","模型","类别", "aOR 或 aHR (95% CI)","P"], rows),
                   link(f"{db}_adjusted_effects","各步调整后全部效应与 95% CI"), ""])

report.append("## 3. C2 相对 C3 的正式比较")
report.append("取同一模型内 C2 与 C3 的系数差及两者协方差，经 Rubin 规则合并。基础模型在 MIMIC-IV 与 eICU-CRD 为 Model 3，在 HiRID 为 Model 2。")
rows = []
for db,name in database.items():
    eff = read(f"{db}_adjusted_effects")
    for r in eff:
        if r["term"] != "C2 vs C3" or r["step"] != "Base":
            continue
        s = unique(eff, term="C2 vs C3", endpoint=r["endpoint"], method=r["method"], step="Full_max")
        rows.append([name,endpoints[r["endpoint"]],ratio_label(r["method"]),interval(r), pv(r["p"]),interval(s),pv(s["p"])])
report.append(table(["数据库","结局","效应量","基础模型 (95% CI)","P","追加地标指标 (95% CI)","P"],rows))

report.append("## 4. 两种简化轨迹的六类 LCMM")
report.append("""三种输入覆盖相同的 4,863 例。纯正则化 NEE 指标为 1/(NEE_eff + 0.01)，正则化 MAP 指标为 MAP/(NEE_eff + 0.01)。两种简化指标均在主 mVNERi 可用小时上计算，再取两小时窗中位数。MAP 优先使用同期有创记录，其次使用无创记录。MAP 有 54,111 个窗，主模型与纯 NEE 同为 54,132 个窗。使用同一二次时间项、随机截距及对数变换规则拟合 LCMM。每种指标从四套初值拟合，选择已收敛解中对数似然最高者。最大化标签交叉表对角线完成类别对齐，整个过程未使用死亡信息。""")
display = {"mVNERi":"mVNERi", "inverse_nee":"1/(NEE_eff + 0.01)", 
           "map_nee":"MAP/(NEE_eff + 0.01)", "Clinical_only":"仅临床协变量"}
data = read("LCMM_agreement")
report.append(table(["简化指标","一致人数/N","一致率","ARI","地标一致率","地标 ARI"],
               [[display[r["benchmark"]],f"{int(r['same']):,}/{int(r['n']):,}",f"{float(r['agreement']):.1%}",
                 fmt(r["adjusted_rand"],3),f"{float(r['landmark_agreement']):.1%}",fmt(r["landmark_ARI"],3)] for r in data]))
rows=[]
p=read("LCMM_apparent_performance")
for item in display:
    rows.append([display[item],*(fmt(unique(p,benchmark=item,outcome=ep,method=method)[metric]) for ep in endpoints
      for method,metric in (("Firth","discrimination"),("Cox","discrimination"),("Firth","brier")))])
report.append("下表为同一地标样本上的拟合内表现，采用相同临床协变量。")
report.append(table(["轨迹输入","ICU AUROC","ICU C","ICU Logistic Brier","住院 AUROC","住院 C","住院 Logistic Brier"],rows))
t=read("LCMM_nested_LRT")
rows=[]
for alt in ("inverse_nee","map_nee"):
    for ep in endpoints:
        for method in ("Logistic","Cox"):
            full="mVNERi_and_"+alt
            forward=unique(t,full=full,reduced=alt,outcome=ep,method=method)
            reverse=unique(t,full=full,reduced="mVNERi",outcome=ep,method=method)
            rows.append([display[alt],endpoints[ep],method,pv(forward["p_lrt"]),pv(reverse["p_lrt"])])
report.append(table(["简化指标","结局","检验模型","在简化轨迹上加入 mVNERi 的 P",
                     "在 mVNERi 上加入简化轨迹的 P"],rows))
report.append("mVNERi 对纯 NEE 轨迹提供了额外的预后信息。与 MAP/NEE 同时入模时，追加 mVNERi 的四项检验均未达到 0.05。三种分型均区分出高、低死亡率组。")
report.append(" · ".join(link(stem,label) for stem,label in [
    ("LCMM_cross_classification","标签交叉表"),("LCMM_landmark_class_mortality","各类粗死亡率"),
    ("LCMM_adjusted_class_effects","各类调整后效应"),("LCMM_converged_starts","收敛诊断")]))
report.append("## 5. 基线非心血管 SOFA 器官子项缺失敏感性")
m=read("MIMIC_baseline_SOFA_missing")
organ=["呼吸","凝血","肝脏","中枢神经","肾脏"]
report.append(table(["器官子项","缺失 / N","缺失率"],
                    [[label,f"{int(x['missing']):,} / {int(x['n']):,}",f"{int(x['missing'])/int(x['n']):.1%}"] for label,x in zip(organ,m)]))
report.append("在 Model 2 和 Model 3 加入五个器官子项的缺失指示，同时保留原 SOFA 总分及基线插补规则。下表为 C2 相对 C3 的估计。")
rows=[]
s=read("MIMIC_baseline_SOFA_sensitivity")
for r in s:
    if r["term"]!="C2 vs C3" or r["variant"]!="Original":
        continue
    new=unique(s,term=r["term"],model=r["model"],endpoint=r["endpoint"],method=r["method"],variant="Five_missing_indicators")
    rows.append([r["model"],endpoints[r["endpoint"]],ratio_label(r["method"]),interval(r),pv(r["p"]),interval(new),pv(new["p"])])
report.append(table(["模型","结局","效应量","原估计 (95% CI)","P","含五个缺失指示 (95% CI)","P"],rows))
report.append(link("MIMIC_baseline_SOFA_sensitivity","全部类别的 Model 2–3 效应"))
report.append("本报告由 AI 协助生成。数值来自本次 R 拟合输出。")
out = root / "B1-1_补充分析结果.md"
out.write_text("\n\n".join(x for x in report if x) + "\n")
