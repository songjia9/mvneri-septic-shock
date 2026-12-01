from pathlib import Path
import csv
import math

base = Path("修改_1/B1-2_选择偏倚与中心聚类_20261128").resolve()
data = base / "results"

def read(name):
    with (data / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))

def link(name, title):
    return f"[{title}](<{data / (name + '.csv')}>)"

def row(items):
    return "| " + " | ".join(map(str, items)) + " |"

def table(columns, records):
    return "\n".join([row(columns), row(["---"] * len(columns)), *(row(record) for record in records)])

def integer(x):
    return f"{int(float(x)):,}"

def fmt(x, n=2):
    return f"{float(x):.{n}f}" if x else "—"

def p(x):
    return f"{float(x):.3g}" if x else "—"

def pct(x):
    return f"{float(x):.1%}" if x else "—"

def ratio(r):
    return f"{fmt(r['ratio'])} ({fmt(r['lo'])}–{fmt(r['hi'])})"

def match(rows, **criteria):
    out = [r for r in rows if all(r[k] == val for k, val in criteria.items())]
    assert len(out) == 1, (criteria, len(out))
    return out[0]

group_names = {
    "Source shock":"源休克队列", "Included trajectory":"纳入轨迹队列",
    "Early ICU exit or proxy (any)":"地标前离开 ICU / 无地标后监测（全源队列）",
    "Early ICU exit or proxy (trajectory)":"地标前离开 ICU / 无地标后监测（轨迹队列）",
    "Early ICU death":"地标前 ICU 死亡", "Early live ICU exit":"地标前存活出科",
    "Duration/windows excluded":"因升压药时长或有效窗不足排除",
    "Non-early and duration/windows excluded":"排除时长或有效窗不足，且有地标支持",
    "Retained at 24 h":"轨迹队列中达到 24 h 地标",
    "Retained 24 h with known ICU outcome":"达到近似地标且 ICU 结局已知",
    "Assignment unavailable":"既有轨迹分配缺失", "No ICU index":"无法定位 ICU 入科",
    "eMAR included":"纳入静脉激素分析", "eMAR excluded":"未纳入静脉激素分析",
}
epi = {"ICU":"ICU 死亡","Hospital":"住院死亡","icu_death":"ICU 死亡",
       "hospital_death":"住院死亡","hosp_death":"住院死亡"}
variants = {"Primary":"原冻结分型",
            "Exclude_dominance_or_perioperative":"排除强心药高覆盖或围术期代理阳性",
            "Exclude_any_inotrope_or_perioperative":"排除任何强心药或围术期代理阳性",
            "On_only":"仅在药窗重新分配",
            "On_only_excluded":"排除强心药高覆盖或围术期代理阳性，并仅用在药窗"}
report = ["# B1-2｜三库选择偏倚、eICU-CRD 医院聚类与休克特异性敏感性结果"]

def section(s):
    report.append(s)

def profile(rows):
    keys = ["age","male","sofa","lactate","nee_peak","icu_death","hosp_death"]
    labels = ["年龄","男性","非心血管 SOFA","乳酸","峰值 NEE","ICU 死亡","住院死亡"]
    result = []
    for g in dict.fromkeys(r["group"] for r in rows):
        d = {r["variable"]: r for r in rows if r["group"]==g}
        cells=[]
        for k in keys:
            x=d[k]
            if x["observed"]=="0":
                cells.append("—")
            elif k in ("male","icu_death","hosp_death"):
                cells.append(f"{integer(x['count'])}/{integer(x['observed'])} ({pct(x['percent'])})")
            else:
                n=3 if k=="nee_peak" else 1
                cells.append(f"{fmt(x['median'],n)} [{fmt(x['q1'],n)}–{fmt(x['q3'],n)}] ({integer(x['observed'])})")
        label = group_names[g]
        target = "无地标后监测" if d["age"]["database"]=="HiRID" else "地标前死亡或出科"
        label = label.replace("地标前离开 ICU / 无地标后监测",target)
        result.append([label,integer(d["age"]["n"]),*cells])
    return table(["人群","N",*labels],result)

sel = read("source_selection_profiles")
emar = read("MIMIC_eMAR_profiles")
section("""## 1. 源队列、轨迹纳入和地标筛选

连续变量为中位数 [IQR]，括号内为有效观测人数。分类变量按有效分母计算。使用术前定义以外的真实 ICU 类型和死亡记录核对时，MIMIC-IV 与 eICU-CRD 均以 Tv 后 24 小时前的死亡或 ICU 出科定义早期离开。HiRID 使用原始监测表中是否有 Tv + 24 h 或之后的有效心率或舒张压记录，以同一规则覆盖全部 4,746 次入科。HiRID 的无监测人次可包含早期出科、早期死亡或其他原因造成的观察不足，且 HiRID 缺少住院死亡字段。

纳入轨迹与早期离开属于不同筛选阶段。全源队列的早期离开与时长或窗口排除可以重叠，表中同时给出轨迹队列内的早期离开与交叉计数。eICU-CRD 的 2 例无可定位 ICU 入科及 HiRID 的 2 次缺少既有分类记录单列。描述统计使用未插补数据。eICU-CRD 的 NEE 缺失主要集中在轨迹排除者，组间剂量比较按可计算病例汇总。乳酸以 mmol/L 计，沿用各库休克或基线提取窗口。NEE 以 µg/kg/min 计，取 Tv 后首 24 小时可计算正剂量小时中的峰值。各库小时剂量的重建细节不同。MIMIC-IV 使用已修正的基线非心血管 SOFA，eICU-CRD 重建最接近 Tv 的滚动五器官分，HiRID 重建截至 Tv 的滚动五器官分并保留原呼吸分近似。""".replace("使用术前定义以外的真实 ICU 类型和死亡记录核对时，",""))
for db in ("MIMIC-IV","eICU-CRD","HiRID"):
    section(f"### {db}")
    section(profile([r for r in sel if r["database"]==db]))
    inc=match(sel,database=db,group="Included trajectory",variable="icu_death")
    dur=match(sel,database=db,group="Duration/windows excluded",variable="icu_death")
    early=match(sel,database=db,group="Early ICU exit or proxy (trajectory)",variable="icu_death")
    src=match(sel,database=db,group="Source shock",variable="icu_death")
    section(f"源队列纳入率为 {int(inc['n'])/int(src['n']):.1%}。纳入轨迹队列的 ICU 死亡率为 {pct(inc['percent'])}，因时长或窗口不足排除者为 {pct(dur['percent'])}。轨迹队列中未达到 24 h 地标支持者有 {integer(early['n'])} 例，ICU 死亡率为 {pct(early['percent'])}。")
section("### 互斥去向对照")
exclusive = []
for db in ("MIMIC-IV","eICU-CRD","HiRID"):
    keys = ["Retained at 24 h","Early ICU exit or proxy (any)","Non-early and duration/windows excluded"]
    n = [int(match(sel,database=db,group=g,variable="icu_death")["n"]) for g in keys]
    source_n = int(match(sel,database=db,group="Source shock",variable="icu_death")["n"])
    exclusive.append([db,*[integer(x) for x in n],integer(source_n-sum(n)),integer(source_n)])
section(table(["数据库","纳入轨迹且达到地标","早期离开（HiRID 为无地标后监测）",
               "达到地标支持但时长或有效窗不足","其他排除","源队列"],exclusive))
section("HiRID 的 1,598 次参与近似地标的入科包含 35 次 ICU 结局缺失。其他排除为 eICU-CRD 的 2 例无可定位 ICU 入科及 HiRID 的 2 次轨迹分配缺失。")
section("### MIMIC-IV eMAR 筛选")
section(profile(emar))
section("eMAR 组按正式静脉激素分析名单重建，全集为同一 4,540 例 ICU 地标患者。组间乳酸和 SOFA 使用 MIMIC-IV 地标回归的插补前归档值。纳入资格同时涉及给药记录覆盖与暴露判定条件。")
section(" · ".join([link("source_selection_profiles","三库有效人数、缺失与带符号 SMD"),
                    link("source_exclusion_overlap","逐阶段与早期状态交叉计数"),
                    link("MIMIC_eMAR_profiles","eMAR 对照明细")]))
section("""## 2. eICU-CRD 医院分布与聚类回归

ICU 及住院二元死亡的医院内相关系数来自无调整、医院随机截距 Logistic 模型，按潜在尺度计算。医院聚类 Cox 使用医院级稳健协方差。聚类 Logistic 使用独立工作相关结构的二项得分方程及医院级稳健协方差。模型 2–3 使用既有十套插补，模型 1 使用观测结局和类别。聚类单系数及合并全局检验用医院数减一近似完整数据自由度，控制少量独立中心导致的自由度膨胀。所有轨迹对比均以 C4 为参照。""")
dist=read("eICU_hospital_distribution")
dn={"Trajectory":"轨迹队列","ICU_landmark":"ICU 死亡地标队列","Hospital_landmark":"住院死亡地标队列"}
section(table(["样本","例数","医院数","每院人数，中位数 [IQR]","每院范围","单例医院","前五家合计例数"],
    [[dn[r["population"]],r["n"],r["hospital_n"],f"{fmt(r['median'],0)} [{float(r['q1']):g}–{float(r['q3']):g}]",
      f"{r['minimum']}–{r['maximum']}",r["singleton"],r["patients_top_5"]] for r in dist]))
section(table(["样本","结局","结局有效例数","死亡","ICC","是否为方差边界解"],[
    [dn[r["population"]],epi[r["endpoint"]],r["outcome_known"],r["deaths"],fmt(r["icc"],4),
      "是" if r["boundary"]=="TRUE" else "否"] for r in read("eICU_outcome_ICC")]))
e=read("eICU_cluster_class_effects")
j=read("eICU_cluster_joint_tests")
warnings=read("eICU_cluster_warnings")
section("ICU 地标队列中，单列血流感染类别仅 1 例，患者存活。原 Model 3 ICU Cox 在全部 10 次插补中出现该类别的边界收敛警告。将其归入 Other 后重拟，保持 576 例和 166 个 ICU 死亡事件。")
assert not any("Bloodstream pooled" in r["variant"] for r in warnings)
section(table(["结局","模型","感染部位处理","方法","全局 P"],[
    [epi[r["endpoint"]],r["model"],"原类别" if r["variant"]=="Original site" else "血流感染并入 Other",
     r["method"],p(r["p"])] for r in j]))
section(table(["结局","方法","类别 vs C4","调整后比值（95% CI）","P"],[
    [epi[r["endpoint"]],r["method"],r["term"],ratio(r),p(r["p"])]
     for r in e if r["variant"]=="Bloodstream pooled in Other" and r["model"]=="Model3"]))
ph=read("eICU_cluster_PH")
for outcome in ("ICU","Hospital"):
    subset=[r for r in ph if r["endpoint"]==outcome]
    lines=[]
    for term in ("trajectory_class","GLOBAL"):
        a=[float(r["p"]) for r in subset if r["term"]==term]
        lines.append(f"{'轨迹类别' if term=='trajectory_class' else '模型全局'}的 P 值范围 {min(a):.3g}–{max(a):.3g}（P < 0.05 为 {sum(x<.05 for x in a)}/{len(a)} 次）")
    section(f"{epi[outcome]} Model 3 归并稀疏类别后的 Schoenfeld 检验中，"+"，".join(lines)+"。")
section(" · ".join([link("eICU_cluster_class_effects","全套类别效应"),
  link("eICU_cluster_pooled_site_effects","归并后感染部位系数"),link("eICU_cluster_warnings","收敛核对"),
  link("eICU_cluster_PH","逐插补 PH 检验"),link("eICU_hospital_volume_frequency","医院例数频数")]))
section("""## 3. MIMIC-IV 感染记录与 ICU 类型

感染分层沿用历史感染来源编码。Recorded 表示已有可定位的早期阳性培养标本来源，Unknown 包括培养阴性、无培养或缺乏可判定标本者。两组都来自同一脓毒性休克地标人群。轨迹队列的分布与地标队列的分布分别计算。历史记录可能晚于地标，分层用于检验结局关联对这一归类的敏感性。严格的地标前已知阳性培养另列人数及结局。主调整公式沿用移除感染部位后的 Model 3。

ICU 类型以首次记录的照护单元划分。内科组为纯 MICU，外科组含 SICU、创伤 SICU、神经外科 SICU 和 CVICU。混合 MICU/SICU、CCU 及无法明确归入两组的病区列在组成明细。分层模型允许各层单独估计协变量系数。全局交互采用同一多因素模型中的五自由度联合检验，P 值按多重插补合并。""")
summary = read("MIMIC_subgroup_joint_tests")
effects = read("MIMIC_subgroup_class_effects")
axis={"site_group":"感染来源", "unit_group":"ICU 类型"}
section(table(["分层变量","结局","模型","对比纳入例数","死亡数","交互 P"],[
    [axis[r["axis"]],epi[r["endpoint"]],r["method"],integer(r["n"]),integer(r["events"]),p(r["p"])]
    for r in summary if not r["stratum"]]))
section(table(["分层变量","层","结局","模型","N","死亡","轨迹全局 P","C5 相对 C4（95% CI）"],[
    [axis[r["axis"]],r["stratum"],epi[r["endpoint"]],r["method"],integer(r["n"]),integer(r["events"]),p(r["p"]),
     ratio(match(effects,axis=r["axis"],stratum=r["stratum"],endpoint=r["endpoint"],method=r["method"],term="C5"))]
    for r in summary if r["stratum"]]))
section("V15 表 S1 的完整轨迹队列中 Unknown 为 3,129/4,863（64.3%）。历史感染编码在 4,540 例地标队列中有 2,874 例 Unknown（63.3%），1,666 例有可定位来源。严格按地标前已记录结果仅有 89 例符合规则，其中 ICU 死亡 22 例、住院死亡 29 例。四项感染来源交互中，住院 Cox 达到名义显著（P = 0.020），该结果按探索性分析解释。 [V15 补充材料表 S1](</path/to/VNERi/修改_1/总结_1/V15版材料/Supplementary_Files_V15.md>)")
section(" · ".join([link("MIMIC_subgroup_class_effects","全套分层 aOR/aHR"),
 link("MIMIC_subgroup_crude_deaths","各层分型与事件数"),link("MIMIC_unit_composition","原始 ICU 单元构成"),
 link("MIMIC_legacy_infection_composition","感染标本编码构成"),link("MIMIC_strict_culture_composition","严格培养计数")]))
section("""## 4. HiRID 强心药、围术期代理与在药窗口

识别 HiRID 药物字典中的多巴酚丁胺和米力农。有效静脉或中心静脉给药记录按同一输注通道及最长 60 分钟相邻记录重建正剂量区间。“强心药高覆盖”指 Tv 后 24 小时内，强心药正剂量小时占强心药与可核验升压药正剂量小时并集的至少 50%。此口径按时间覆盖定义。更严格的排除策略包括任何可核验的多巴酚丁胺或米力农给药。疑似围术期标记要求 ICU 入科前后 6 小时内记录鱼精蛋白正剂量，且 Tv 在入科前 6 小时至入科后 24 小时内。HiRID 缺少可直接确认手术类型和时点的住院字段，因此该代理覆盖能被药物记录识别的部分围术期人次。

仅在药窗分析剔除全部停药小时，混合窗仅用剩余正剂量小时重算中位数，随后用原冻结 LCMM 重新分配外部类别。形态比较使用按各分析定义重新分组后的实测逐窗中位数。死亡排序以近似地标且结局已知的入科人次为主，调整 OR 采用 HiRID Model 2 并以 C4 为参照。""")
c=read("HiRID_criterion_counts")
section(table(["轨迹队列中的人群","N","任何强心药","多巴酚丁胺","米力农","强心药高覆盖","围术期代理","高覆盖或围术期"],[
    ["近似地标且结局已知" if r["in_landmark"]=="TRUE" else "其余轨迹人次",
      *(integer(r[k]) for k in ("n","inotrope","dobutamine","milrinone","dominant","perioperative","either"))] for r in c]))
flow=read("HiRID_sensitivity_flow")
jt=read("HiRID_sensitivity_joint_test")
section(table(["分析","轨迹人次","有效窗","与原标签一致率","ARI","地标人次","ICU 死亡","轨迹全局 P"],[
  [variants[r["variant"]],integer(r["trajectory"]),integer(r["windows"]),pct(r["agreement"]),fmt(r["ARI"],3),
   integer(r["landmark"]),integer(r["landmark_deaths"]),p(match(jt,variant=r["variant"])["p"])] for r in flow]))
deaths=read("HiRID_sensitivity_crude_mortality")
fx=read("HiRID_sensitivity_adjusted_OR")
for v,title in variants.items():
    detail=[]
    for k in range(1,7):
        r=match(deaths,variant=v,sample="Landmark",label=str(k))
        a=match(fx,variant=v,term=f"C{k}") if k!=4 else None
        detail.append([f"C{k}",f"{r['deaths']}/{r['known']} ({pct(r['rate'])})",
                       ratio(a) if a else "1.00（参照）",p(a["p"]) if a else "—"])
    section(f"### {title}")
    section(table(["类别","地标 ICU 死亡","调整后 OR（95% CI）","P"],detail))
shape=read("HiRID_sensitivity_shapes")
section("下表描述仅在药分析相对于原分组实测形态的变化。相关系数由两组各自的 12 个窗中位数计算。")
section(table(["类别","窗中位数时间序列 Spearman ρ","逐窗中位数绝对差的中位数","在药第 1 窗","在药第 12 窗"],[
    [f"C{k}",fmt(r["spearman_time_shape"],3),fmt(r["median_absolute_difference"]),
     fmt(r["first"]),fmt(r["last"])] for k in range(1,7) for r in [match(shape,variant="On_only",label=str(k))]]))
section("五种分析中 C4 的地标粗 ICU 死亡率均居首。C2 与 C3 的顺序可互换，C1、C5、C6 的相对排序也随筛选而变化。")
section(" · ".join([link("HiRID_sensitivity_window_medians","逐窗形态及样本数"),link("HiRID_sensitivity_transitions","类别迁移矩阵"),
    link("HiRID_sensitivity_crude_mortality","完整轨迹队列与地标死亡率"),link("HiRID_criterion_counts_by_class","各类排除标记")]))
section("AI 使用说明。本报告由 AI 协助撰写，表中数值来自本次重建和拟合的汇总文件。")
(base / "B1-2_补充分析结果.md").write_text("\n\n".join(report) + "\n")
