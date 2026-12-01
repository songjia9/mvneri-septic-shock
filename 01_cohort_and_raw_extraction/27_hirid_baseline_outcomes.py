#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Q5: HiRID 结局与基线协变量提取 v1.0
对象：1,902 轨迹集患者（MIMIC 四过滤器对齐后，需提供类别分配文件）

MIMIC 对齐的基线协变量（校正模型用）：
  - age, sex（general_table）
  - sofa_non_cv：tv-24h 至 tv+1h 窗内最接近 tv 的非心血管 SOFA（Q3b 已有）
  - lactate_max：t_suspicion±24h 内最高乳酸，动脉优先（Q4 已有）
  - 校正模型：age + sofa_non_cv + lactate_max（对齐 MIMIC）

结局：
  - icu_death：discharge_status 的 dead/alive 映射，空值保留缺失
  - 注：HiRID 为纯 ICU 数据库，无院内死亡随访，不构造 hosp_death

输入：
  - general_table.csv（本地路径，需用户配置）
  - hirid_class_assign_ng4.csv（1,902 分配结果）
  - hirid_q3b_sofa_baseline.csv（非心血管 SOFA）
  - hirid_q4_lactate.csv（乳酸）
  - hirid_q4_shock_cohort.csv（t_suspicion, tv）

输出：
  - hirid_q5_baseline_outcomes.csv
"""

import csv
from pathlib import Path
from collections import Counter, defaultdict

# ==================== 本地已核定路径 ====================
ROOT = Path("/path/to/VNERi/数据和代码")
GENERAL_CSV = Path("/path/to/physionet-data/HiRID_database/hirid/reference/general_table.csv")
CLASS_CSV  = ROOT / "hirid_q5_v1_results/hirid_class_assign_ng4.csv"
SOFA_CSV   = ROOT / "hirid_q3b_v1_3_results/hirid_q3b_sofa_baseline.csv"
LAC_CSV    = ROOT / "hirid_q4_v1_3_results/hirid_q4_lactate.csv"
SHOCK_CSV  = ROOT / "hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv"
TRAJ_CSV   = ROOT / "hirid_q4_v1_3_results/hirid_q4_trajectory_windows.csv"
OUT_CSV    = ROOT / "hirid_q5_v1_results/hirid_q5_baseline_outcomes.csv"
# =====================================================================

# 本库已核实为 alive/dead/空值；出现其他取值时停止运行。
DEATH_VALUES = {"dead"}


def find_general():
    if GENERAL_CSV.exists():
        return GENERAL_CSV
    raise FileNotFoundError(f"未找到 general_table: {GENERAL_CSV}")


def load_csv(path, key="patientid"):
    d = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        rdr = csv.DictReader(f)
        if key not in (rdr.fieldnames or []):
            raise ValueError(f"{path} 缺少 {key} 列：{rdr.fieldnames}")
        for row in rdr:
            k = (row.get(key) or "").strip()
            if k:
                if k in d:
                    raise ValueError(f"{path} 的 {key} 重复：{k}")
                d[k] = row
    return d, rdr.fieldnames


def main():
    print("=" * 70)
    print("Q5: HiRID 结局与基线协变量提取 v1.0")
    print("=" * 70)

    # ---------- 1. 轨迹集患者 ----------
    pc_all, _ = load_csv(CLASS_CSV)
    unassigned = {pid: row for pid, row in pc_all.items()
                  if (row.get("class") or "").strip() not in {"1", "2", "3", "4"}}
    if any((row.get("class") or "").strip() != "NA" for row in unassigned.values()):
        raise ValueError(f"类别分配文件含未经核定的 class 取值：{unassigned}")
    pc = {pid: row for pid, row in pc_all.items() if pid not in unassigned}
    if len(pc) != 1902:
        raise ValueError(f"类别分配文件应有 1,902 人，实际 {len(pc)} 人")
    print(f"    原文件 {len(pc_all)} 行；class=NA 排除 {len(unassigned)} 行：{sorted(unassigned, key=int)}")
    with TRAJ_CSV.open("r", encoding="utf-8-sig", newline="") as f:
        trajectory_ids = {row["patientid"].strip() for row in csv.DictReader(f)}
    if not set(pc).issubset(trajectory_ids):
        raise ValueError(f"类别分配中有 {len(set(pc) - trajectory_ids)} 人不在正式 Q4 轨迹集")
    print(f"\n[1] 轨迹集（有效类别分配）: {len(pc)}")

    # ---------- 2. general_table ----------
    gpath = find_general()
    print(f"[2] general_table: {gpath}")
    general, gcols = {}, None
    with open(gpath, "r", encoding="utf-8-sig", newline="") as f:
        rdr = csv.DictReader(f)
        gcols = rdr.fieldnames
        print(f"    列名: {gcols}")
        for row in rdr:
            pid = (row.get("patientid") or "").strip()
            if pid in pc:
                general[pid] = row

    # 打印 discharge_status 的取值分布，供用户核对
    ds_vals = Counter((r.get("discharge_status") or "").strip()
                      for r in general.values())
    if set(ds_vals) - {"alive", "dead", ""}:
        raise ValueError(f"出现未经核定的 discharge_status 取值：{set(ds_vals) - {'alive', 'dead', ''}}")
    print(f"    discharge_status 取值: {dict(ds_vals)}")
    print(f"    命中轨迹集: {len(general)}/{len(pc)}")

    # ---------- 3. 基线协变量 ----------
    sofa, _ = load_csv(SOFA_CSV)    # sofa_non_cv
    lac, _ = load_csv(LAC_CSV)      # lactate_max
    shock, _ = load_csv(SHOCK_CSV)  # t_suspicion, tv_datetime
    if not set(pc).issubset(set(shock) & set(lac)):
        raise ValueError("类别分配文件包含正式 Q4 休克/分析乳酸表以外的 patientid")
    print(f"[3] SOFA 基线: {len(sofa)}, 乳酸: {len(lac)}, 休克队列: {len(shock)}")

    # ---------- 4. 合成 ----------
    out_rows = []
    for pid in sorted(pc, key=lambda x: int(x)):
        prow = pc[pid]
        grow = general.get(pid, {})
        srow = sofa.get(pid, {})
        lrow = lac.get(pid, {})
        hrow = shock.get(pid, {})

        # 年龄性别
        age = (grow.get("age") or "").strip()
        sex = (grow.get("sex") or "").strip()

        # 结局：discharge_status -> icu_death
        # 注：HiRID 无院内死亡随访，只做 ICU 死亡
        ds = (grow.get("discharge_status") or "").strip().lower()
        icu_death = 1 if ds in DEATH_VALUES else (0 if ds == "alive" else "")

        # 基线协变量（MIMIC 对齐）
        try:
            sofa_nc = float(srow.get("sofa_non_cv") or "")
        except ValueError:
            sofa_nc = ""
        try:
            lac_max = float(lrow.get("lactate_max") or "")
        except ValueError:
            lac_max = ""

        out_rows.append({
            "patientid": pid,
            "class": prow.get("class", ""),
            "prob_class_1": prow.get("prob_class_1", ""),
            "prob_class_2": prow.get("prob_class_2", ""),
            "prob_class_3": prow.get("prob_class_3", ""),
            "prob_class_4": prow.get("prob_class_4", ""),
            "n_win": prow.get("n_win", ""),
            # 基线协变量
            "age": age,
            "sex": sex,
            "sofa_non_cv": sofa_nc,
            "lactate_max": lac_max,
            "lactate_source": (lrow.get("lactate_source") or "").strip(),
            # 时间锚点
            "t_suspicion": (hrow.get("t_suspicion") or "").strip(),
            "tv_datetime": (hrow.get("tv_datetime") or "").strip(),
            # 结局
            "discharge_status": (grow.get("discharge_status") or "").strip(),
            "icu_death": icu_death,
        })

    with open(OUT_CSV, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    # ---------- 5. 汇总 ----------
    n_icu = sum(1 for r in out_rows if r["icu_death"] == 1)
    n_known = sum(1 for r in out_rows if r["icu_death"] != "")
    print(f"\n[4] 已写入: {OUT_CSV}（{len(out_rows)} 行）")
    print(f"    ICU 死亡: {n_icu}/{n_known} ({n_icu/n_known:.1%})" if n_known else "    无结局数据")
    # 按类统计
    by_cls = defaultdict(list)
    for r in out_rows:
        if r["icu_death"] != "":
            by_cls[r["class"]].append(r["icu_death"])
    print(f"\n    按类 ICU 死亡率:")
    for k in sorted(by_cls):
        d = by_cls[k]
        print(f"      Class {k}: {sum(d)}/{len(d)} ({sum(d)/len(d):.1%})")

    print("\n注意：")
    print("  1. discharge_status 已核实：dead=1、alive=0、空值=缺失")
    print("  2. 只做 ICU 死亡率，不构造院内死亡（HiRID 无院外随访）")
    print("  3. 校正模型协变量：age + sofa_non_cv + lactate_max（对齐 MIMIC）")
    print("  4. general_table 无出科/死亡时间；本表尚不能用于 tv+24h landmark 预后模型")


if __name__ == "__main__":
    main()
