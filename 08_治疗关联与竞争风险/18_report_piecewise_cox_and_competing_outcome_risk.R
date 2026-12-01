local({
  root <- "/path/to/VNERi"
  output <- file.path(root, "修改_1/R1-M1_新版液体激素Cox",
                      "MIMIC-IV_24h液体入量_C1-C6非比例风险与竞争风险结果_20261127.md")
  x <- readRDS("/tmp/vneri-fluid-audit.5lY831/results.rds")
  stopifnot(!file.exists(output), length(x$warnings) == 0L)
  num <- function(a) formatC(a, format = "f", digits = 2)
  p <- function(a) ifelse(a < 0.001, formatC(a, format = "e", digits = 2),
                          formatC(a, format = "f", digits = 4))
  ci <- function(value, lower, upper) paste0(num(value), "（", num(lower), " 至 ", num(upper), "）")
  av <- function(y, end, d, k) subset(x$adj, g == y & event == end & day == d & estimand == k)
  pc <- function(r) with(r, ci(estimate * 100, lower * 100, upper * 100))
  tbl <- function(d) c(as.character(knitr::kable(d, format = "pipe", align = c("l", rep("r", ncol(d)-1)))), "")
  txt <- c(
    "# MIMIC-IV 首 24 h 液体入量与 ICU 结局",
    "",
    "## C1–C6 非比例风险与竞争风险补充结果",
    "",
    "**共纳入 4,539 例，1,123 例 ICU 死亡，3,416 例存活出 ICU。** 比较首 24 h 静脉总入量 ≥4.4 L 与 <4.4 L。两组分别有 2,672 人（682 例 ICU 死亡）和 1,867 人（441 例 ICU 死亡）。时间以 Tv+24 h 为原点。Tv 早于入 ICU 的 223 例使用入 ICU 后首 24 h 入量，并在液体窗口完成后进入风险集。",
    "",
    "调整变量为年龄、性别、基线 SOFA、基线乳酸、Charlson 指数和首 24 h 肾脏替代治疗。基线 SOFA 缺失 94 例，基线乳酸缺失 127 例。沿用原分析归档的 20 套多重插补，并按 Rubin 法合并估计和方差。归档插补以原原因别 Cox 为基础，本补分析复用同一批完成数据。",
    "",
    "### 1. 队列、终点与随访",
    "")
  n <- x$counts
  txt <- c(txt, tbl(data.frame(
    类别 = n$class, 入量组 = ifelse(n$high_intake == 1, "≥4.4 L", "<4.4 L"),
    人数 = n$patients, `ICU 死亡，n（%）` = paste0(n$ICU_deaths, "（", sprintf("%.1f", n$ICU_deaths/n$patients*100), "）"),
    `存活出 ICU，n` = n$discharges, `延迟进入，n` = n$delayed_entries, check.names = FALSE)),
    "### 2. 非比例风险分析",
    "",
    "分段原因别 Cox 分别估计 0–3 天、>3–7 天、>7 天三个时段的关联。基线风险按轨迹类别和时段分层，六项调整变量的系数允许随时段变化。每个模型按患者聚类计算稳健方差。下列 aHR 比较各时段仍留在 ICU 并处于风险集中的患者。人数列为该段内曾进入风险集的人数，包括段内延迟进入者。两组人数和事件数均按低入量／高入量顺序列出。",
    "")
  labels <- c("0–3", ">3–7", ">7")
  for (end in c("death", "discharge")) {
    h <- subset(x$hr, event == end)
    h <- h[order(h$g, h$period), ]
    support <- x$support
    key <- paste(support$g, support$treatment, support$period)
    low <- support[match(paste(h$g, 0, h$period), key), ]
    high <- support[match(paste(h$g, 1, h$period), key), ]
    sparse <- pmin(low[[end]], high[[end]]) < 5L
    txt <- c(txt,
      if (end == "death") "#### ICU 死亡" else "#### 存活出 ICU",
      "",
      tbl(data.frame(类别 = h$g, `时段（天）` = labels[h$period],
                     `风险集人数，低／高` = paste0(low$at_risk, "／", high$at_risk),
                     `事件数，低／高` = paste0(low[[end]], "／", high[[end]], ifelse(sparse, "†", "")),
                     `aHR（95% CI）` = with(h, ci(HR, lower, upper)), `p 值` = p(h$p),
                     check.names = FALSE)))
  }
  txt <- c(txt, "† 该时段至少一组事件数少于 5，置信区间和点估计均需结合事件数阅读。",
           "", "#### 液体关联随时间变化的 D1 Wald 检验", "",
           "每类 2 个自由度，比较后两个时段的液体 log aHR 与前 3 天；六类联合检验为 12 个自由度。",
           "")
  t1 <- subset(x$tests, event == "death")
  t2 <- subset(x$tests, event == "discharge")
  stopifnot(identical(t1$g, t2$g))
  txt <- c(txt, tbl(data.frame(类别 = ifelse(t1$g == "Overall", "六类联合", t1$g), 自由度 = t1$df1,
                             `ICU 死亡 F` = num(t1$F), `ICU 死亡 p 值` = p(t1$p.V1),
                             `存活出 ICU F` = num(t2$F), `存活出 ICU p 值` = p(t2$p.V1),
                             check.names = FALSE)),
           "### 3. 竞争风险下的调整后绝对风险", "",
           "第 7、14 天分别以 ICU 死亡、存活出 ICU、仍在 ICU 为互斥状态拟合多项 Logistic 模型。所有患者的入组时点均早于两个评估时点，且 ICU 结局均可判定。模型含液体组与轨迹类别交互、原六项调整变量及实际延迟进入时长，并在各轨迹类别内对两组入量情形使用同一协变量和进入时点分布进行标准化。绝对风险按百分比报告。风险差为高入量组减低入量组，单位为百分点。95% CI 采用 Delta 法和多重插补合并。", "")
  for (end in c("death", "discharge")) {
    q <- subset(x$adj, event == end & estimand == "RD")
    q <- q[order(q$g, q$day), ]
    low <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) av(q$g[i], end, q$day[i], "low")))
    high <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) av(q$g[i], end, q$day[i], "high")))
    txt <- c(txt, if (end == "death") "#### ICU 死亡累积发生率" else "#### 存活出 ICU 累积发生率", "",
             tbl(data.frame(类别 = q$g, 天 = q$day,
                            `<4.4 L 风险（95% CI），%` = pc(low),
                            `≥4.4 L 风险（95% CI），%` = pc(high),
                            `风险差（95% CI），百分点` = pc(q),
                            `p 值` = p(q$p), check.names = FALSE)))
  }
  txt <- c(txt, "### 4. 未调整的 Aalen–Johansen 累积发生率", "",
           "按 Tv+24 h 时间轴计入延迟进入。风险差为高入量组减低入量组，95% CI 按两组估计的方差计算。", "")
  death <- subset(x$aj, event == "death")
  discharge <- subset(x$aj, event == "discharge")
  stopifnot(identical(death$g, discharge$g), identical(death$day, discharge$day))
  txt <- c(txt, tbl(data.frame(
    类别 = death$g, 天 = death$day,
    `死亡：低／高，%` = paste0(num(death$low*100), "／", num(death$high*100)),
    `死亡风险差（95% CI），百分点` = ci(death$rd*100, death$lower*100, death$upper*100),
    `存活出 ICU：低／高，%` = paste0(num(discharge$low*100), "／", num(discharge$high*100)),
    `出科风险差（95% CI），百分点` = ci(discharge$rd*100, discharge$lower*100, discharge$upper*100),
    check.names = FALSE)))
  c3 <- subset(x$hr, g == "C3" & event == "death")
  c3d <- subset(x$hr, g == "C3" & event == "discharge")
  o3 <- subset(x$old, group == "C3")
  t3 <- subset(x$tests, g == "C3" & event == "death")
  stopifnot(nrow(o3) == 1L)
  txt <- c(txt, "### 5. C3 方向差异与六类结果核查", "",
    paste0("- **C3 的死亡关联随时间变化。** 0–3 天调整 aHR 为 ", with(c3[1, ], ci(HR, lower, upper)),
           "，>3–7 天为 ", with(c3[2, ], ci(HR, lower, upper)),
           "，>7 天为 ", with(c3[3, ], ci(HR, lower, upper)),
           "，时间变化检验 *p* = ", p(t3$p.V1),
           "。原全程调整 aHR 为 ", with(o3, ci(HR, lower, upper)),
           "（*p* = ", p(o3$p), "）。全程估计汇总了方向不同的时段，且 95% CI 涵盖 1。"),
    paste0("- **C3 的调整后累计死亡风险差接近零，存活出 ICU 的累计概率较低。** 第 7、14 天的死亡风险差分别为 ",
           pc(av("C3", "death", 7, "RD")), " 和 ", pc(av("C3", "death", 14, "RD")),
           " 个百分点。同期存活出 ICU 风险差分别为 ", pc(av("C3", "discharge", 7, "RD")), " 和 ",
           pc(av("C3", "discharge", 14, "RD")), " 个百分点。高入量组前 3 天存活出 ICU 的调整 aHR 为 ",
           with(c3d[1, ], ci(HR, lower, upper)), "，>3–7 天为 ", with(c3d[2, ], ci(HR, lower, upper)),
           "。粗累积死亡率与分段 aHR 对应不同的风险集与时间尺度，调整也缩小了高低入量组的累计死亡差异。"),
    "- **其他类别。** C6 的存活出 ICU 关联随时间变化（D1 *p* = 0.0027），最明显的差异出现在前 3 天。C5 在第 7、14 天的调整死亡风险差点估计均低于零。该类高入量组全程仅 7 例 ICU 死亡，且比较未经多重性校正。六类中，第 7 天 C2、C3、C4 和 C6 高入量组的存活出 ICU 概率较低，第 14 天 C3 的差异仍可见。",
    "",
    "早期液体暴露与用于确定轨迹的观测时段重叠，持续输注、撤药及类别归属可能受同一病情和治疗过程影响。各效应量描述的是该队列中的类内关联。上述分时段和分组检验均为探索性结果，*p* 值未作多重性校正。",
    "",
    "数据来自正式液体 Cox 分析归档的入组、事件时点和多重插补数据。重新核对了每例的真实 ICU 结局状态、结束时点及轨迹类别，并复核了分段事件数与全程总数。竞争风险估计的解释参见 [Andersen 等](https://pmc.ncbi.nlm.nih.gov/articles/PMC3396320/)。",
    "",
    "AI 协助执行计算和整理本报告。"
  )
  stopifnot(sum(n$patients[n$high_intake == 1]) == 2672L,
            sum(n$ICU_deaths[n$high_intake == 1]) == 682L,
            sum(n$patients[n$high_intake == 0]) == 1867L,
            sum(n$ICU_deaths[n$high_intake == 0]) == 441L)
  writeLines(txt, output, useBytes = TRUE)
  cat(output, "\n")
})
