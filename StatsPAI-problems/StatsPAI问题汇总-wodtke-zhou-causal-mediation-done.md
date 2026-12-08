# StatsPAI 问题汇总 — Wodtke & Zhou《Causal Mediation Analysis》（2026）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP 和作者的
  Stata 模块 `cmed`（固定在 `books/wodtke-zhou-causal-mediation/original/cmed`）。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：下面各条都
  没有出现在里面。`[Unreleased]` 里与本书有关的只有 `sp.margins(at={x: [0, 1]})` 接受多个取值（1.47.0
  报 `ValueError`，主分支已可用，见末节），以及协变量列表可写公式项、`sp.ipw/aipw(trim=(lower, upper))`，
  都不影响下面的结论。
- 范围：作者第 3–6 章的 do-file（`original/code/ch3`–`ch6`）。脚本在
  [`books/wodtke-zhou-causal-mediation/`](../books/wodtke-zhou-causal-mediation/)，逐例报告见
  [`parity/PARITY.md`](../books/wodtke-zhou-causal-mediation/parity/PARITY.md)（44 ✅ · 0 ⚠️ · 0 ❌）。
  能比的都一致；本书的问题几乎全是**缺功能**：书的大部分估计量（IPW、残差回归、多重稳健、DML 中介
  估计）StatsPAI 没有，这些例子没有移植。
- 复现数据：`read(...)` 来自 `books/wodtke-zhou-causal-mediation/cma_data.py`（作者仓库
  `causalMedAnalysis/repFiles` 固定提交 `5bbdcc0` 的 `.dta`）。下文 `nlsy(...)`、`NLSY_C` 来自同目录的
  `cmfit.py`：NLSY79 的分析样本（CES-D、`att22`、所列中介和 8 个协变量都不缺），`y` 是标准化 CES-D。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.ipw(truncate=)` 只在两组合并后的权重上取分位数截尾；书（`ipwate`/`drate`）和 `cmed ... censor(1 99)` 在**每组内**截尾。同一数据 ATE −0.1513 vs 书 −0.1701 | 约定差异，无选项 | 6 |
| B2 | `sp.ipw` 不报告潜在结果均值（Stata `teffects ipw` 的 POmean）；`sp.g_computation(by_arm=False)` 也不报（`by_arm=True` 和 `sp.aipw` 有） | 不便 | 6 |
| C1 | 没有 IPW 中介估计量：自然效应（`ipwmed`）、CDE（`ipwcde`）、干预效应（`ipwvent`）、路径效应（`ipwpath`），含组内权重截尾和 RMPW | 缺功能 | 3–5 |
| C2 | 没有残差回归（regression-with-residuals，`rwrlite`/`rwrcde`）估计量：暴露诱发混杂 L 下的干预效应与 CDE | 缺功能 | 4 |
| C3 | 没有多重稳健（multiply robust）中介估计量：`mrmed`（含 `rmpw`）、`mrpath`、多重稳健干预效应 | 缺功能 | 6 |
| C4 | 没有 DML（交叉拟合 + lasso/随机森林）中介估计量：`dmlmed`、`dmlpath`、DML 干预效应 | 缺功能 | 6 |
| C5 | `sp.mediate`、`sp.four_way_decomposition`、`sp.mediate_paths` 都不能加协变量 × 处理 / 协变量 × 中介 / L × 中介交互（`cmed` 的 `cxd cxm lxm`） | 缺功能 | 3–5 |
| C6 | `sp.mediate` 只接受一个中介：多个中介作为一个整体的自然效应（`cmed linear Y (M2 M1) D = C`，表 5.2）和线性模型的路径效应（`linpath`，表 5.5、5.8）没有函数 | 缺功能 | 5 |
| C7 | 没有直接的 CDE 选项：`sp.mediate` 没有 `m=`；`sp.four_way_decomposition` 总带 D × M 交互，不能给无交互模型的 CDE | 缺功能 | 3 |
| C8 | `sp.mediate_interventional` 的模型固定：结果模型无 D × M，L 只能是线性模型（书中是 logit/ologit），点估计本身是 Monte Carlo 平均；与 `cmed sim`/`ventsim` 不可比 | 缺功能 | 4 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 10 条逐条处理完毕：2 条已修，1 条部分修复，7 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_infer_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ipw` 新增 `truncate_by="arm"`（每组内截尾）和 `truncate_quantile="centile"`（Stata `centile` 的分位数）。书中数据 ATE −0.17008122594836966，书为 −0.170081；模拟数据与 Stata .277455283611 差 3e-11。默认（两组合并）不变，仍为 −0.151292 |
| B2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ipw` 和 `sp.g_computation` 都在 `model_info["potential_outcome_means"]` 写入 {1: …, 0: …}。`ipw` 与 Stata `teffects ipw ..., pomeans` 一致（.807707893660 / 1.103831238531），书中的 POmean0 .0400652 也一致；`g_computation` 与 Stata `margins` 一致 |
| C1 | 未做 | 新功能（IPW 中介估计量），留待后续一轮 |
| C2 | 未做 | 新功能（残差回归估计量），留待后续一轮 |
| C3 | 未做 | 新功能（多重稳健中介估计量），留待后续一轮 |
| C4 | 未做 | 新功能（DML 中介估计量），留待后续一轮 |
| C5 | 未做 | 新功能（中介模型的协变量交互项），留待后续一轮 |
| C6 | 未做 | 新功能（多中介的联合自然效应和线性路径效应），留待后续一轮 |
| C7 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.four_way_decomposition(interaction=False)` 去掉 A×M 项，CDE .648413265306（SE .191962857598），与 Stata `regress y a m x` 一致。`sp.mediate` 没有加 `m=`：线性无交互模型里 CDE 等于 ADE，`four_way` 已能覆盖这个需求 |
| C8 | 未做 | 新功能（`sp.mediate_interventional` 的可选模型设定），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

无。所有能比的例子（44 个）与 Stata 一致到 1e-4 以内（多数到 1e-8）。

## B. 约定差异与不便

1. **B1 `sp.ipw(truncate=)` 只有合并截尾，没有组内截尾。** 书表 6.1 的 `ipwate` 和 `drate`
   （`original/code/ch6/table_6-1/table_6-1.do:69-159`）以及 `cmed ipw/mr/dml ..., censor(1 99)` 都把
   IPW 权重在**处理组和对照组内分别**截到第 1 和第 99 百分位（Stata `centile`）。`sp.ipw` 的
   `truncate=(0.01, 0.99)` 按文档是在两组合并的权重上取分位数（R `WeightIt::trim` 的做法），没有组内选项。
   ```python
   import statspai as sp
   from cmfit import nlsy, NLSY_C
   nl = nlsy("ever_unemp_age3539", "log_faminc_adj_age3539")          # N = 3,334
   sp.ipw(nl, "y", "att22", NLSY_C, cross_fit=False, truncate=(0.01, 0.99)).estimate   # -0.151292
   ```
   Stata（书的程序，`stata/ch06.do`）：
   ```stata
   logit att22 $C
   predict ph, pr
   gen w = att22/ph + (1-att22)/(1-ph)
   forval d = 0/1 {
       centile w if att22 == `d', c(1 99)
       replace w = r(c_1) if w < r(c_1) & att22 == `d'
       replace w = r(c_2) if w > r(c_2) & att22 == `d'
   }
   regress std_cesd_age40 att22 [pw=w]        // ATE -.170081
   ```
   两者 ATE −0.1513 vs −0.1701。原因：截尾的分位数定义不同（合并 vs 组内，且 R type 3 vs Stata
   `centile` 的 (N+1)p 插值）。脚本里用 `sp.logit` + 组内 `np.percentile(method="weibull")` + 加权
   `sp.regress` 手写，结果与 Stata 一致（`ex6_1_ipw_censored`、`ex6_1_dr_censored` ✅）。
   建议：`truncate_by="arm"`（或类似）选项，以及可选的分位数定义。

2. **B2 潜在结果均值不全。** `sp.ipw(...).model_info` 没有 POmean（`teffects ipw` 报
   `POmean:0.att22` = .0400652）；`sp.g_computation(by_arm=False)` 也没有，而 `by_arm=True` 有
   `model_info["pomean0"]`，`sp.aipw` 有 `model_info["potential_outcome_means"]`。书的 `regimp`、
   `ipwate`、`drate` 都报告 ψ0、ψ1。脚本里 ψ0、ψ1 用 `sp.regress(...).predict` 自己算。

## C. 缺功能

本书第 3–6 章的大部分估计都落在这里。`cmedR` 的 R 源码（`original/cmedR/R/*.R`，MIT）是每个估计量
最清楚的说明，`cmed` 的 ado 文件在 `original/cmed/`。

1. **C1 IPW 中介估计量。** 表 3.4–3.5、3.7、4.4–4.5、5.2、5.5、5.8，图 3.7–3.8、4.9：`cmed ipw Y M D = C`（`ipwmed`：
   自然效应，权重来自 D 的 logit 和 D 对 (C, M) 的 logit）、`cmed ipw ..., m(#)`（`ipwcde`）、
   `cmed ipw Y M (L) D = C`（`ipwvent`）、`cmed ipw ..., paths`（`ipwpath`），都带 `censor(p1 p2)`
   组内截尾。StatsPAI 没有对应函数。
2. **C2 残差回归（RWR）。** 表 4.2、4.5，图 4.9–4.10：`cmed linear Y M (L) D = C`（`rwrlite`）和
   `rwrcde`：把 L 对 (D, C) 残差化后估计干预效应和 CDE。StatsPAI 没有。
3. **C3 多重稳健估计量。** 表 6.2–6.5：`cmed mr Y M D = C [, rmpw] censor(1 99)`（`mrmed`）、
   `cmed mr ... paths`（`mrpath`，NLSY 两个中介、克里米亚鞑靼数据三个中介），以及表 6.3 的程序
   `mrvent`（多重稳健干预效应）。StatsPAI 没有。
4. **C4 DML 中介估计量。** 表 6.2–6.5：`cmed dml ..., method(lasso)`（`dmlmed`、`dmlpath`，交叉拟合，
   lassopack 的 `lasso2/cvlasso`）和程序 `dmlvent`（随机森林）。`sp.dml` 只做 ATE 等，不做中介分解。
   （表 6.1 的随机森林 DML ATE 也没比：`sp.dml(model="irm")` 存在，但森林实现不同，数值不可能一致。）
5. **C5 协变量交互。** 表 3.2–3.3、4.2、4.5：`cmed ..., cxd cxm lxm`。`sp.mediate`、
   `sp.four_way_decomposition`、`sp.mediate_paths` 的协变量只能线性进入。`[Unreleased]` 里"协变量列表可写
   公式项"一条说其他估计量会拒绝处理交互，没有覆盖中介函数。表 3.3 的 `cmed impute ... m(0) cxd cxm`
   （CDE）在脚本里用含交互项的 `sp.regress` + `sp.margins(at={M: 0})` 得到（✅），自然效应的
   `cxd cxm` 版本没有移植。
6. **C6 多个中介的整体自然效应和线性路径效应。** `cmed linear Y (M2 M1) D = C`（表 5.2）给多元
   NDE/NIE；`cmed linear ..., paths`（`linpath`，表 5.5、5.8）用嵌套的 `linmed` 给路径效应。
   `sp.mediate(mediator=)` 只接受一个列名；`sp.mediate_paths` 只有插补估计量（与 `linpath` 在有 D × M
   交互、或无交互时都不同：NLSY 无交互 PSE_DY −0.02568 vs `linpath` −0.02327）。脚本里用 `sp.regress`
   系数按 `linmed` 公式手算（`cmfit.linmed`、`cmfit.linpath`，✅）。
   ```stata
   cmed linear std_cesd_age40 (log_faminc_adj_age3539 ever_unemp_age3539) att22 = $C, reps(2)
   * ATE -.0770481  MNDE -.0365738  MNIE -.0404743
   ```
7. **C7 CDE。** `cmed linear Y M D = C, nointer m(0)` 的 CDE 就是无交互模型里 D 的系数，但
   `sp.four_way_decomposition` 没有 `interaction=False`，始终拟合 D × M；`sp.mediate` 没有
   `m=`/`cde=`。脚本用 `sp.regress` 的系数（表 3.2）和 `sp.four_way_decomposition(...).cde`（有交互时）。
8. **C8 `sp.mediate_interventional` 的模型。** 表 4.3（`cmed sim Y M (L) D = C`，`ventsim`）：书中
   L（失业）是 logit，结果模型有 D × M。`sp.mediate_interventional(tv_confounders=[L])` 的签名没有
   `interaction`、L 的模型类型等参数：结果模型无 D × M，L 用线性模型，点估计是 `n_mc` 次 Monte Carlo 的
   平均（种子决定）。NLSY 上 IIE −0.0424、IDE −0.0276（`n_mc=2000`），与 `cmed sim` 的模型不同，所以
   没有比。图 4.9 的程序 `custsim`（ologit L）同理只比了它用的三个模型。

## 不是 StatsPAI 的问题

1. **路径效应的纯插补估计量：`cmed` 与书正文/R 不同，`sp.mediate_paths` 跟的是正文。**
   `cmed impute ..., paths nointer` 把插补值对 (D, C) 在全样本回归再在 D = 0 处预测；书正文、`cmedR::pathimp`
   和 R `paths` 是在 D = 0 的子样本里对 C 回归。作者在 `table_5-6.do:62-65`、`table_5-9.do:79-82` 里也说
   Stata 结果"与正文（R 实现）略有不同"。NLSY 表 5.6：`cmed` PSE_DY −.0232714、PSE_DM2Y −.0403703、
   PSE_DM1Y −.0062785；正文定义（`stata/rpathimp.ado`）与 `sp.mediate_paths(ps=False)` 都是 −.0256806、
   −.0385617、−.0056778。Brader 表 5.9：`cmed` −.22587/−.07681/−.12913，正文定义与 StatsPAI
   −.22332/−.07707/−.13141。因此对照的是 `rpathimp.ado`。加权插补（`ps=True`）三者一致。
2. **`sp.margins(at={M: [0, 1]})`**：1.47.0 报 `ValueError: Length of values (2) does not match length of
   index`，主分支（`[Unreleased]`）已可用。脚本对每个取值各调用一次，不受影响。
3. **`cmed sim` 的 Monte Carlo 误差**：`cmed sim` 的点估计是 2,000 次模拟的平均，与解析值差在第 3 位。
   脚本对照 Stata 18 `mediate`（解析）或 Mata 高斯–埃尔米特积分（logit 结果 + 正态中介），不是 `cmed sim`。
4. **`cmed` 的 bootstrap 不可复现**：do-file 用 `parallel` 并按核数生成种子（`3308004 + i`，核数 =
   0.75 × CPU），不同机器的 bootstrap 区间不同，Stata 自己也不可复现。对照只比点估计（`reps(2)`）。
5. **StatsPAI 默认值与 `teffects` 不同**：`sp.aipw` 默认 `trim=0.01`、5 折交叉拟合（ATE −0.1600），
   `sp.ipw` 默认交叉拟合；设 `cross_fit=False, trim=0.0` 后与 `teffects aipw/ipw` 一致（−0.154465、
   −0.180147）。文档写清楚了，属于默认值选择。
