# StatsPAI 问题汇总：de Chaisemartin & D'Haultfœuille《Causal Inference with Differences-in-Differences》

书目：Clément de Chaisemartin、Xavier D'Haultfœuille，*Causal Inference with Differences-in-Differences*（Princeton University Press，2026）。
复现目录：[`books/de-chaisemartin-dhaultfoeuille-did`](../books/de-chaisemartin-dhaultfoeuille-did)。
参照程序：作者在 SSC 包 `cc_xd_didtextbook` 中提供的 4 个应用的 `solution.do`（Moser–Voena 2012、Wolfers 2006、Gentzkow 等 2011、Pierce–Schott 2016），Stata 18 MP。
StatsPAI 版本：1.47.0（2026-12-03 核对过 `CHANGELOG.md` 的 [Unreleased]，下列问题均未出现在其中）。

按严重程度排列。每条给出最小复现、Stata 命令、两边数字和推测原因。

---

## 处理结果（StatsPAI main，2026-12-05）

本报告的 6 条（第 3 条含随机性一事，单列为 3b）逐条处理完毕：3 条已修，1 条部分修复，1 条此前已修，2 条无需改动；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_causal.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 无需改动 | 有记录的偏离：`sp.did_multiplegt_dyn` 模块文档的“Where the reference is not followed”一节已点名这个面板（1,122 对 1,119 个切换者，0.014548 对 0.014424） |
| 2 | 已修 | 新增可选的 `sp.callaway_santanna(weights_period="base")`，按 csdid 的做法用基期行的权重。每个 ATT(g,t)、标准误和 `estat simple` / `event` / `group` 与 Stata `csdid [iw=w]` 一致到 1e-8（simple 1.221308824，SE 0.219361165）。默认不变 |
| 3 | 此前已修 | `sp.fect(method="ife")` 达到 `max_iter` 未收敛时已发 `ConvergenceWarning` |
| 3b | 已修 | `sp.fect(cv=True)` 在 `random_state` 为 None 时用 `seed` 决定交叉验证折，同一 `seed` 每次运行结果相同 |
| 4 | 部分修复 | 新增 `sp.did_multiplegt_stat`，即 AS / WAS 的 `exact_match` 版本，带 `placebo=` 和 `switchers=`。模拟面板上点估计和 SE 与 Stata 绝对差不超过 1.6e-7，switcher / stayer 计数完全一致。书中 bin_stag 数据 AS = WAS 0.00685131284820，Stata 0.00685131227074。numdailies 数据 AS 0.0061187，Stata 0.0060609，原因是 Stata 用回归求格均值，基期水平多时精度下降；Stata 自己精确算出的格均值 .0139209 等于我们的值，did_multiplegt_stat 给的是 .0136048。DR 估计量（Stata 不加 `exact_match` 时的默认）没有做，现在会报 `MethodIncompatibility`，是否实现待负责人决定 |
| 5 | 无需改动 | 自由度已经返回，只是不在报告查看的位置：在 `data_info["df_by_coefficient"]`（ntrgap 36.4071）和 `diagnostics["satterthwaite_dof"]` |
| 6 | 已修 | `sp.did_imputation` 的 `pretrend_test` 新增 `f_statistic`、`df_num`、`df_denom`（G−1）和 `f_pvalue`。Wolfers 数据上 2.0815450、p 0.0333110，与 Stata `e(pre_F)` / `e(pre_p)` 一致 |
| 不是 StatsPAI 的问题 | 无需改动 | Stata 命令版本、书中写法与模拟误差的问题 |

## 1.（中）`sp.did_multiplegt_dyn`：在非平衡面板中，对“晚进入”组的切换者认定与 Stata 不同

**现象**：Gentzkow 等（2011）的县级面板不平衡（部分县 1868 年之后才出现在数据中）。effects 1–3 与 placebo 1 和 Stata 不一致，effect 4 和 placebo 2–4 一致。

| | Stata `did_multiplegt_dyn` | StatsPAI |
|---|---|---|
| Effect_1（切换者数） | 0.0144244（1119） | 0.014548（1122） |
| Effect_2 | 0.0190899（1054） | 0.019631（1057） |
| Effect_3 | 0.0207147（984） | 0.021321（988） |
| Effect_4 | 0.0272653（917） | 0.027265（917） |

**定位**（逐步缩小样本得到）：

- 只保留 16 期都观测到的县（平衡子面板）：两边完全一致（Effect_1 = 0.0175817，711 个切换者）。
- 只保留 1868 年起就在、没有中间缺口的县（只有“提前退出”的县）：一致（0.0176033，712）。
- 只保留到 1928 年都在、没有中间缺口的县（含晚进入的县）：**不一致**，Stata 0.0157935（1084），StatsPAI 0.015918（1087）。
- 中间有缺口、且第一次变化恰好发生在缺口之后的 12 个县，两边都不算切换者，与此无关。

所以差异来自“晚进入”的组：StatsPAI 多认定了 3 个切换者。Stata 的 `did_multiplegt_dyn.ado` 以每组第一个非缺失处理值为基期处理（`min_time_d_nonmiss_XX`，第 519–543 行），把进入之前的结果设为缺失（第 665 行），并在切换前一期处理缺失时把该组改为从不切换（第 676 行）。估计在 StatsPAI 对晚进入组的进入前时期或基期的处理与此不同。

**最小复现**：

```python
import numpy as np, statspai as sp
from dd_data import read            # books/de-chaisemartin-dhaultfoeuille-did
g = read("gentzkow").sort_values(["cnty90", "year"])
gap = g.groupby("cnty90")["year"].transform(lambda y: (np.diff(y.values) > 4).any())
ly = g.groupby("cnty90")["year"].transform("max")
r = sp.did_multiplegt_dyn(g[~gap & (ly == 1928)], "prestout", group="cnty90", time="year",
                          treatment="numdailies", dynamic=0)
print(r.detail[["delta_l", "n_switchers"]])     # 0.015918, 1087
```

```stata
bys cnty90 (year): gen gap = (year-year[_n-1]>4) & _n>1
bys cnty90: egen anygap=max(gap)
bys cnty90: egen ly=max(year)
keep if !anygap & ly==1928
did_multiplegt_dyn prestout cnty90 year numdailies, effects(1)   // .0157935, 1084 switchers
```

可用 Stata 的 `save_sample` 选项导出 `_did_sample`、`_effect`，对照 StatsPAI 的切换者名单，找出这 3 个县。

**影响**：第 8 章的 `ex8_2_dcdh`、`ex8_2_ytilde`、`ex8_4_normalized` 及其检验（共 5 项 ❌/⚠️）。平衡面板（Wolfers、Moser–Voena）不受影响。

---

## 2.（中）`sp.callaway_santanna` 拒绝随时间变化的权重，`csdid` 可以接受

**现象**：书中 Wolfers（2006）的 Callaway–Sant'Anna 估计用各州逐年人口加权：

```stata
csdid div_rate [weight=stpop], ivar(state) time(year) gvar(cohort) notyet agg(event)
```

StatsPAI 的 `sp.callaway_santanna(..., weights="stpop")` 报 `MethodIncompatibility`，要求权重在单位内不变。

**Stata 的做法**：`csdid` 对每个 2×2 比较调用 `drdid`，权重按该 2×2 的基期（`tmt==0`）那一行取值并归一化。因此每个 ATT(g,t) 都以基期年份的人口加权。

**对照**：改用组内不变的 1968 年人口（数据中的 `stpop1968`）时，两边 50 个结果（Pre_avg、Post_avg、事件时间 −28…19）全部一致（`ex6_7_cs_1968` ✅）。书中原命令 `ex6_7_cs` 无法在 StatsPAI 中运行（❌）。

**建议**：支持 `csdid` 的约定（每个 2×2 用基期权重），或至少在报错中说明 `csdid` 的做法。

---

## 3.（中）`sp.fect`（IFE）达到 `max_iter` 时不收敛，却不给任何警告

**现象**：书中第 4 章 `fect patents, treat(twea) unit(subclass) time(year) method("ife") r(2) tol(1e-4)`（Moser–Voena，7,248 × 40 的平衡面板）。

| 设置 | StatsPAI ATT | 迭代次数 / converged |
|---|---|---|
| `tol=1e-4`（默认 `max_iter=1000`） | 0.19021 | 1001 / **False**，无警告 |
| `tol=1e-4, max_iter=10_000` | 0.13085 | 2580 / True |
| `tol=1e-6, max_iter=20_000` | 0.03603 | 20001 / False |
| Stata `fect ..., tol(1e-4)` | 0.29666 | Stata 自己的收敛准则 |

```python
f = sp.fect(mv, y="patents", treat="twea", unit="subclass", time="year", method="ife", r=2, tol=1e-4)
f.model_info["converged"], f.model_info["niter"]     # (False, 1001)，没有 warning
```

**问题**：

1. 默认 `max_iter=1000` 时 EM 没有收敛，`model_info["converged"]` 为 False，但调用方不会收到 `warnings.warn` 或 `violations`。用户拿到的是迭代中途的数字。
2. 这个问题的 EM 收敛极慢，结果取决于停止规则：StatsPAI 和 Stata 在名义上相同的 `tol(1e-4)` 下停在不同位置（0.131 vs 0.297），把 tol 收紧后 StatsPAI 继续移向 0.036。两边的收敛量（目标函数相对变化还是参数变化）可能不同，建议在文档中写明，并与 Stata `fect` 的判据对齐。

**影响**：`ex4_2_ife`、`ex4_2_ife_es`（❌，已注明）。

**交叉验证（附带说明）**：`sp.fect(cv=True)` 的默认值按 R 版 fect（rolling 留出、20 折、1-SE 规则），在这里选 r = 0。Stata 版 `fect ..., cv` 用 10 折、每块 3 期、取 MSPE 最小者，选 r = 2。用 `k=10, cv_nobs=3, cv_method="block", cv_rule="min", r_range=(0, 4)` 时 StatsPAI 也选 r = 2（`ex4_2_cv` ✅）。这不是错误，但建议在文档中写明与 Stata 版 fect 的默认值差异。

**随机性（低）**：`sp.fect(cv=True, seed=1)` 的交叉验证折并不由 `seed` 决定，而是用 `np.random.default_rng(random_state)`（`synth/fect.py` 第 1127 行）。`random_state` 默认 None，所以每次运行的折不同：同一脚本在一次完整的 compare 中选出 r ≠ 2（❌），单独运行时选出 r = 2。设 `random_state=1` 后结果可复现。`seed` 和 `random_state` 两个参数分别控制 bootstrap 和 CV，容易混淆；建议 `seed` 在 `random_state` 未给时也用于 CV，或者在文档中写明。

---

## 4.（低）缺少 `did_multiplegt_stat`（AS / WAS 估计量）

第 8 章两处用到 `did_multiplegt_stat ..., placebo(1) exact_match`：原处理变量（AS 0.0060609、WAS 0.0057148 及其 placebo），以及二元化、交错化后的 `bin_stag`。StatsPAI 没有对应函数（只有 `did_multiplegt_dyn` 和 `did_had`），`ex8_6_stat`、`ex8_7_bin_stat` 只有 Stata 数字（❌，已注明）。

---

## 5.（低）`sp.regress(..., dfadjust=True)` 不报告 Bell–McCaffrey 自由度

Pierce–Schott 的 `reg delta2001 ntrgap, vce(hc2 indusid, dfadjust)`：标准误与 p 值都和 Stata 一致（p = 0.136324），但 Stata 在 `r(table)` 的 `df` 行给出每个系数的 BM 自由度（36.407）。StatsPAI 的 `model_info["dfadjust"]` 只是 `True`，没有返回这个自由度，用户无法报告 CI 用的 df。建议在 `model_info` 中加入按系数的 df。

---

## 6.（低，约定）`sp.did_imputation` 的预趋势检验报告 χ²，Stata 报告 F

`did_imputation ..., pre(13)` 的 `e(pre_F)` = 2.081544，p = 0.033311，用的是 F(13, G−1)。StatsPAI 的 `model_info["pretrend_test"]` 给 Wald χ² = 27.060（= 13 × F），p = 0.0122（χ² 分布）。数值等价，但默认 p 值不同（0.0122 vs 0.0333），容易让用户以为结果不一致。建议同时给出 Stata 口径的 F 和 p（分母自由度 = 聚类数 − 1）。复现中用 `F = χ²/13`、`scipy.stats.f.sf(F, 13, 48)` 得到与 Stata 相同的 0.033311（✅）。

---

## 不是 StatsPAI 的问题

- **`sotable` 15.0.1 在 Stata 18 中出错**：它在算完结果、显示时调用 `_coef_table, pmatrix() cimatrix() cititle()`，这些是 Stata 19 的选项，在 Stata 18 中报 r(198)。复现用 `stata/sotable18.ado`（同一程序，去掉这三个选项）。`sotable` 在 stata-code MCP 会话中还会因 `frame copy default` 失败，用批处理模式运行即可。
- **书中代码的 `pretrends, numpre(6)`**：把 e(b) 的前 6 个系数（`reltimeminus1`…`reltimeminus6`，即 t = −1…−6）当作相对时间 −6…−1 的顺序。这是书中写法的结果，StatsPAI 用同一系数向量和 `num_pre_periods=6` 得到相同的设定。斜率 0.009825 vs 0.009834（⚠️ 8.7e-4），差异来自 `pretrends` 的求根容差 ε^¼ ≈ 1.2e-4 和 Genz–Bretz 拟蒙特卡洛积分。
- **sup-t 临界值与 p 值**：两边都是模拟（`sotable` 与 `sp.uniform_bands`），只能在蒙特卡洛误差内一致（🎲 / ⚠️）。
- **`did_multiplegt_dyn` 的 `dynamic=k-1`**：Stata 的 `effects(k)` 对应 StatsPAI 的 `dynamic=k-1`，文档已写明，属于 API 约定。
- **联合检验 p = 6.7e-12 的相对差 2e-4**（Wolfers，`ex6_8_tests` 的 effects 联合检验）：在这么远的尾部，χ² 统计量约 3e-6 的相对差就会让 p 值相对差 2e-4。各效应与标准误一致到 1e-4。
- **HonestDiD 相对幅度区间（第 4 章，M̄ = 1）**：StatsPAI [−0.19830, 0.22320]，Stata [−0.19629, 0.22125]。两边都在 0 ± 20·sd 的 1,000 点网格上反解检验（步长 0.0018），端点相差约一个网格步长（🎲）。另外，书中代码把恒为 0 的 `reltimeminus0` 作为第 19 个前期系数（方差为 0）传给 `honestdid`，StatsPAI 用 18 个前期系数。
- **`sdid_event` 的逐年效应**：`sp.sdid` 只返回总体 ATT 和单位、时间权重。逐年效应由权重算出（均值与 `sp.sdid` 的 ATT 一致），与 Stata 的 `e(H)` 对照。这只是输出不同，不是错误；若 `sp.sdid` 直接给出逐期效应会更方便。
