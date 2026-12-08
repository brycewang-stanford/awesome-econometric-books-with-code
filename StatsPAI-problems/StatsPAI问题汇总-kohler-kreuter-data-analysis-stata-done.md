# StatsPAI 问题汇总 — Kohler、Kreuter、Haensch《Data Analysis Using Stata》（第 4 版，2026）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`5f4db8efc`，2026-12-08）：
  C2（`kernel="epan"`）、C1 中 `sp.regress` 的频数权重、B3（`base_value=`）已在主分支上，未发布；
  其余各条在主分支上仍是原样。
- 范围：作者的 do-file（`an1cmdkkh.do`、`an2kkh.do`、`anincome.do`、`anbeta.do`、`ml_step1.do`、
  `foreachkkh.do`、`crlsat.do`、`p2.ado`、`denscomp.do`、`gr*.do` 中的回归）以及第 1–5、7–12 章正文
  所讲的命令（本机没有第 4 版正文，按各章主题和书中数据整理）。脚本在
  [`books/kohler-kreuter-data-analysis-stata/`](../books/kohler-kreuter-data-analysis-stata/)，
  逐例报告见 [`parity/PARITY.md`](../books/kohler-kreuter-data-analysis-stata/parity/PARITY.md)
  （**156 ✅ · 0 ⚠️ · 0 ❌**）。
- 复现数据：`read(...)` 来自 `books/kohler-kreuter-data-analysis-stata/daus_data.py`（下载 Stata Press 的
  `daus4.zip` 到 `~/.cache/daus-data`），Stata 读同一批 `.dta` 和原始文本文件。

本书 156 个结果全部与 Stata 一致到 1e-4 以内（大多数到 1e-12），**没有发现算错的数值**。下面各条是
默认值与 Stata 不同、缺功能或不方便的地方：用户照 Stata 的习惯调用时会得到不同的数，或者要绕路。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.estat(m, "hettest")` 默认用全部回归元、iid 版本（R `bptest`），Stata `estat hettest` 默认用拟合值、正态版本：同一模型 chi2(2) 253.72 vs Stata chi2(1) 2837.14（已在文档中说明） | 默认值与 Stata 不同 | 9 |
| B2 | `sp.estat(m, "ovtest")` 默认 `powers=3`（加 ŷ²、ŷ³，F(2,·)），Stata `estat ovtest` 加 ŷ²–ŷ⁴，F(3,·)（已在文档中说明） | 默认值与 Stata 不同 | 9 |
| B3 | `sp.mlogit(base=1)` 的 `base` 是排序后取值的**下标**，不是取值：`base=1` 以 pib==2（CDU/CSU）为基准，而 Stata `baseoutcome(1)` 以 pib==1（SPD）为基准；没有任何提示 | 约定差异，易误用（主分支已加 `base_value=`） | 10 |
| C1 | `sp.sumstats` 只有分析权重，没有频数权重（`summarize [fweight=]`）：N 和标准差都不同（N 81 vs 4875；sd 18.6263 vs 18.5129）；1.47.0 的 `sp.regress` 也拒绝 `weights_as="frequency"` | 缺功能（`sp.regress` 部分主分支已加） | 3 |
| C2 | `sp.kdensity` 没有 Stata 默认的 Epanechnikov 核（单位方差，支撑 ±√5）：`"epanechnikov"` 是 Stata 的 `epan2`，要把带宽乘 √5 才得到 Stata 默认的密度 | 缺功能（主分支已加 `kernel="epan"`） | 7 |
| C3 | `sp.svydesign` 遇到缺失权重直接报错、`sp.survey.svymean` 遇到缺失的 y 报错；Stata `svy:` 按完整个案删去这些观测。要先手动筛样本再建设计 | 不便 | 8 |
| C4 | `sp.logit(..., odds_ratio=True)` 的 `params` / `summary()` 仍是对数优势比，优势比只在 `model_info["odds_ratio"]` 里；Stata `logistic` / `logit, or` 直接显示优势比 | 不便 | 10 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：4 条已修，1 条此前已修，2 条不是问题；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ldv.py` 和 `tests/test_book_dec08_expt.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 不是问题 | 默认是 R `bptest` 的口径，文档已写明；`variables="fitted", version="normal"` 给出 Stata 默认的 2837.1400。本轮还让 `rhs=True` 对 hettest 生效 |
| B2 | 不是问题 | 默认是 R `resettest` 的口径，文档已写明；`powers=4` 给出 Stata 的 F(3,2154) = 24.70 |
| B3 | 已修（StatsPAI 495cad4e2，未发布） | `base_value=` 主分支已有。本轮让 `mlogit(base=k)` 在 k ≠ 0、k 又是某个结果取值、而第 k 位是另一个类别时发 `UserWarning`，提示改用 `base_value=k`；默认 `base=0` 不警告。`base_value=1` 与 Stata `baseoutcome(1)` 一致（`_b[2:x1]` 1.989705639148） |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.sumstats` 新增 `weights_as="frequency"`（要求整数权重），与 Stata `summarize [fw], detail` 和 `_pctile` 一致到 1e-13。`sp.regress(weights_as="frequency")` 主分支已有。顺带修了解析权重下 `"p2.5"` 这类小数百分位返回变异系数的 bug |
| C2 | 此前已修 | 主分支有 `kernel="epan"`，等于 `"epanechnikov"` 带宽乘 √5（50 点网格上差 3e-17） |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.svydesign` / `SurveyDesign` / `svymean` / `svytotal` 新增 `missing="drop"`，按 Stata `svy:` 的完整个案处理，并记 `n_dropped`。与 Stata 18 一致：mean 10.832130634774611，se 0.308752247901255，N 50，df 8。默认 `"error"` 不变 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `odds_ratio=True` 时 `summary()` 在系数表下加印优势比表，所有 logit 结果都有 `.odds_ratios()`；`params` 仍是对数优势比，docstring 已改正。与 `logit b x1 x2, or` 一致：OR(x1) 1.146279223496，SE 0.242083528540 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 默认值与 Stata 不同

1. **B1 `estat hettest` 的默认版本。** 第 9 章：
   ```python
   import statspai as sp
   from daus_data import read
   d = read("data1")
   m = sp.regress("rent ~ size + hhinc", data=d)
   sp.estat(m, "hettest", print_results=False)["statistic"]                     # 253.72382972837
   sp.estat(m, "hettest", variables="fitted", version="normal",
            print_results=False)["statistic"]                                   # Stata 默认的数
   ```
   Stata：`regress rent size hhinc` 后 `estat hettest` 给出拟合值、正态版本的 chi2(1) = 2837.14；
   `estat hettest, rhs iid` 才是 253.7238（两者都与 StatsPAI 对应写法一致到 1e-12）。
   原因：StatsPAI 的默认取 R `lmtest::bptest` 的约定，文档已写明。建议：考虑在 `print_results=True`
   的输出里写明所用版本，或提供 `stata=True` 一类的开关；从 Stata 迁移的用户最容易在这里拿到不同的数。

2. **B2 `estat ovtest` 的幂次。** 同一模型：`sp.estat(m, "ovtest")` 给 F(2, 2155) = 33.63；
   Stata `estat ovtest` 是 F(3, 2154) = 24.70，与 `sp.estat(m, "ovtest", powers=4)` 一致。原因同上（R
   `resettest` 的默认），文档已写明。

3. **B3 `sp.mlogit` 的 `base` 是下标。** 第 10 章，政党倾向 pib ∈ {1,…,6}：
   ```python
   pib = d[d["pib"].between(1, 6)]
   ml = sp.mlogit("pib ~ men + age + yedu", data=pib, base=1)
   ml.params.index[:4]    # ['[1.0]_cons', '[1.0]men', ...]：基准是 pib==2，不是 pib==1
   ```
   Stata：`mlogit pib men age yedu if inrange(pib,1,6), baseoutcome(1)` 以 SPD（pib==1）为基准。
   1.47.0 中要写 `base=0` 才对应 `baseoutcome(1)`；结果本身没有错，但写法与 Stata 同名选项的含义不同，
   且不发警告。主分支已加 `base_value=` 按取值指定基准，`base="most_frequent"` 为 Stata 默认；建议
   在 `base` 传入的整数恰好也是某个结果取值、且与下标含义不同时发一条警告。

## C. 缺功能 / 不方便

1. **C1 频数权重。** 第 3 章 `freqwe.dta`（每个出生年份一行，`n` 是该年出生的人数）：
   ```python
   f = read("freqwe")
   sp.sumstats(f, vars=["ybirth"], weights="n", stats=["n", "mean", "sd"], output="numeric")
   # N 81, mean 1964.4519, sd 18.6263   —— 按分析权重
   ```
   Stata `summarize ybirth [fweight=n]`：N 4875，mean 1964.4519，sd 18.5129。均值相同，N 和标准差不同。
   复现中先 `f.loc[f.index.repeat(f["n"])]` 展开再算，与 Stata 一致。`sp.regress(weights_as="frequency")`
   在 1.47.0 中报 "not implemented"（主分支已实现）。建议 `sp.sumstats` 增加 `weight_type=`（`sp.collapse`
   已有同名参数）。

2. **C2 Stata 默认核。** 第 7 章 `denscomp.do`：`kdensity linc, at(grid)` 默认 Epanechnikov
   K(u) = 3/(4√5)(1 − u²/5)，|u| < √5。`sp.kdensity(..., kernel="epanechnikov", bw_method="stata")`
   的带宽与 Stata 的 `r(bwidth)` 一致，但核是 `epan2`，密度与 Stata 默认不同（与 `kernel(epan2)` 一致）。
   复现中用 `bandwidth=√5·h` 得到 Stata 默认的密度（50 个格点都一致到 1e-12）。主分支已加 `kernel="epan"`。

3. **C3 调查设计中的缺失值。** 第 8 章：
   ```python
   sp.svydesign(d, weights="xweights", strata="strata", cluster="psu")
   # ValueError: All sampling weights must be finite   （xweights 有 11 个缺失）
   sp.survey.svymean("income", design)
   # MethodIncompatibility: 1868 row(s) have a missing value in ['income'] ...
   ```
   Stata `svy: mean income` 删去缺失观测后计算（N 2996，26 个层、531 个 PSU）。StatsPAI 的提示建议用
   `subpop=` 处理缺失 y，但那是另一种估计（保留全部 PSU 的方差贡献），与 Stata 默认不同；要得到 Stata 的数，
   须先删完整个案再建设计。建议：给 `svydesign` 一个 `missing="drop"` 选项，删除权重缺失的行；`svymean`
   的提示里同时写出 Stata 的完整个案做法。另：`data1` 有一个只有一个 PSU 的层，StatsPAI 默认按
   `singleunit(certainty)` 处理并发警告，Stata 默认给缺失标准误；两者在 `certainty`、`centered`
   （`lonely_psu="adjust"`）、`scaled`（`"average"`）三种设定下都一致。

4. **C4 优势比的显示。** `sp.logit("owner ~ age + hhinc1000 + east", data=d, odds_ratio=True)` 的
   `summary()` 仍显示系数，`params` 仍是对数优势比；优势比与其标准误在 `model_info["odds_ratio"]`
   （与 Stata `logistic` 一致）。建议 `odds_ratio=True` 时 `summary()` 显示优势比表，或在结果上提供
   `odds_ratios()` 方法（`MEGLMResult` 已有同名方法）。

## 不是 StatsPAI 的问题

1. **作者 `ml_step1.do` / `ml_step2.do` 的浮点比较。** 循环 `levelsof yedu, local(K)` 后用
   `if yedu == `k'` 选样本；`yedu` 以 float 存储，`levelsof` 写出的 16.10000038146973 是 double，
   `yedu == 16.10000038146973` 对任何观测都不成立，于是 “yedu==16.1” 这一分割的 R² 被算成 0
   （正确值 0.0128，排第 9）。参照 do-file 中改为 `if yedu == float(`k')`，StatsPAI 版本不受影响。
2. **`data1` 的 `svyset` 在 Stata 默认下没有标准误。** 有一个层只有一个 PSU，Stata
   `svyset psu [pw=xweights], strata(strata)` 后所有 `svy:` 估计的标准误都是缺失。参照 do-file 用
   `singleunit(certainty)`，并另报 `centered`、`scaled` 两种。
