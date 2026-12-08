# StatsPAI 问题汇总 — Heiss & Brunner《Using Julia for Introductory Econometrics》（2023）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新发布版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`5f4db8efc`，2026-12-08）。
- 范围：书中第 1–18 章所有产生数值的 Julia 脚本（`original/JlSource/01`–`18`）。脚本在
  [`books/heiss-using-julia-intro-econometrics/`](../books/heiss-using-julia-intro-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/heiss-using-julia-intro-econometrics/parity/PARITY.md)：
  **258 个结果全部与 Stata 一致（✅）**，没有 ⚠️ 和 ❌。
- 复现数据：`read(...)` 来自 `books/heiss-using-julia-intro-econometrics/hj_data.py`（Python 包 `wooldridge`，
  外加从 Rdatasets 固定提交下载的 `CPS1985`）；`python hj_data.py` 写出 `.dta` 供 Stata 读取。
  模拟用 NumPy 按书中种子抽样并存盘，Stata 读同一批抽样。
- 本书与已完成的 Python 版（`heiss-using-python-intro-econometrics`）例题大体相同，Python 版报告中的
  5 条问题已在主分支处理；本书没有发现新的“算错的数值”。下面只有一条，而且主分支已经加上。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | `sp.three_sls` 在 1.47.0 没有 `dfk`：书中 linearmodels `IV3SLS(...).fit(debiased=True)` 的结果（= Stata `reg3, dfk`）复现不了；主分支已加 `dfk=` / `small=`，尚未发布 | 缺功能（主分支已修） | 16 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 1 条问题和 1 条小建议都已处理。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 此前已修，已复核 | 主分支 `sp.three_sls(..., dfk=True)` 在 mroz 上得到 nwifeinc −0.176983（SE 3.583623）、logwage 1781.933409（SE 439.884241），与 Stata `reg3, dfk` 及书中 linearmodels `debiased=True` 一致。测试在 `tests/test_book_dec05_systems.py::test_three_sls_dfk_and_small_match_reg3`。 |
| 小建议（`_cons` / `Intercept`） | 已修（`18e3bd677`） | `sp.sureg` / `sp.three_sls` 每个方程的常数项改叫 `eq:Intercept`，与单方程 `sp.regress` / `sp.ivreg` 同名，比较时不用再分别处理。旧名 `eq:_cons`、`equations[eq]["params"]["_cons"]` 到 1.49 为止仍可读，带 `DeprecationWarning`。假设检验中 Stata 写法 `_b[eq:_cons]` / `[eq]_cons` 照常可用，不报警告。数值不变。随后（`f39dbcd10`）`sp.suest` 与 `sp.sqreg(reps=)` 也改为 `eq:Intercept`，`sp.test` / `sp.lincom` 接受 Stata 的 `[eq]_cons`。`sp.var` 等其他多方程模型暂时仍用 `eq:_cons`。测试在 `tests/test_book_dec05_systems.py`、`tests/reference_parity/test_suest_Stata_parity.py`、`tests/test_qreg_accessors_sqreg_bootstrap.py`。两个 commit 都在 1.48.0 之前推上 main。 |

“不是 StatsPAI 的问题”一节四项维持原判，无需改动。

## C. 缺功能

1. **C1 `sp.three_sls` 没有自由度校正的残差协方差（Stata `reg3, dfk`）。**
   书中 `Example-16-5-3SLS.jl` 通过 PyCall 调用 linearmodels：
   `IV3SLS(...).fit(cov_type="unadjusted", debiased=true)`。`debiased=true` 把方程间残差协方差的
   元素 (i, j) 除以 √((n−kᵢ)(n−kⱼ)) 而不是 n，因而系数本身也会变。
   ```python
   import numpy as np, statspai as sp
   from hj_data import read
   m = read("mroz").dropna(subset=["lwage"])
   m["logwage"] = np.log(m.wage); m["expersq"] = m.exper ** 2
   r = sp.three_sls(
       equations={"hours": ("hours", ["educ", "age", "kidslt6", "nwifeinc"], ["logwage"]),
                  "logwage": ("logwage", ["educ", "exper", "expersq"], ["hours"])},
       data=m, instruments=["educ", "age", "kidslt6", "nwifeinc", "exper", "expersq"])
   r.params["hours:nwifeinc"]      # -0.188178（= Stata reg3 默认）
   ```
   Stata：`reg3 (hours educ age kidslt6 nwifeinc logwage) (logwage educ exper ex_sq hours), dfk`
   给出 nwifeinc −.17698251、logwage 1781.9334，标准误 3.583623、439.884241，
   与书中 linearmodels `debiased=True` 的结果逐位相同；1.47.0 只能给出不带 `dfk` 的
   −0.188178（标准误 3.558415）。本书比较的是两边都不带 `dfk` 的版本，所以 PARITY 全部 ✅，
   但书中印出的 3SLS 数字复现不了。
   **主分支状态**：`[Unreleased]` 已记 “`sp.sureg(dfk=False, small=False)` and
   `sp.three_sls(dfk=False, small=False)`: Stata's `dfk` and `small`”。用主分支源码
   （`PYTHONPATH=~/Documents/GitHub/StatsPAI/src`）复查：`dfk=True` 得到 nwifeinc −0.176983、
   logwage 1781.933409，标准误 3.583623、439.884241，与 Stata `reg3, dfk` 完全一致。
   发布后可在第 16 章加一个 `dfk=True` 的对照。

## 小建议（不影响结果）

- `sp.three_sls` / `sp.sureg` 的常数项叫 `_cons`，`sp.regress`、`sp.ivreg`、`sp.panel` 等叫 `Intercept`；
  比较时要分别处理。若 `[Unreleased]` 的“一套系数标签”计划也覆盖系统估计，可一并统一。

## 不是 StatsPAI 的问题（记录备查）

- **随机数**：Julia、NumPy 与 Stata 的随机数发生器不同，Julia 的抽样无法在 Python 中重现。
  第 1、2、5、9、17、18 章的模拟用书中种子在 NumPy 中抽样，结果与书中印出的模拟数字接近但不相同；
  StatsPAI 与 Stata 在同一批抽样上逐位一致。
- **Cochrane–Orcutt（例 12.5）**：书中通过 PyCall 调用 statsmodels `GLSAR.iterative_fit`，
  它用 Yule–Walker 估计 ρ；`sp.prais(method="corc")` 与 Stata `prais, corc` 用残差回归估计 ρ，
  两者一致，与书中数字略有差别。这是方法定义不同。
- **LAD 标准误**：书中 QuantileRegressions.jl 的标准误与 Stata `qreg` 默认算法不同；
  系数一致，比较的是 Stata 默认标准误。
- **HC0 / HAC 的小样本因子**：书中 `calc-white-se.jl`（HC0）和 `calc-hac-se.jl`（Wooldridge 公式，
  g = 2）都不乘 n/(n−k)。`sp.regress(robust="hc0")`、`robust="hac", hac_lags=2` 与之相同；
  Stata 的 `vce(robust)` 与 `newey` 带 n/(n−k)，do-file 中乘回 (n−k)/n 后一致（`hc0.ado`）。
