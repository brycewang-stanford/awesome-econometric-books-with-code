# StatsPAI 问题汇总 — Heiss《Using R for Introductory Econometrics》第 2 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP，以及书中 R 脚本的输出。
- 范围：书中第 1–18 章所有产生数值的 R 脚本（原脚本见
  [`books/heiss-using-r-intro-econometrics/original/`](../books/heiss-using-r-intro-econometrics/original/)）。
  StatsPAI 脚本在 [`books/heiss-using-r-intro-econometrics/`](../books/heiss-using-r-intro-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/heiss-using-r-intro-econometrics/parity/PARITY.md)。
  270 个结果全部与 Stata 一致（✅），以下问题均已在脚本里绕开，不影响一致性。
- 复现数据：`data(...)` 来自 `books/heiss-using-r-intro-econometrics/hr_data.py`（即 `wooldridge` 包）。
- 本书与 Python 版（[`StatsPAI问题汇总-heiss-using-python-intro-econometrics-done.md`](StatsPAI问题汇总-heiss-using-python-intro-econometrics-done.md)）
  例题相同、所用 R 包不同。下面只列 R 版翻译时碰到的问题；两本书共有的问题标注「同 Python 版」，只给简短复现。
- 已对照 StatsPAI `CHANGELOG.md` 的 [Unreleased]：常数项统一为 `Intercept`、IV 系数改为内生变量在前、
  `sp.panel` 改用 patsy 标签三项已经修好，下面不再列为问题（见文末）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.intreg` 的上下界为 `np.inf` 时所有系数静默变为 NaN（同 Python 版） | 静默行为 | 17 |
| B2 | `sp.panel(ssc=...)` 的报错信息与实际行为不符：说只能用 `'stata'`/`'fixest'`，但 `'linearmodels'` 也被接受 | 文档/信息 | 14 |
| C1 | 没有「不做小样本校正」的聚类标准误（R `plm` + `vcovHC` 的默认口径） | 缺功能 | 14 |
| C2 | HAC 只有 Bartlett 核、固定滞后阶数；没有二次谱核与 Andrews 自动带宽（R `sandwich::vcovHAC`） | 缺功能 | 12 |
| C3 | `sp.three_sls` 没有残差协方差的自由度校正选项（Stata `reg3, dfk`、R `systemfit` 默认） | 缺功能 | 16 |
| C4 | 没有 ANOVA 表（R `car::Anova`，type II） | 缺功能 | 6, 7 |
| C5 | `predict` 参数名不统一；`residuals()` 默认返回 ndarray（同 Python 版） | API 不一致 | 9, 12, 17 |
| C6 | `sp.unitroot` 不给出检验回归的系数表（同 Python 版） | 缺功能 | 18 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：8 条已修；末尾两节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_panel.py`、`tests/test_book_dec05_ols.py`、`tests/test_book_dec05_systems.py` 和 `tests/test_book_dec05_tsmisc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | 同 Python 版 B1：`sp.intreg` 把下界 `-inf`、上界 `+inf` 当作开区间，与 Stata `intreg` 一致 |
| B2 | 已修 | `sp.panel(ssc=...)` 的报错信息列出 `"stata"`、`"fixest"`、`"linearmodels"`、`"none"` 四个取值，并说明不传时的行为 |
| C1 | 已修 | 此前已加 `ssc="none"`，fe / fd / pooled 与 plm 一致。RE 的差别来自 plm 与 Stata 在非平衡面板上的 Swamy–Arora 不同。现在用 `random_method="swar", cluster="entity", ssc="none"`，RE 的 SE 等于 plm `vcovHC`（0.195167122714987、0.123235808256075、0.140296059847995），p 值也一致；`robust="robust"` 等于 `vcovHC(method="white1")` |
| C2 | 已修 | `sp.regress(robust="hac")` 新增 `hac_kernel=`（含二次谱核）、`hac_bandwidth=`（含 Andrews 自动带宽）和 `hac_prewhite=`。例 12-7 的 SE 0.0460683602 / 0.1034900940 / 0.3108939752 / 0.0054300793，与 R `vcovHAC` 一致 |
| C3 | 已修 | `sp.three_sls` 和 `sp.sureg` 新增 `dfk=`、`small=`，默认数字不变。`reg3, dfk` 的 p:q 0.147724440028107（SE 0.410599765123643），与 R systemfit 默认逐位一致 |
| C4 | 已修 | 新增 `sp.anova(model, typ=...)`，typ 取 1、2、3。type II 与 R `car::Anova(type=2)` 一致，type III 与 Stata `anova` 的偏平方和一致，type I 与 Stata 的序贯平方和及 R `anova()` 一致。加权时 F 统计量与 car 一致 |
| C5 | 已修 | `sp.probit` / `sp.logit` / `sp.cloglog` 的 `predict` 接受 `newdata=`。`residuals()` 默认返回数组是有意的设计，`as_series=True` 返回带索引的 Series |
| C6 | 已修 | `sp.unitroot` 结果新增 `.regression`，`summary()` 会打印，系数与 Stata 一致 |
| 不是 StatsPAI 的问题、已在 [Unreleased] 修好 | 无需改动 | R 默认口径差异与此前已修的项，记录备查 |

## B. 静默行为与报错信息

1. **B1 `sp.intreg` 用 `np.inf` 表示开区间时，结果全部为 NaN，没有警告（同 Python 版 B1）。**
   书中 Example 17-4 用 `survreg(Surv(log(durat), uncensored, type="right") ~ ...)`（右删失）。翻译成区间回归时，
   删失观测的上界自然写成 `np.inf`：
   ```python
   r = data("recid"); r["ldurat"] = np.log(r.durat)
   r["ub"] = np.where(r.cens != 0, np.inf, r.ldurat)
   sp.intreg(r, y_lower="ldurat", y_upper="ub", x=["workprg", "priors"]).params   # 全是 NaN
   r["ub"] = np.where(r.cens != 0, np.nan, r.ldurat)                             # 文档要求 NaN：正常
   ```
   Stata：`intreg ln_durat ub workprg priors tserved felon alcohol drugs black married educ age`（`ub` 为缺失）。
   用 `NaN` 后与 Stata、与书中 `survreg` 一致（σ = exp(_b[/lnsigma])，书中 `Log(scale)` 的指数）。
   建议：把 `±inf` 当作无界；或遇到 inf 时报错。

2. **B2 `ssc=` 的报错信息与实际行为不一致。**
   ```python
   c = data("crime4")
   f = "np.log(crmrte) ~ d83 + d84 + d85 + d86 + d87 + lprbarr + lprbconv + lprbpris + lavgsen + lpolpc"
   kw = dict(entity="county", time="year", method="fd", constant=True, cluster="county")
   sp.panel(c, f, ssc="stata", **kw).std_errors.iloc[0]          # 0.0137846（= Stata vce(cluster)）
   sp.panel(c, f, ssc="linearmodels", **kw).std_errors.iloc[0]   # 0.0137205（被接受）
   sp.panel(c, f, ssc="none", **kw)
   # MethodIncompatibility: ssc='none' is not supported; use 'stata' or 'fixest'.
   #   -> recovery: ... omit it for linearmodels.
   ```
   信息说只能用 `'stata'`/`'fixest'`、「linearmodels 口径请省略该参数」，但 `ssc="linearmodels"` 实际可用，
   且结果与省略时（= `'stata'`）不同。建议报错信息列出全部合法取值，并说明各自的校正因子。

## C. 缺功能与 API

1. **C1 没有不做小样本校正的聚类标准误。**
   书中 `Example-13-9-ClSE.R`：`coeftest(reg, vcovHC)`（`plm` 一阶差分，按县聚类的 Arellano 估计量，**不乘任何因子**），
   以及 `vcovHC(reg, type="sss")`（乘 G/(G−1)·(N−1)/(N−K)，= Stata）。
   | 口径 | 常数项 SE |
   |---|---:|
   | R `vcovHC`（书中默认） | 0.0135800 |
   | R `vcovHC(type="sss")` = Stata `vce(cluster county)` = `sp.panel(ssc="stata")` | 0.0137846 |
   | `sp.panel(ssc="linearmodels")` | 0.0137205 |
   StatsPAI 的三种 `ssc` 都得不到书中默认值，脚本只好把 `ssc="stata"` 的标准误乘
   √((G−1)/G·(N−K)/(N−1)) 还原（与 R 一致到 1e-7）。
   建议：`ssc` 增加 `"none"`（或 `"hc0"`），即 sandwich/plm 的 CR0。

2. **C2 HAC 方差只有 Newey–West（Bartlett 核、手动滞后）。**
   书中 Example 12-7：`coeftest(reg, vcovHAC)`，`sandwich::vcovHAC` 默认用二次谱核（Quadratic Spectral）、
   Andrews (1991) AR(1) 自动带宽（本例 2.28），再乘 n/(n−k)。书中标准误：log(mincov) 0.0461，log(prgnp) 0.1035，
   log(usgnp) 0.3109，趋势 0.0054。
   `sp.regress(..., robust="hac")` 只有 `hac_lags`、`hac_small`，没有核与带宽选择；Stata 自带命令也没有
   （需 `ivreg2, kernel(qs) bw(auto)`）。脚本改为比较 `robust="hac", hac_lags=2, hac_small=True` 与 `newey, lag(2)`（一致），
   书中数值写在正文里。
   建议：增加 `hac_kernel=`（bartlett / parzen / qs）与 `hac_lags="auto"`（Newey–West 1994、Andrews 1991）。

3. **C3 `sp.three_sls` 没有自由度校正选项。**
   书中 Example 16-5 用 `systemfit(..., method="3SLS")`，其默认 `methodResidCov="geomean"`：残差协方差除以
   √((N−K₁)(N−K₂))，与 Stata `reg3, dfk` 一致（hours 方程 log(wage) 系数 1781.933，SE 439.884）。
   `sp.three_sls(equations, data, instruments, maxiter, alpha)` 只能得到除以 N 的口径（= `reg3` 默认，脚本比较的就是它），
   复现不了书中打印的数值。
   建议：增加 `dfk=True` 之类的选项（以及 `small=True`，与 `reg3, small` 对应）。

4. **C4 没有 ANOVA 表。**
   书中 `Example-6-2-Anova.R`、`Regr-Factors-Anova.R`、Example 7-8 用 `car::Anova(res)`（type II）。
   StatsPAI 没有 `sp.anova`；对无交互项的模型，type II 的 F 等于该项所有系数的联合检验，脚本逐项调用 `sp.test`
   （Stata `testparm`）拼出该表，结果一致。有交互项时 type II 不再等于简单联合检验，用户只能自己推导。
   建议：提供 `sp.anova(result, typ=2)`。

5. **C5 `predict` 参数名不统一、`residuals()` 默认返回 ndarray（同 Python 版 C1、C2）。**
   `sp.regress` 结果 `predict(newdata=...)`，`sp.logit`/`sp.probit` 结果只接受位置参数 `X_new`；
   `fit.residuals()` 默认无索引，赋回原数据框需 `as_series=True`。R 用户习惯 `predict(res, newdata)`、
   `resid(res)` 都返回带名字的向量，迁移时尤其容易出错。

6. **C6 `sp.unitroot` 没有检验回归的系数表（同 Python 版 C3）。**
   书中 `Example-18-4-urca.R`：`summary(ur.df(log(inven$gdp), type="trend", lags=1))` 打印检验回归。
   `sp.unitroot` 只返回统计量与 p 值；脚本用 `sp.regress` 手写该回归。

## 不是 StatsPAI 的问题（R 的默认口径与 Stata 不同，脚本里已说明）

- `car::hccm` 默认是 HC3，不是 Stata `robust` 的 HC1；对应 `robust="hc3"` 与 `vce(hc3)`。`hccm(type="hc0")` 用 `hc0.ado` 换算。
- `plm(model="fd")` 的差分方程保留常数项；`sp.panel(method="fd")` 默认没有，需 `constant=True`（已有此选项）。
- `mfx::logitmfx`、`censReg::margEff` 把 `I(exper^2)` 当作独立变量求偏效应；StatsPAI 与 Stata 对平方项求全导数，
  脚本把 `expersq` 作为数据列放入公式即可一致。
- `Example-17-1-5.R` 的受约束模型是 **logit**，而完整模型是 probit，`lrtest(restr, probitres)` 比较的是两种不同模型的似然；
  这是书中代码的问题，脚本照书计算并注明。
- R、NumPy、Stata 的随机数发生器不同：模拟用 NumPy 按书中种子生成，Stata 读同一批随机数，所以两者一致，但与书中印出的模拟数值只在模拟误差内相近。
- `quantmod`/Yahoo Finance 的数据会被修订，没有固定的参照值，未纳入比较。

## 已在 [Unreleased] 修好（1.47.0 中仍存在，脚本已兼容新旧两种）

- 常数项名称不统一：`sp.regress` 为 `Intercept`，`sp.tobit`/`sp.intreg`/`sp.panel` 为 `const`，`sp.poisson` 为 `_cons`。
- IV 系数顺序：1.47.0 把内生变量放在最后，Stata（和 `AER::ivreg`）放在最前；脚本用 `endog_first` 按名字重排。
- `sp.panel` 的标签与 `sp.regress` 的 patsy 标签不同；脚本按后缀匹配。
