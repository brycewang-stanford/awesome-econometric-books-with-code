# StatsPAI 问题汇总 — Heiss & Brunner《Using Python for Introductory Econometrics》第 2 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
- 范围：书中第 1–18 章所有产生数值的脚本。脚本在
  [`books/heiss-using-python-intro-econometrics/`](../books/heiss-using-python-intro-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/heiss-using-python-intro-econometrics/parity/PARITY.md)。
  285 个结果全部与 Stata 一致（✅），以下问题均已在脚本里绕开，不影响一致性。
- 复现数据：`data(...)` 来自 `books/heiss-using-python-intro-econometrics/hp_data.py`（即 `wooldridge` 包）。
- 已对照 StatsPAI `CHANGELOG.md` 的 [Unreleased]：其中常数项统一为 `Intercept`、IV 系数改为内生变量在前、
  `sp.panel` 改用 patsy 标签三项已经修好，下面不再列为问题（见文末）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.panel(method="fd", cluster=...)` 在时间变量同时作回归元时报错 | 报错 | 13–14 |
| B1 | `sp.intreg` 的上下界为 `np.inf` 时所有系数静默变为 NaN | 静默行为 | 17 |
| C1 | `predict` 的参数名不统一：`sp.regress` 结果接受 `newdata=`，`sp.probit`/`sp.logit` 结果报 TypeError | API 不一致 | 17 |
| C2 | `residuals()` / `fitted_values()` 默认返回无索引的 ndarray | API 易错 | 9, 12, 15 |
| C3 | `sp.unitroot` 不给出检验回归的系数表 | 缺功能 | 18 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 5 条逐条处理完毕：3 条已修，1 条此前已修，1 条无需改动；末尾两节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py` 和 `tests/test_book_dec05_tsmisc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | `sp.panel(method="fd", cluster=...)` 在时间变量同时作回归元时不再报错，year 0.001719（se 0.004062），与 `trend=year` 的写法相同 |
| B1 | 已修 | `sp.intreg` 把下界 `-inf`、上界 `+inf` 当作开区间，与 NaN 相同；下界 `+inf` 或上界 `-inf` 报错。x1 1.58441782、x2 −0.67828733，与 Stata `intreg` 一致 |
| C1 | 已修 | `sp.probit` / `sp.logit` / `sp.cloglog` 的 `predict` 接受 `newdata=`，同时给两种写法时报错；`sp.qreg` 结果也有了 `predict` |
| C2 | 无需改动 | 有意的设计：`residuals(as_series=True)` 返回按估计样本索引的 Series；默认返回数组，避免按索引对齐静默改变现有代码的结果 |
| C3 | 已修 | `sp.unitroot` 结果新增 `.regression`（系数、标准误、t、p），`summary()` 会打印。ADF ct lags(2) 和 PP 的系数与 Stata 一致 |
| 不是 StatsPAI 的问题、已在 [Unreleased] 修好 | 无需改动 | 书中口径差异与此前已修的项，记录备查 |

## A. 报错

1. **A1 一阶差分 + 聚类标准误：时间变量作回归元时报错。**
   书中 Example 13-9 的回归元里有 `year`（差分后成为常数项）。
   Stata：`xtset county year`，`regress D.(lcrmrte year lprbarr), noconstant vce(cluster county)`。
   ```python
   c = data("crime4")
   sp.panel(c, "np.log(crmrte) ~ year + lprbarr", entity="county", time="year",
            method="fd")                     # 正常
   sp.panel(c, "np.log(crmrte) ~ year + lprbarr", entity="county", time="year",
            method="fd", cluster="county")   # ValueError: The column label 'year' is not unique.
   ```
   不带 `cluster=` 时正常；带上就在 `panel/_ssc.py` 的 `panel_ssc_inference` 里报错。
   推测：计算小样本校正时把时间索引列 `year` 与同名的回归元列拼到同一个 DataFrame，列名重复。
   绕开办法：复制一列 `trend = year` 作回归元。之后完整模型（Example 13-9 的 11 个回归元）与
   Stata 完全一致：`D.year` 系数 0.0077134，聚类标准误 0.0137846。

## B. 静默行为

1. **B1 `sp.intreg` 用 `np.inf` 表示开区间时，结果全部为 NaN，没有任何警告。**
   Stata：`generate ub = cond(cens, ., ldurat)`，`intreg ldurat ub workprg priors ...`。
   ```python
   r = data("recid")
   r["ub"] = np.where(r.cens != 0, np.inf, r.ldurat)
   sp.intreg(r, y_lower="ldurat", y_upper="ub", x=["workprg", "priors"]).params
   # const NaN, workprg NaN, priors NaN, sigma NaN
   r["ub"] = np.where(r.cens != 0, np.nan, r.ldurat)   # 文档要求用 NaN
   ```
   用 `NaN` 时与 Stata 一致（完整模型常数项 4.09939，σ = 1.81047）。
   文档写明 `NaN` 表示无界，但 `np.inf` 是 Python 用户最自然的写法（statsmodels、scipy 都用它）。
   建议：把 `±inf` 当作无界处理；或至少在出现 inf 时报错，而不是返回一整列 NaN。

## C. API 与缺功能

1. **C1 `predict` 的参数名不统一。**
   ```python
   ols = sp.regress("inlf ~ educ", data=mroz)
   ols.predict(newdata=X_new)            # 可以
   pr = sp.probit("inlf ~ educ", data=mroz)
   pr.predict(newdata=X_new)             # TypeError: unexpected keyword argument 'newdata'
   pr.predict(X_new)                     # 可以（位置参数，形参名 X_new）
   ```
   同一个概念在线性模型和二值模型里形参名不同（`data`/`newdata` 与 `X_new`），按名字传参的代码换模型就会出错。
   另外线性模型的 `predict` 可以给出预测区间（`what="prediction"`），二值模型没有对应的标准误/区间选项。

2. **C2 `residuals()` / `fitted_values()` 默认返回无索引的 ndarray。**
   估计样本删掉缺失值后，把结果直接赋给原 DataFrame 的一列会长度不符而报错，或（长度碰巧相同时）错位。
   `as_series=True` 能得到带原索引的 Series，但默认值容易出错；书中的 statsmodels 写法 `results.resid`
   返回带索引的 Series。建议默认返回 Series，或至少在长度不符时给出提示 `as_series=True`。
   另：这两个是方法而不是属性（statsmodels 是属性 `resid` / `fittedvalues`），从书中代码迁移时容易写成属性。

3. **C3 `sp.unitroot` 没有检验回归的系数表。**
   书中 Example 18-4 打印 `adfuller(..., regresults=True)` 的回归（滞后水平项、滞后差分、常数、趋势），
   Stata 是 `dfuller ..., regress`。`sp.unitroot` 只给统计量、p 值和临界值；脚本里只好用 `sp.regress`
   手写这条回归（t 值与 ADF 统计量一致，−2.4207）。建议加 `regress=True` 返回该回归的结果对象。


## 不是 StatsPAI 的问题（书中代码与 Stata 口径不同，脚本里已说明）

- `fit(cov_type="HC0")`：statsmodels 的 HC0；Stata `robust` 是 HC1。do 文件用 `hc0.ado` 把方差乘以 (n−k)/n。
- `fit(cov_type="HAC")`：statsmodels 没有小样本因子，Stata `newey` 有；`sp.regress(..., hac_small=True)` 与 `newey` 一致。
- `GLSAR(...).iterative_fit()` 用 Yule–Walker 估计 ρ，与 `prais, corc` / `sp.prais(method="corc")` 略有不同。
- `linear_reset(power=3)` 只加 ŷ²、ŷ³；Stata `estat ovtest` 固定用 2–4 次幂，do 文件手写。
- `get_margeff()` 把 `exper` 与 `I(exper**2)` 当作两个独立变量；`sp.margins` 与 Stata `c.exper##c.exper` 一样对平方项求全导数。
- Breusch–Godfrey：自动检验把前几期缺失的滞后残差设为 0，书中的手工回归删掉这些期，两者都保留。
- 书中第 10–12 章的 Yahoo Finance 数据会被修订，没有固定的参照值，未纳入比较。

## 已在 [Unreleased] 修好（1.47.0 中仍存在，脚本已兼容新旧两种）

- 常数项名称不统一：`sp.regress` 为 `Intercept`，`sp.tobit`/`sp.intreg`/`sp.qreg`/`sp.panel` 为 `const`，`sp.poisson` 为 `_cons`。
  （`sp.three_sls`、`sp.heckman` 等多方程模型仍保留各自的标签。）
- IV 系数顺序：1.47.0 把内生变量放在最后，Stata 放在最前；脚本用 `endog_first` 按名字重排，新旧版本都适用。
- `sp.panel` 的标签 `year[1982]:educ`、`I[exper ** 2]` 与 `sp.regress` 的 patsy 标签不同；脚本按后缀匹配，新旧版本都适用。
