# StatsPAI 问题汇总 — Verbeek《A Guide to Modern Econometrics》（第 5 版，2017）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，也是 PyPI 上的最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 与主分支源码（`5f4db8efc`，2026-12-08）：
  B1 的 `model_info["n_rows"]` / `["n_groups"]` 已在 `[Unreleased]` 中加入，但 `nobs` 的约定未变；
  `sp.sumstats(by=...)` 对非处理变量也标 "Control/Treated" 的问题在主分支上已修（只在 `by` 名字像处理变量时才这样标），
  不再列入。其余各条在 `[Unreleased]` 和主分支中都没有出现。
- 范围：Solomon Negash 的第 5 版复现代码（R：第 2–10 章；Stata 日志：第 2、3、4、5、10 章），只用公开数据能做的部分。
  脚本在 [`books/verbeek-modern-econometrics/`](../books/verbeek-modern-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/verbeek-modern-econometrics/parity/PARITY.md)（123 ✅ · 1 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` 来自 `books/verbeek-modern-econometrics/vb_data.py`，下载 Wiley 旧版（第 2 版）公开页面上的
  25 个数据集到 `~/.cache/verbeek-data`。第 5 版的数据在 Wiley 教师站点，需要账号，没有用。
- 总体：OLS、检验、WLS、Cochrane–Orcutt、IV、非线性 GMM（迭代 GMM 与 CUE）、logit/probit/oprobit、Poisson、
  NB1/NB2、tobit、Heckman 两步法、ADF、Johansen、ARIMA、ARCH/GARCH/EGARCH、面板 BE/FE/RE 与 Hausman 检验，
  125 个比较结果里 123 个与 Stata 一致到 1e-4。没有发现算错的数值。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.panel(method="be")` 的 `nobs` 是个体数（545），Stata `xtreg, be` 的 `e(N)` 是观测数（4,360） | 约定差异 | 10 |
| C1 | `sp.oprobit` 不能拟合只有切点、没有解释变量的有序 probit（`"depvar ~ 1"` 或 `x=[]`），报 `ValueError: need at least one array to concatenate` | 缺功能（崩溃） | 7 |
| D1 | 同为二元/有序选择模型，`sp.logit` 与 `sp.oprobit` 的 `diagnostics` 键名不同：零模型对数似然是 `'Log-Lik. (null)'` 与 `'Log-Likelihood_0'`，伪 R² 是 `'Pseudo R-squared'` 与 `'McFadden_pseudo_R2'` | 不便 | 7 |
| D2 | 公式里分类项被移到数值项前面：`"lnwage ~ male + C(educ) + lnexper"` 的系数顺序是 `C(educ)[T.2.0]…, male, lnexper`，与公式、R、Stata 的顺序不同 | 不便 | 3 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 4 条逐条处理完毕：2 条已修，2 条已补文档；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ldv.py` 和 `tests/test_book_dec08_frontier_panel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已补文档（StatsPAI 495cad4e2，未发布） | `nobs` 不变。`method="be"` 的 `summary()` 现在注明 nobs 是个体数、Stata `e(N)` 是观测数，并指向 `model_info["n_rows"]` / `["n_groups"]`，docstring 同样写明。是否改 `nobs` 留给负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.oprobit("y ~ 1")`、`oprobit(y=, x=[])` 和 `sp.ologit("y ~ 1")` 只估计切点。书中 wtp 数据的切点 −.2683089、−.1208042、.8931163，与 Stata 一致 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | ologit、oprobit、mlogit、clogit 的 `diagnostics` 改用 `sp.logit` 的键名（`Pseudo R-squared`、`Log-Likelihood`、`Log-Lik. (null)`、`LR chi2`、`Prob > chi2`、`AIC`、`BIC`），`model_info` 加了 `ll`、`ll_null`、`lr_chi2` 等。旧键名仍可读，带 `DeprecationWarning`。与 Stata 一致：`ologit y x1 x2` 的 chi2 47.018894627860，ll_0 −102.8115794209 |
| D2 | 已补文档（StatsPAI 495cad4e2，未发布） | patsy 把分类项排在数值项之前，是 patsy 的约定，按名称取系数不受影响。说明已写进 `docs/guides/stata_defaults.md`（公式项的顺序一节），建议按名称取系数 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 约定差异

1. **B1 组间估计的 N。** 书中表 10.2：
   ```python
   import statspai as sp
   from vb_data import read
   m = read("males"); m["EXPER2"] = m["EXPER"] ** 2
   be = sp.panel(m, "WAGE ~ SCHOOL + EXPER + EXPER2 + UNION + MAR + BLACK + HISP + PUB",
                 entity="NR", time="YEAR", method="be")
   be.nobs   # 545
   ```
   Stata：`xtset NR YEAR`，`xtreg WAGE SCHOOL EXPER EXPER2 UNION MAR BLACK HISP PUB, be` → `e(N)` = 4360，
   `e(N_g)` = 545。系数和标准误一致到 2.5e-13。
   原因：`nobs` 取的是组间回归本身的观测数（组均值个数）。`[Unreleased]` 已加 `model_info["n_rows"]` 和
   `["n_groups"]`，但 `nobs` 仍是 545，与 Stata 不同，`PARITY.md` 因此仍记为 ❌（Croissant–Millo
   一书的 `ex2_1_between` 同样如此）。建议 `nobs` 跟 Stata 取行数，组数放在 `n_groups`。

## C. 缺功能

1. **C1 只有切点的有序 probit。** 书中愿付价格（willingness to pay）的有序 probit 之前先拟合只有切点的模型（R：`polr(wtp ~ 1, method="probit")`，
   Stata：`oprobit depvar`），用来做似然比检验的基准：
   ```python
   import statspai as sp
   from vb_data import read
   w = read("wtp")
   sp.oprobit("depvar ~ 1", data=w)         # ValueError: need at least one array to concatenate
   sp.oprobit(data=w, y="depvar", x=[])     # 同上
   ```
   Stata `oprobit depvar`：/cut1 = −.2683089，/cut2 = −.1208042，/cut3 = .8931163（即累计比例 123/312、141/312、254/312 的
   正态分位数），对数似然 −378.19111。原因：`regression/multinomial.py` 的 `_build_matrices` 在
   `add_constant=False`（有序模型不加常数）时对空的 `x_names` 调用 `np.column_stack([])`。
   有序模型应允许零个解释变量（`X` 为 n×0 矩阵），此时只估计切点。`sp.ologit` 走同一函数，应当也一样。
   书中这个模型暂以闭式解展示，不计入比较。

## D. 不便

1. **D1 `diagnostics` 键名不统一。**
   ```python
   b = read("benefits")
   sp.logit("y ~ rr + age", data=b).diagnostics.keys()
   # 'Pseudo R-squared', 'Log-Likelihood', 'Log-Lik. (null)', ...
   sp.oprobit("depvar ~ age + female + income", data=read("wtp")).diagnostics.keys()
   # 'McFadden_pseudo_R2', 'Log-Likelihood', 'Log-Likelihood_0', ...
   ```
   同一个量在两个模型里要用不同的键取，写通用代码时容易 `KeyError`。`model_info` 里的 `ll`、`ll_null`、
   `pseudo_r2` 在 `sp.logit` 上是统一的，本书改用了它们。建议 `diagnostics` 统一键名（或都提供 `model_info` 的这三个键）。

2. **D2 分类项的顺序。**
   ```python
   bw = read("bwages")
   sp.regress("lnwage ~ male + C(educ) + lnexper", data=bw).params.index.tolist()
   # ['Intercept', 'C(educ)[T.2.0]', 'C(educ)[T.3.0]', 'C(educ)[T.4.0]', 'C(educ)[T.5.0]', 'male', 'lnexper']
   ```
   R `lm` 与 Stata `regress lnwage male i.educ lnexper` 都按公式顺序列出（`male` 在前）。这是 patsy 的项排序规则
   （先放不含数值因子的项），不影响估计值，但按位置配对或与 Stata/R 表格对照时容易错位；本书的 do-file
   因此把 `i.educ` 写在 `male` 前面。可以考虑按公式书写顺序输出系数，或在文档中说明。

## 不是 StatsPAI 的问题（记录备查）

- **Stata `ivregress` 丢掉了可识别模型里的排除工具变量。** 数据中 `exp76 = age76 − ed76 − 6` 恰好成立，
  书中表 5.3 把 `ed76`、`exp76`、`exp76sq` 都当内生变量，以 `age76`、`age76sq`、`nearc4` 为工具。Stata 把
  内生变量与工具变量放在一起检查共线性，提示 "age76 omitted because of collinearity" 并报 "equation not
  identified"。模型其实是可识别的；加 `perfect` 选项后 Stata 与 `sp.ivreg` 一致（`ex5_3`）。StatsPAI 无需改动。
- **Stata `arch` 的 EGARCH 在 `nrtolerance(1e-7)` 下一直 "backed up"。** 只能在 `nrtolerance(1e-5)` 停下；
  `sp.garch(model="egarch")` 的对数似然 −2065.1259299 比 Stata 的 −2065.1259306 还高 7e-7，估计值相差 5e-4（`ex8_7_egarch`，⚠️）。
- **Negash 的 Stata 日志（第 5 章）把经验当外生变量**（`ivreg lwage76 (ed76 = age76 age76sq nearc4) exp76 ...`）。
  由于上面的恒等式，`ed76` 被工具变量完全线性表示，这个 2SLS 就等于 OLS。本书两种都算了（`ex5_3` 是书中的设定，
  `ex5_3_ed` 是日志里的设定），StatsPAI 都与 Stata 一致。
- **Negash 的 R 代码（第 10 章）随机效应用了 `effect = "twoway"`**，而书的表 10.2 与 Stata `xtreg, re` 是单向的；本书比较单向模型。
- **`money.dta` 的变量名错位。** 文件中列名为 `quarter m infl cpr y tbr`，但数值依次是季度、通胀率、log 实际 M1、
  log 实际 GDP、商业票据利率、国库券利率（R 代码也是这样改名的）。脚本和 do-file 都按内容改了名。
- **Stata `dfuller` 的统计量存在 `r(Zt)`**（不是 `r(Z_t)`），写 do-file 时注意。
