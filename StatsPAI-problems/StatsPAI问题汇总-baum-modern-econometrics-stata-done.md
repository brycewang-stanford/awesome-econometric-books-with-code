# StatsPAI 问题汇总 — Baum《An Introduction to Modern Econometrics Using Stata》第 2 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面（那里只有常数项改名为
  `Intercept`、`sp.panel` 改用 patsy 标签等，脚本已兼容两种名字）。
- 范围：作者 do 文件覆盖的第 2–10 章和附录 A、B。脚本在
  [`books/baum-modern-econometrics-stata/`](../books/baum-modern-econometrics-stata/)，逐例报告见
  [`parity/PARITY.md`](../books/baum-modern-econometrics-stata/parity/PARITY.md)。
- 复现数据：`read(...)` / `webuse(...)` 来自 `books/baum-modern-econometrics-stata/bm_data.py`
  （下载 Stata Press 的 imeus2 数据和 Stata 自带的示例数据）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.regress` 对完全共线的设计矩阵（和为 1 的 B 样条基 + 常数）不剔除也不警告，系数约 4e11 | 算错的数值 | 7 |
| A2 | `sp.xtabond(method="system", time_dummies=True)` 漏掉水平方程第一期的年份虚拟变量 | 算错的数值 | 9 |
| A3 | `sp.tobit` 的 `model_info["log_likelihood"]` 错误（−30282.9，应为 −3349.97） | 算错的数值 | 10 |
| A4 | `sp.sureg` 的 Breusch–Pagan 独立性检验用 SUR 残差而不是 OLS 残差（25.65，Stata 12.06） | 算错的数值 | 9 |
| B1 | `sp.regress` 静默丢掉 object 类型的解释变量列 | 静默行为 | 4 |
| B2 | `sp.panel(method="be")` 的 `nobs` 是面板个数（48），Stata 的 `e(N)` 是观测数（336） | 静默行为 | 9 |
| B3 | `sp.xtsum` 的变量表里含面板变量本身时报 `TypeError` | 报错 | 9 |
| C1 | `sp.margins` 没有弹性（`eyex` / `eydx` / `dyex`） | 缺功能 | 4, 7, 10 |
| C2 | `sp.margins` 没有 `vce(unconditional)` | 缺功能 | 10 |
| C3 | `sp.iv` 缺 HAC 核权重 `bw()`、稳健 2SLS 后的 Hansen J、C 统计量 `orthog()`、Pagan–Hall、Cumby–Huizinga、冗余检验 | 缺功能 | 8 |
| C4 | `sp.sureg` 没有约束、跨方程检验和联合协方差矩阵 | 缺功能 | 9 |
| C5 | `sp.panel(method="fe")` 不给 `sigma_u`、`sigma_e`、`rho`，`fixef()` 也不能用 | 缺功能 | 9 |
| C6 | `sp.glm` 的 `cbind()` 结果不能与 `weights=`（频数权重）同时使用 | 不便 | 10 |
| C7 | `sp.fracreg` 只接受列名列表，不接受公式，`sp.margins` 因而看不到平方项和因子变量 | 不便 | 10 |
| C8 | 没有 `nnest`、`levpredict`、样条基（`makespline`）、~~`estat sbknown`~~（撤销：已知断点检验 `sp.chow_test(..., break_point=)` 在 1.47.0 已有）、`cfregress`；`sp.cnsreg` 存在但不在 `dir(sp)` 里 | 缺功能 | 4, 5, 7, 8 |
| C9 | `sp.test` 与 `sp.estat` 的自由度键名不一致（`df` 元组 vs `df1`/`df2`） | 不便 | 4, 5 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 16 条逐条处理完毕：14 条已修，1 条不改（2026-12-08 决定），1 条此前已修；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ols.py`、`tests/test_book_dec05_panel.py`、`tests/test_book_dec05_systems.py`、`tests/test_book_dec05_formula.py`、`tests/test_book_dec05_postest.py`、`tests/test_book_dec05_count.py` 和 `tests/test_book_dec05_stats.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.regress` 在条件数检查不过时按公式顺序找出全部线性相依列并剔除。B 样条设计剔除 `b7`，R² 0.359224034592276，与 Stata 相同；剔除的是相依集里书写靠后的那一列，Stata 剔除 `b3`，拟合值相同 |
| A2 | 已修 | `sp.xtabond(method="system", time_dummies=True)` 保留水平方程第一期的虚拟变量。L.fatal 0.5858824（se 0.0788272），与 xtabond2 一致。`sp.xtdpdsys` 仍按 Stata `xtdpd` 的口径，数字不变 |
| A3 | 此前已修 | `sp.tobit` 的 `model_info["log_likelihood"]` 现为 −3349.96849，与 Stata `e(ll)` 一致 |
| A4 | 已修 | ⚠️ correctness fix。`sp.sureg` 的 Breusch–Pagan 统计量改用加权所用的残差相关（两步法为逐方程 OLS 残差）。klem 数据上 25.6469 变为 12.0566，与 Stata `sureg, corr` 一致 |
| B1 | 已修 | 展开后没有列的项（单一水平的文本列、常数的 `C(t)`）发 `AssumptionWarning` 并点名，拟合照常。没调用的方法等非数据对象放进公式时直接报错 |
| B2 | 不改（2026-12-08 决定） | `sp.panel(method="be")` 已有 `model_info["n_rows"]` 和 `model_info["n_groups"]`。`nobs` 仍是组数，这是模块文档里的既定设计。是否改成 Stata `e(N)` 的口径，需要负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| B3 | 已修 | `sp.xtsum` 的变量表含面板变量时不再报错，`id` 的 sd_b 8.80340843、sd_w 0，与 Stata 一致 |
| C1 | 已修 | `sp.margins` 新增 `slope="eyex"` / `"eydx"` / `"dyex"`，ame 与 mem 都支持。logit 后 eyex ame 0.6328862988（se 0.1257822548），与 Stata 一致 |
| C2 | 已修 | `sp.margins` 新增 `vce="unconditional"`。logit、probit、poisson（robust 或聚类）和 regress robust 之后与 Stata 18 `margins, vce(unconditional)` 一致到约 1e-10，nbreg 约 1e-6（ML 停止规则）。非稳健的拟合会报错，与 Stata 的 r(322) 一致 |
| C3 | 已修 | `sp.iv(method="gmm")` 新增 `wmatrix="hac"`、`hac_lags=`、`hac_kernel=`，与 Stata `ivregress gmm, wmatrix(hac ...)` 一致到 1e-15。C 统计量 `sp.c_statistic`（`orthog()`）、冗余检验 `sp.iv_redundancy`（`redundant()`）、Pagan–Hall `sp.pagan_hall`（`ivhettest, all`）和 Cumby–Huizinga `sp.cumby_huizinga`（`actest`）均已新增，在 iid / robust / cluster 和两个内生变量下与 Stata 18 ivreg2 4.1.12、ivhettest 1.2.1、actest 2.0.16 一致到 1.4e-13。Cumby–Huizinga 默认按论文用 2SLS 矩阵加权，`d_weight="efficient"` 复现 actest |
| C4 | 已修 | `sp.sureg` 新增 `constraints=`（如 `"[y1]x1 = [y2]x1"`），`sp.test` / `sp.lincom` 接受 `[eq]var` 写法，联合协方差矩阵与 Stata `e(V)` 一致。`sureg, c(1 2)` 和 `c(1 2 3) dfk small` 与 Stata 一致到约 1e-10，跨方程检验 chi2(2) 10.8473617219043。另外，sureg 和 three_sls 之后不加 `small=True` 的 `sp.test` / `sp.lincom` 改用 z / chi2，与 Stata 相同（p 从 0.004789 变为 0.004411），系数和 SE 不变 |
| C5 | 已修 | 新增 `fixef(type="level"|"dmean")`，`"dmean"` 与 Stata `predict u` 一致。`sigma_u`、`sigma_e`、`rho` 原来就有 |
| C6 | 已修 | `sp.glm` 的 `cbind()` 结果可与 `weights=`（频数权重）同用，b −0.05164651（se 0.06390351），与 Stata `glm [fw=]` 一致 |
| C7 | 已修 | `sp.fracreg` 新增 `formula=`，`sp.margins` 能重建平方项与因子。`margins, dydx(x)` 0.0903882447（se 0.0052333），与 Stata 一致 |
| C8 | 已修 | 新增 `sp.nnest`（与 Stata `nnest` 及 R `lmtest::jtest` / `coxtest` 一致）、`sp.levpredict`（normal 与 duan，对 Stata `levpredict`）、`sp.mkspline` 和 `sp.cfregress`。`cfregress` 是 Stata 19 命令，手头没有 Stata 19，只与 Stata 18 `gmm` 在同一组矩条件上对过，到 1e-10。`statspai/__init__.py` 新增模块级 `__dir__`，`sp.cnsreg` 等懒加载函数在首次调用前就出现在 `dir(sp)` 和 Tab 补全里 |
| C9 | 已修 | `sp.test` 在原有 `df` 元组之外新增 `df1` / `df2` 键；`sp.estat` 的平行趋势、过度识别和第一阶段结果也补上了 `df1` / `df2`（卡方检验时 `df2` 为 None）。旧键保留 |
| D | 无需改动 | 用户命令、不可识别模型、Stata 排序和 Stata 19 命令的问题，与 StatsPAI 无关 |

## A. 算错的数值

1. **A1 完全共线时不剔除列。** Stata：`makespline bspline ...` 后 `regress y _bsp*`，
   Stata 报告 `note: _bsp_1_7 omitted because of collinearity` 并给出 6 个系数。
   ```python
   import numpy as np, pandas as pd, statspai as sp
   from scipy.interpolate import BSpline
   rng = np.random.default_rng(0); n = 200
   x = rng.uniform(0, 10, n); y = np.sin(x) + rng.normal(size=n)
   t = np.r_[[x.min()] * 4, [2.5, 5, 7.5], [x.max()] * 4]
   B = BSpline.design_matrix(x, t, 3).toarray()          # 7 列，每行之和为 1
   d = pd.DataFrame(B, columns=[f"b{j}" for j in range(1, 8)]); d["y"] = y
   sp.regress("y ~ " + " + ".join(d.columns[:7]), data=d).params
   # Intercept 3.6e14, b1..b7 约 -3.6e14，标准误 3.3e14；没有任何警告
   ```
   书中的数据（第 7 章 `ex7_32`，`nlsw88` 的 `ttl_exp` 样条）给出系数约 4.1e11、条件数约 1e16。
   推测：秩检查的容差过松（或只在 `X'X` 求逆失败时才剔除），常数与 7 列之和完全相同却没被发现。
   应当像 Stata 一样按顺序剔除最后一个共线列并提示。

2. **A2 系统 GMM 的时间虚拟变量少一个。** Stata：
   `xtabond2 fatal L.fatal spircons i.year, gmm(L.fatal) iv(spircons i.year, equation(level)) twostep robust`。
   ```python
   t = read("traffic")        # 48 州 × 1982–1988
   sp.xtabond(t, "fatal", x=["spircons"], id="state", time="year", lags=1, twostep=True,
              robust=True, method="system", iv_equation="level", time_dummies=True).detail
   # L1.fatal 0.6217 (se 0.0801)，只有 _T1984–_T1987 和 _cons
   for y in range(1982, 1989): t[f"y{y}"] = (t.year == y).astype(float)
   sp.xtabond(t, "fatal", x=["spircons", "y1983", "y1985", "y1986", "y1987", "y1988"], id="state",
              time="year", lags=1, twostep=True, robust=True, method="system", iv_equation="level").detail
   # L1.fatal 0.585882 (se 0.078827)，Hansen 16.1836，与 Stata 逐位相同
   ```
   Stata 0.5858824（se 0.0788272）。水平方程的样本是 1983–1988 六期，需要 5 个虚拟变量加常数；
   StatsPAI 按差分方程的样本（1984–1988）决定保留哪些期，丢掉了 1983，又因有常数再丢一个，
   结果只剩 4 个。推测：`time_dummies` 的"被滞后去掉的期"在 system 下也按差分方程计算。
   差分 GMM 下没有这个问题（只是基期选法不同，`L.fatal` 和 `spircons` 与 Stata 相同）。

3. **A3 `sp.tobit` 的对数似然值错误。** Stata：`tobit lwf age married children education, ll(0) vce(robust)`，
   `e(ll)` = −3349.9685。
   ```python
   w = read("womenwk"); TX = ["age", "married", "children", "education"]
   tb = sp.tobit(w, y="lwf", x=TX, ll=0, vce="robust")
   tb.model_info["log_likelihood"]                     # -30282.88
   # 在它自己的估计值上按 tobit 密度计算：
   X = np.column_stack([w[TX], np.ones(len(w))]); b = tb.params[TX + ["const"]].to_numpy()
   s = tb.model_info["sigma"]; xb = X @ b; yl = w.lwf.to_numpy()
   np.where(yl <= 0, stats.norm.logcdf(-xb / s), stats.norm.logpdf((yl - xb) / s) - np.log(s)).sum()
   # -3349.9685，与 Stata 相同
   ```
   系数、sigma 和标准误都正确；不加 `vce="robust"` 时同样是 −30282.88。推测：报告用的对数似然
   不是最优化的目标函数（可能是某种重新缩放后的值，或未截取部分用了未标准化的残差）。
   依赖它的 LR 检验、AIC/BIC 都会错。

4. **A4 `sp.sureg` 的 Breusch–Pagan 统计量。** Stata：`sureg (pi32d L.pi32d pk32d pl32d pe32d pm32d) ... (pi35d ...), corr`，
   χ²(6) = 12.0566。
   ```python
   k = read("4klem_wide_defl").sort_values("year")
   eqs = {f"pi{i}d": (f"pi{i}d", [f"L_pi{i}d", f"pk{i}d", f"pl{i}d", f"pe{i}d", f"pm{i}d"]) for i in range(32, 36)}
   for i in range(32, 36): k[f"L_pi{i}d"] = k[f"pi{i}d"].shift(1)
   s = sp.sureg(eqs, k.dropna(subset=["L_pi32d"]))
   s.breusch_pagan            # chi2 25.6469
   ```
   用逐方程 OLS 残差的相关系数计算 `n Σ r_ij²` 得 12.0566（= Stata）；用 SUR 残差得 25.6469
   （= StatsPAI）。Breusch–Pagan (1980) 的 LM 检验是在原假设（Σ 为对角阵）下构造的，用的是 OLS
   残差；Stata 的 `e(Sigma)` 也正是 OLS 残差的协方差（StatsPAI 的 `s.sigma` 与之一致）。系数和
   标准误都正确。

## B. 静默行为与报错

1. **B1 object 列被静默丢掉。**
   ```python
   m = sp.regress("y ~ x", data=d)
   d["yhat"] = m.fitted_values          # 忘了括号：一列 bound method，dtype object
   sp.regress("y ~ x + yhat", data=d).params.index   # ['Intercept', 'x']，没有警告
   ```
   因变量会被校验，解释变量不会。用户以为 `yhat` 在模型里（例如做 RESET 或 Hausman 型的辅助
   回归），实际上它不在。应当报错（列不能转成数值）。

2. **B2 组间估计量的 `nobs`。** `sp.panel(t, "fatal ~ beertax + spircons + unrate + perincK",
   entity="state", time="year", method="be").nobs` 为 48；Stata `xtreg, be` 的 `e(N)` = 336、
   `e(N_g)` = 48。系数和标准误与 Stata 相同（差 1e-14）。建议 `nobs` 报观测数、另给组数，与
   `fe`/`re` 保持一致。

3. **B3 `sp.xtsum` 不能包含面板变量。** Stata 的 `xtsum fatal ... state year` 合法（`state` 的
   within 标准差为 0）。
   ```python
   sp.xtsum(t, ["fatal", "state"], id="state")
   # TypeError: factorize requires a Series ... got DataFrame
   ```
   推测：`frame = data[variables + [id]]` 造成重复列，`frame[id]` 变成 DataFrame。

## C. 缺功能与不便

1. **C1 弹性。** `margins, eyex(x)` / `eydx(x)` / `dyex(x)`（第 4、7 章的线性模型，第 10 章 `fracreg`
   后的 `dyex(ltotemp)`）。脚本用 `bmfit.avg_elasticity`（中心差分 + delta 方法）得到与 Stata 相同
   的结果。建议 `sp.margins(..., method="eyex")` 之类。
2. **C2 `vce(unconditional)`。** 第 10 章 `poisson`、`nbreg`、`tobit` 后的 `margins, dydx(*)
   vce(unconditional)`。`sp.margins` 只有 delta 方法（例如 Poisson：0.0538336 vs 无条件 0.0538642）。
   脚本 `bm_margins.unconditional` 由对数似然线性化得到与 Stata 相同的数。
3. **C3 IV 诊断。** `ivreg2 ..., bw(3)`（HAC 权重矩阵）、稳健 2SLS 后的 Hansen J、`orthog()`
   （C 统计量）、`ivhettest`（Pagan–Hall）、`actest`（Cumby–Huizinga）、`redundant()`。脚本
   `bm_iv.py` 用 NumPy 实现了前四项，均与 Stata 相同；后两项未做。
4. **C4 SUR。** `test ([pi32d]pe32d = [pi33d]pe33d) ...` 和 `sureg ..., c(1 2 3)` 需要联合协方差
   矩阵和约束。脚本按 GLS 正规方程手写（受约束时第一步 OLS 也施加约束，与 Stata 一致：
   约束后的 `pe` = −0.0517096，se 0.0076442）。
5. **C5 固定效应的辅助量。** `xtreg, fe` 报告的 `sigma_u`（1.11819）、`sigma_e`、`rho`
   在 `sp.panel(method="fe")` 里没有；`fixef()` 报 `MethodIncompatibility`（只支持 `sp.feols`）。
   `method="re"` 的 `model_info` 有 `sigma_u`/`sigma_e`/`theta`，建议 FE 也给。
6. **C6** `sp.glm("cbind(Harris, Fail) ~ ...", family="binomial", weights="EV")` 报错
   "weights= cannot be combined with it"。Stata `glm Harris ... [fw=EV], family(binomial Total)`
   合法。改用份额加权重 `Total × EV` 可得到相同结果，但不直观。
7. **C7** `sp.fracreg(data, y, x=[...])` 没有公式接口：平方项只能另建一列，`i.sole` 只能当连续变量，
   之后 `sp.margins` 的 `sole` 效应是导数（0.015795）而不是离散变化（Stata 0.015649）。脚本改用
   `sp.glm(family="binomial", link="probit", robust="robust")`（与 `fracreg` 相同的准似然）做 margins。
8. **C8** 其他没有对应函数的命令：`nnest`（非嵌套 J/Cox 检验）、`levpredict`（对数模型的水平预测，
   含 Duan 修正）、`makespline`（B 样条/分段线性基）、~~`estat sbknown`~~（已改用 `sp.chow_test(break_point=[79, 88], time="date")`，Wald χ²=382.5433 与 Stata 完全相同）、
   `cfregress`（控制函数法）。`sp.cnsreg` 可用，但 `dir(sp)` 里看不到（惰性加载），容易以为没有。
9. **C9** `sp.test(...)["df"]` 是元组 `(q, df_r)`，`sp.estat(..., "ovtest")` 用 `df1`/`df2`，
   `sp.estat(..., "hettest")` 用 `df`（整数）。同类结果的键名最好统一。

## D. 不是 StatsPAI 的问题

1. **`ivhettest` 与因子变量（第 8 章 `ex8_10`）。** 模型里有 `i.year` 时，`ivhettest, fitsq` 把
   `e(b)` 中的基期 `66b.year` 也算作一列，系数与变量错位，Pagan–Hall 等统计量错误。用数据中现成的
   `_Iyear_*` 虚拟变量重跑（`ex8_10_dummies`）后与 StatsPAI 和手算完全一致。这是用户编写命令
   `ivhettest` 的问题。
2. **`zinb` 的膨胀方程不可识别（第 10 章 `ex10_28_inflate`）。** `phylim = 1` 的人全部 `er > 0`，
   膨胀方程中 `phylim` 的系数趋于负无穷，Stata 停在 −15.5，StatsPAI 停在 −63，两者都没有意义；
   计数方程一致，`lnalpha` 差 3e-5。
3. **`bysort` 的不稳定排序（第 3 章 `ex3_2b`）。** `bysort family_id: generate partner_id =
   parent_id[1] if _n == 2` 在同一家庭内的顺序没有定义，Stata 与 pandas 保留了不同的父母。
4. **Stata 19 命令。** 书是为 Stata 19 写的：`xtreg, cre`、`xtreg, fe absorb()`、
   `regress, vce(hac bartlett 5)`、`cfregress`、`vce(hc3 clustvar)` 在 Stata 18 中没有，参照
   do 文件用等价写法（Mundlak 回归、虚拟变量、`newey`、两步 OLS），`vce(hc3 clustvar)` 未比对。
