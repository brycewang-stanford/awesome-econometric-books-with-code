# StatsPAI 问题汇总 — Ruppert & Matteson《Statistics and Data Analysis for Financial Engineering, with R Examples》（第 2 版，2015）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`（主分支 `da3360381`）：其中没有关于 `sp.garch`、
  `sp.nls`、`sp.factor`、`sp.swilk`、`sp.arima` 的条目，下面各条都未被修复。
- 范围：作者 R 脚本中能由 StatsPAI 与 Stata 同时计算的部分（第 2、4、7、9–19 章）。脚本在
  [`books/ruppert-matteson-sdafe/`](../books/ruppert-matteson-sdafe/)，逐例报告见
  [`parity/PARITY.md`](../books/ruppert-matteson-sdafe/parity/PARITY.md)（106 ✅ · 4 ⚠️ · 12 ❌）。
- 复现数据：`frame(...)` 来自 `books/ruppert-matteson-sdafe/sd_data.py`（从 Wayback 存档下载作者的
  `datasets.zip` 并校验 SHA-256，解压到 `~/.cache/sdafe-data`）。下面的代码都在该目录下运行。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch(vce="oim")` 在均值方程有 AR 项或误差为 t 分布时，ω、α、β 的标准误偏小 10–40%（估计值和对数似然与 Stata 一致；独立写出的数值 Hessian 与 Stata 一致） | 算错的标准误 | 14, 19 |
| A2 | `sp.garch` 强制 `alpha + beta < 1`：Stata 的最大值在 α+β > 1 时，StatsPAI 停在边界 α+β = 1 上，α、β 的标准误为 1e-12，无任何警告（与 Tsay 报告 A2 同一问题，本书又出现 2 例） | 算错的数值 / 未说明的约束 | 14 |
| A3 | `sp.nls` 在参数尺度相差很大时提前停止：STRIPS 三次远期利率曲线残差平方和 0.536763，Stata `nl` 0.532142；调小 `tol` 无效 | 优化未收敛（静默） | 11 |
| A4 | `sp.factor(method="ml")` 停在较差的局部极大值（差异函数 F = 0.01211），同样下界 0.005 下存在 F = 0.008365 的更优解 | 优化未收敛到全局最优（静默） | 18 |
| B1 | `sp.swilk` 的文档说与 Stata `swilk` 一致到 1e-8，但 n ≈ 2000 时 W 与 Stata 相差 3e-5（与 R `shapiro.test` 完全一致） | 文档与实际不符 | 4 |
| B2 | `sp.arima` 有差分时 `result.n` 是差分前的观测数（Tsay 报告 B2 同一问题），本书 4 例 | 约定差异，未说明 | 12, 13 |
| C1 | 没有单变量分布的极大似然拟合：t、偏 t（`fitdistr(x, "t")`、`fGarch::sstdFit`）、GED，以及据此计算的参数 VaR / ES | 缺功能 | 5, 6, 19 |
| C2 | `sp.nls` 没有 `weights=`（R `nls(..., weights=)`、Stata `nl [aw=]`） | 缺功能 | 11 |
| C3 | `sp.nls` 的公式不认 `**`（只认 `^`），而 StatsPAI 其他公式接口和 Python 习惯都用 `**` | 不便 | 11 |
| C4 | 没有 `quantile`（R 第 7 种定义）/ 非参数 VaR、ES 的现成函数 | 不便 | 19 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 10 条逐条处理完毕：8 条已修，1 条不改，1 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_garch.py`、`tests/test_book_dec05_mlsel.py`、`tests/test_book_dec05_stats.py` 和 `tests/test_book_dec05_arima.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ⚠️ correctness fix。`sp.garch` 的数值差分步长按参数尺度设定，不再有固定的 1e-2 下限。bmw AR(1) 的 ω / α / β 标准误 1.42654e-6 / .0113099 / .0157327，与 Stata `arch, vce(oim)` 一致 |
| A2 | 已修 | ⚠️ 数值变化。估计贴近平稳性边界时在边界上求约束最优，发 `RuntimeWarning` 并写入 `result.diagnostics`，标准误按约束模型计算，与 Stata `arch, constraints()` 一致（petro AR(3) 对数似然 −1263.0712，α 的 SE .014995）。平稳性约束本身保留 |
| A3 | 此前已修 | `sp.nls` 在尺度很差的回归元上已能到达最优，残差平方和 0.5321424，与 Stata `nl` 一致 |
| A4 | 已修 | `sp.factor(method="ml")` 新增可选的 `n_starts=` / `seed=`，`n_starts=20` 时差异函数 0.00836531052，与 R `factanal(nstart=20)` 一致。默认仍是单起点（与 R 默认相同），遇到 Heywood 情形会发 `ConvergenceWarning` 并提示 `n_starts` |
| B1 | 不改 | docstring 里“与 Stata 一致到 1e-8”的说法已改正。新增 `ties="average"`，复现 Stata 默认 `swilk` 的结果（有结点的数据上 W .974893673700027）；默认 `"order"` 不变，等于 Stata `noties` 和 R。默认保持 `"order"`（与 R `shapiro.test` 和 Stata `noties` 一致），Stata 默认口径用 `ties="average"` |
| B2 | 已修 | `result.n` 不变，新增 `n_used`（差分后的观测数，对应 Stata `e(N)`），`summary()` 同时显示两者。AIC / BIC 本来就用 `n_used` |
| C1 | 已修 | 新增 `sp.fit_distribution(x, dist=...)`，用 ML 拟合 normal、t、std、sstd、ged、sged，给出参数、SE、对数似然、AIC / BIC 和参数 VaR / ES。密度与分位数等于 fGarch 的 `dsstd`、`dsged`、`qsstd`、`qsged`（1e-12）；估计值与推到紧最优点的 R 结果差 2e-6 以内（sstd ll 1495.79496309）；t 的 SE 与 `numDeriv::hessian` 一致到 1e-6。R 自己的 `MASS::fitdistr`、`sstdFit`、`sgedFit` 停得早，所以参照是同一组 R 密度推到最优的结果 |
| C2 | 已修 | `sp.nls` 新增 `weights=` 和 `weights_as=`，估计与 R `nls(weights=)` 一致到 1e-7，e(rss) 和 e(r2) 与 Stata `nl [aw=]` 一致到 1e-9 |
| C3 | 已修 | `sp.nls` 的公式把 `**` 读作乘方。连乘方（`a**b**c`）和在同一公式中混用 `**` 与 `^` 会报错 |
| C4 | 已修 | 新增 `sp.sample_quantile(x, probs, type=7)`，给出 R 的 9 种分位数定义，p = .05 时全部与 R 一致；type 2 即 Stata `_pctile`，type 6 即 `_pctile, altdef` / `centile`。`sp.value_at_risk(method="historical")` 的 ES 按 Ruppert 和 Tsay 的规则取严格越过分位数的观测均值，25 个观测时为 −.02738924。正态 VaR −.0199954377145515 等于 Stata `r(mean)+r(sd)*invnormal(.05)` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.garch` 有 AR 项或 t 误差时观测信息矩阵标准误偏小。** 书中第 14 章 BMW 日收益的
   AR(1)-GARCH(1,1)：
   ```python
   import numpy as np, statspai as sp
   from sd_data import frame
   y = frame("bmw").bmw.to_numpy(float)
   r = sp.garch(y, ar=1)          # vce="oim" 是默认
   r.log_likelihood                # 17751.941369
   r.std_errors                    # omega 1.2425e-06, alpha[1] 0.010479, beta[1] 0.013955
   ```
   Stata：
   ```stata
   arch bmw, ar(1) arch(1) garch(1) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ///
       ltolerance(1e-14) iterate(100) vce(oim)
   * Log likelihood = 17751.94；se: omega 1.4266e-06, alpha 0.011310, beta 0.015733
   ```
   估计值相同（相对差 2e-5 以内），对数似然相同，标准误不同。为判定哪边对，在 Python 里独立写出同一似然
   （Stata 的预样本约定：ε₀² = σ₀² = 残差平方均值），用中心差分求 Hessian：
   ```python
   def ll(th):
       mu, phi, om, a, b = th
       z = y - mu; e = z.copy(); e[1:] = z[1:] - phi * z[:-1]
       s0 = np.mean(e**2); h = np.empty(len(y)); h[0] = om + (a + b) * s0
       for t in range(1, len(y)): h[t] = om + a * e[t-1]**2 + b * h[t-1]
       return -0.5 * np.sum(np.log(2*np.pi*h) + e**2 / h)
   # 在 sp.garch 的估计值处 ll = 17751.941369（与 r.log_likelihood 相同）
   # 中心差分 Hessian 的逆：se = mu 1.7517e-04, ar 1.4318e-02, omega 1.4265e-06,
   #                        alpha 1.1310e-02, beta 1.5733e-02  —— 与 Stata 一致到 1e-4
   ```
   无 AR 项的 t 分布 GARCH(1,1)（第 19 章，S&P 500 最后 1000 个日收益）同样如此：
   `sp.garch(r, dist="t")` 的 se(ω, α, β) = 5.888e-07, 0.010510, 0.011577；Stata `arch r500,
   arch(1) garch(1) distribution(t)` 为 1.0207e-06, 0.011957, 0.016949；独立数值 Hessian 为
   1.0206e-06, 0.011956, 0.016948。而无 AR 项、正态误差时（BMW GARCH(1,1)、GPRO GARCH-M）
   `sp.garch` 与 Stata 一致到 1e-5，Becketti 一书用 `vce="opg"` 的 AR-GARCH 也一致。
   **疑似原因：** OIM 的 Hessian 在 AR 项或 t 分布的分支里不是完整似然的二阶导——例如把均值参数
   与方差参数之间的交叉项、或自由度 ν 与方差参数之间的交叉项当作 0（分块对角），或对预样本方差
   s0 = mean(e²) 随 AR 参数的变化求导时漏项。标准误偏小会让 t 统计量偏大（本书 SP500 的 β：
   t = 81 vs 55）。涉及 `ex14_1_bmw_norm`、`ex14_1_bmw_t`、`ex14_5_sp500`、`ex19_2_garch_t`。

2. **A2 `alpha + beta < 1` 约束导致停在边界。** 第 14 章 T-bill 利率（TbGdpPi 的 `r`）的
   AR(1)-GARCH(1,1) 与 log 利率差分的 AR(1)-GARCH(1,1)-t：
   ```python
   tb = frame("TbGdpPi").r.to_numpy(float)
   g = sp.garch(tb, ar=1)
   g.log_likelihood   # -224.857；alpha 0.4823, beta 0.5177（和 = 1），se(alpha) 3.1e-12
   r = np.log(frame("Irates").r2.to_numpy(float))
   g2 = sp.garch(np.diff(r), ar=1, dist="t")
   g2.log_likelihood  # 630.599；alpha 0.2521, beta 0.7479（和 = 1），se 1.6e-12
   ```
   Stata 的最大值：T-bill 对数似然 −219.846（α 0.643, β 0.602, ω = −8.2e-5 < 0），利率差分 630.916
   （α 0.324, β 0.740）。rugarch（书中所用）同样施加平稳约束，所以“停在边界”本身可以接受，但
   StatsPAI 应 **发出警告** 并且不应报告 1e-12 的标准误（边界上 OIM 不成立，应报缺失或给出提示）。
   与 Tsay 报告 A2 是同一问题。

3. **A3 `sp.nls` 在参数尺度悬殊时提前停止。** 第 11 章 STRIPS 价格的远期利率曲线：
   ```python
   st = frame("strips_dec95").sort_values("T").reset_index(drop=True)
   st["T2"], st["T3"], st["T4"] = st["T"]**2, st["T"]**3, st["T"]**4
   f = "price ~ 100*exp(-{beta0}*T - {beta1}*T2/2 - {beta2}*T3/3 - {beta3}*T4/4)"
   r = sp.nls(f, st, start={"beta0": .03, "beta1": 0, "beta2": 0, "beta3": 0})
   r.params; r.data_info["rss"]
   # beta0 0.050548, beta1 8.497e-04, beta2 8.791e-05, beta3 -4.472e-06；RSS 0.5367631
   sp.nls(f, st, start=..., tol=1e-14, maxiter=100000)   # 结果不变
   ```
   Stata：`nl (price = 100*exp(-{beta0=.03}*T - {beta1=0}*T2/2 - {beta2=0}*T3/3 - {beta3=0}*T4/4)),
   eps(1e-12)` 得 beta0 0.050447, beta1 9.005e-04, beta2 8.261e-05, beta3 −4.327e-06，RSS 0.5321424
   （在 Python 里代入验算 RSS 相同）。从 Stata 的解出发，`sp.nls` 停在原处，所以是收敛判据问题，
   不是函数写错。二次曲线（RSS 4.66855883 vs 4.66855761）和样条（0.50273630170 vs 0.50273629963）
   也都停得略早。**疑似原因：** `scipy.optimize.least_squares(method="lm")` 未设 `x_scale="jac"`，
   参数尺度从 1e-2 到 1e-6，相对的 `xtol`/`ftol` 在 β₃ 方向几乎不起作用；建议默认 `x_scale="jac"`，
   或在收敛后检查梯度并在未达最优时警告。

4. **A4 `sp.factor(method="ml")` 停在较差的局部极大值。** 第 18 章 8 只股票基金的四因子 ML 因子
   分析（书中 `factanal(equityFunds[,2:9], 4)`）：
   ```python
   eq = frame("equityFunds").iloc[:, 1:9]
   fa = sp.factor(eq, method="ml", n_factors=4)
   fa.uniqueness   # EASTEU .735 LATAM .368 CHINA .683 INDIA .015 ENERGY .005 MINING .129 GOLD .005 WATER .778
   ```
   以 ML 差异函数 F(Ψ) = Σ_{j>4}(λ_j − ln λ_j − 1)（λ 为 Ψ^{-1/2} R Ψ^{-1/2} 的特征值）衡量：StatsPAI 的
   解 F = 0.012108；在同样的下界 0.005 下用 L-BFGS-B 从别处出发可得 F = 0.008365（GOLD、WATER 在
   0.005，INDIA .138，ENERGY .696，MINING .132）。Stata `factor ..., ml factors(4) protect(50)` 找到
   的正是这个更优解（无下界，GOLD 7e-7、WATER 5e-6，F = 0.008306）；Stata 默认（不加 `protect`）
   也停在另一个较差的点。**建议：** 像 Stata 的 `protect()` 那样提供多起点，或至少在出现 Heywood
   情形（唯一性方差到达下界）时提示可能存在多个局部极大值。

## B. 约定差异 / 文档

1. **B1 `sp.swilk` 与 Stata 的一致性。** CHANGELOG 写着与 Stata 18 `swilk` 一致到 1e-8（p 值 1e-5），
   但 EuStockMarkets 对数收益（n = 1859）DAX 的 W：StatsPAI 0.9538359，Stata 0.9538665；Ford 日收益
   （n = 2000）W 0.9638771 vs 0.9640625，p 5.99e-22 vs 6.80e-22。StatsPAI 与 R `shapiro.test`
   （Royston 1995，即 scipy）完全一致——这正是书中的数字，所以结果本身没问题；只是文档的说法在
   大样本下不成立，建议改为“与 R/scipy 一致；Stata 的系数近似不同，大样本时 W 在第 5 位有差异”。
2. **B2 `sp.arima` 的 `n`。** 有差分时报告差分前的观测数（Capm `rf` 的 ARIMA(2,1,0)：516 vs Stata
   515；Mishkin ARIMA(1,1,1)：491 vs 490；Hstarts 季节 ARIMA：168 vs 163）。估计与标准误一致。
   与 Tsay 报告 B2 相同。

## C. 缺功能 / 不便

1. **C1 没有单变量分布的 ML 拟合。** 第 5、6 章的核心是 `fitdistr(x, "t")`、`stdFit`、`sstdFit`、
   GED 拟合及其 bootstrap；第 19 章的参数 VaR/ES 也需要 t 拟合。StatsPAI 没有对应函数（Stata 也没有
   内置命令，因此这些例子未纳入对照）。
2. **C2 `sp.nls` 没有 `weights=`。** 书中 CKLS 利率模型的加权 NLS（`weights = 1/fitted(...)`）只能
   把模型两边乘以 √w 来做。
3. **C3 `sp.nls` 公式只认 `^`。** `"{A}*lag_r1**{B}"` 报 `unexpected '*'`；错误信息有提示，但与
   Python 习惯不一致。
4. **C4 没有分位数 / 非参数 VaR、ES 的函数。** 书中 `quantile(x, .05)`（R 第 7 种定义）与
   `-20000 * mean(x[x < q])` 只能用 NumPy 写。

## 不是 StatsPAI 的问题

- **Stata `arima` 的季节模型收敛到不可逆 MA。** Hstarts 的 ARIMA(1,1,1)×(0,1,1)₄，Stata 从默认初值
  收敛到 θ = −1.123、Θ = −1.217（等价的不可逆表示，σ 相应缩小）；R 和 StatsPAI 给出可逆解
  θ = −0.890、Θ = −0.822。do 文件以 `from(.5 -.5 -.5 .2, copy)` 从可逆区域出发，结果一致。
- **Stata `swilk`** 的 W 与 R 不同（见 B1）。
- **R `sandwich::NeweyWest`** 默认无 n/(n−k) 小样本因子，Stata `newey` 有；StatsPAI 两者皆可
  （`hac_small`），对照用 `hac_small=True`。
- **R `ar()`** 用 Yule–Walker 估 VAR，StatsPAI 与 Stata 用 OLS，书中 VAR(1) 系数因此与本仓库略有不同。
- **rugarch 的预样本方差** 取残差平方均值，StatsPAI（`presample="stata"`）与 Stata 取样本方差，
  书中 GARCH 估计值在后几位与本仓库不同。
- **数据**：`WeekIntAllData.txt`、`MCD_PriceDaily.csv`、`FourStocks_Daily2013.csv`、`MacroVars.csv`
  不在作者的数据包中；第 10 章改用 `WeekInt.txt`。
