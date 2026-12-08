# StatsPAI 问题汇总 — Daníelsson《Financial Risk Forecasting》（2011）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  另在临时环境中安装了 StatsPAI 主分支（本地 `~/Documents/GitHub/StatsPAI`，`fc0722aeb`）重跑下面的例子。
  已查 `CHANGELOG.md` 的 `[Unreleased]`：与本书有关的只有 `sp.garch(mean=)` 的取值、
  `GARCHResult.value_at_risk(horizon=)`、新增的 `GARCHResult.expected_shortfall()` 和
  `GARCHResult.normality_test()`，以及 GARCH 估计在平稳性边界上时发出警告（见 A1）。
  Tsay 报告的“处理结果”一节说 `sp.hill`、`sp.garch(model="aparch")` 等已加入，但本地主分支
  `fc0722aeb` 的源码里找不到这些函数（`timeseries/garch.py` 的 `model` 仍只有 garch / gjr / egarch），
  可能在尚未合并的分支上。
- 范围：作者第 1–9 章的 R 代码（`chNN.R`）。脚本在
  [`books/danielsson-financial-risk-forecasting/`](../books/danielsson-financial-risk-forecasting/)，逐例报告见
  [`parity/PARITY.md`](../books/danielsson-financial-risk-forecasting/parity/PARITY.md)
  （54 个结果：51 ✅ · 2 ⚠️ · 1 ❌，差异全部来自 B1）。
- 复现数据：`read(...)` 来自 `frf_data.py`（作者网站上的 `index.csv`、`stocks.csv`，模拟价格）；
  第 7 章的随机数由 NumPy 固定种子生成一次，Stata 读同一份数据。
- 本书大部分数字是对收益率的算术（排序、标准差、正态分位数、EWMA 递推、回测统计量）。
  StatsPAI 没有 VaR / ES / 回测函数，这些在脚本里用几行 NumPy 完成，与 Stata/Mata 的同样计算比对。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | 1.47.0：GARCH(1,1) 的最大值在 α + β > 1 处时，`sp.garch` 停在边界 α + β = 1 上，α、β 的标准误为 0、z 为 inf，没有任何警告（主分支已修：发 `RuntimeWarning` 并按约束模型给标准误） | 算错的标准误（静默） | 8 |
| B1 | `sp.garch` 强制 α + β < 1：滚动回测 94 个窗口中有 13 个 Stata 的最大值 α + β 在 1.0002–1.0045 之间，StatsPAI 停在边界上，对数似然低 0.001–0.40，VaR 预测差到 3.2%（主分支仍如此，属设计；本书用的 rugarch 默认也有平稳性约束） | 约定差异 | 8 |
| C1 | `sp.garch` 没有 APARCH（δ 自由估计） | 缺功能 | 2 |
| C2 | 没有多元 GARCH（DCC、GO-GARCH） | 缺功能 | 3 |
| C3 | 没有位置–尺度 t 分布的极大似然拟合（R `QRM::fit.st`），t 分布 VaR 做不了 | 缺功能 | 5 |
| C4 | 没有 VaR / ES 工具：历史模拟 VaR 与 ES、正态和 t 的 ES、移动窗口与 EWMA（RiskMetrics）VaR、组合 VaR、违约率、Kupiec 覆盖检验、Christoffersen 独立性检验、ES 回测 | 缺功能 | 4, 5, 8 |
| C5 | 没有 Hill 尾部指数估计量（极值理论） | 缺功能 | 9 |
| C6 | 没有对一个序列的 Jarque–Bera 正态性检验（`sp.sktest` 是 Stata `sktest` 的 D'Agostino 型检验；主分支只在 GARCH 结果上有 `normality_test()`） | 缺功能 | 1 |
| D1 | `sp.garch` 很慢：1000 个观测的 GARCH(1,1) 每次约 0.35 s（百分比收益率）到 1.3 s（原始收益率）；书中 4676 个窗口的滚动回测要约半小时，脚本只好每 50 个窗口拟合一次 | 不便（性能） | 8 |
| D2 | 1.47.0：`sp.pwcorr(output="numeric")` 不报错，悄悄返回带星号的文本表（`sp.sumstats` 用的就是 `output="numeric"`）；主分支已把 `"numeric"` 当作 `"dataframe"`，其他未知取值报错 | 不便 | 1 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 10 条逐条处理完毕：2 条已修，6 条此前已修，1 条不是问题，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_garch.py` 和 `tests/test_book_dec08_risk_nonparam.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | 主分支在 α + β 停在平稳边界时发 `RuntimeWarning`，按约束模型给出非零标准误（书中窗口 y[2200:3200]·100：omega SE 0.002255，alpha 与 beta 0.009079） |
| B1 | 不是问题 | 默认强制平稳是设计取舍，主分支在边界上会发警告。本轮另加了可选的 `constraints="positive_variance"`，不再限制 α + β，与 Stata 不加约束的 `arch` 口径相同。默认不变 |
| C1 | 此前已修 | 主分支有 `sp.garch(model="aparch")`，δ 自由估计（书中数据 δ 2.1334，SE .1886，llf −6970.0116） |
| C2 | 未做 | 新功能（DCC、GO-GARCH 多元 GARCH），留待后续一轮 |
| C3 | 此前已修 | 主分支有 `sp.fit_distribution(y, dist="t")`（位置–尺度 t 的 ML 拟合）和 `sp.value_at_risk(method="t")` |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.rolling_var`（移动窗口、EWMA 等滚动 VaR / ES）和 `sp.var_backtest`（违约率、Kupiec、Christoffersen 独立性、ES 回测），`sp.value_at_risk` 新增 `es_rule=`、`zero_mean=`、`portfolio_weights=`。书中 Listing 5.3–5.23 和 8.3–8.17 全部与 Stata 一致，例如 HS ES 22.563388103812870，组合 EWMA VaR 11.509521950143723，EWMA 的 Kupiec 统计量 41.62569689139127；对 R `rugarch::VaRTest` 违约数相同，uc / cc 统计量差 ≤ 1e-12。8.15 的 EWMA ES 回测要接上一个循环的状态，需传 `init=`，这一项没有直接对 |
| C5 | 此前已修 | 主分支有 `sp.hill`，`sp.hill(y, 100, tail="lower").alpha` 为 2.6297098 |
| C6 | 此前已修 | 主分支 `sp.jarque_bera(y)` 对一般序列可用，统计量 46251.44 = n(S²/6 + (K−3)²/24) |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | GARCH(p,q) 递推和解析梯度改为 numba 内核，多起点搜索改用解析梯度。1000 个观测的 GARCH(1,1) 从 1.66 s 降到 0.09 s（原始收益率），百分比收益率从 0.50 s 降到 0.04 s；每个进程首次调用约 0.8–1 s 用于加载。9 组数据的估计前后逐位相同，只有两例 GARCH(2,1) / ARCH(2) 变动 ≤ 5e-7（相对） |
| D2 | 此前已修 | 主分支 `sp.pwcorr(output="numeric")` 返回 DataFrame，未知取值报错 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的标准误

1. **A1 边界上的 GARCH 估计：标准误为 0，无警告（1.47.0）。** 第 8 章滚动回测，第 3201 天的估计窗口（收益率乘 100）：
   ```python
   import numpy as np, statspai as sp
   from frf_data import read
   y = np.diff(np.log(read("index")["Index"].to_numpy()))
   g = sp.garch(100 * y[2200:3200], mean=False, vce="oim")
   g.params        # omega 0.006848, alpha[1] 0.063661, beta[1] 0.936339
   g.persistence   # 1.0
   g.std_errors    # omega 0.001736, alpha[1] 0.000000, beta[1] 0.000000
   g.log_likelihood  # -1468.6589
   ```
   `summary()` 打印 z = inf、p = 0.0000，没有任何提示说估计停在约束边界上。
   主分支上同一调用发出 `RuntimeWarning`（"the likelihood keeps rising beyond the stationarity boundary"），
   标准误按约束模型计算（omega 0.00225，alpha 0.00908，beta 0.00908）。

## B. 约定差异

1. **B1 平稳性约束使 13 个窗口与 Stata 不同。** 同上一窗口，Stata：
   ```stata
   arch y100, noconstant arch(1) garch(1) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ///
       ltolerance(1e-14) iterate(100) vce(oim)
   * log likelihood -1468.2563, arch .067240, garch .937242, _cons .005009, alpha+beta 1.004481
   ```
   StatsPAI 停在 α + β = 1，对数似然 −1468.6589（低 0.40），一步方差预测不同，1% VaR 差 3.2%
   （0.07763 对 0.08019）。94 个窗口中受影响的是第 3201–3951 天的 13 个，其余 81 个窗口
   VaR 一致到 1e-6。这与 Tsay 报告 A2 是同一个约束：主分支保留约束、只是加了警告，所以与 Stata
   不加约束的解仍然不同。本书的 R 代码用 rugarch，其 `ugarchfit` 默认也施加平稳性约束，
   所以这里 StatsPAI 的结果反而更接近书本身。若想与 Stata 一致，需要一个关闭约束的选项
   （例如 `stationary=False`）。

## C. 缺功能

1. **C1 APARCH（第 2 章 Listing 2.3 `res4`）。** δ = 2 的 APARCH 就是 GJR 的重新参数化，
   可以用 `sp.garch(model="gjr")` 复现（已 ✅），但 δ 自由估计的模型做不了。Stata 参考值
   （百分比收益率，去均值，无均值项）：
   ```stata
   arch y, noconstant aparch(1) pgarch(1) technique(bhhh 20 nr 200) vce(oim)
   * log likelihood -6969.857; aparch .0642764 (.0072758), aparch_e -.0109595 (.030742),
   * pgarch .9172793 (.0055522), _cons .0128754 (.0016752), power 2.136219 (.1885671)
   ```
   （Stata 的 `aparch_e` 是 (|ε| + γε)^δ 中的 γ，rugarch 写成 (|ε| − γε)^δ，符号相反。）
2. **C2 多元 GARCH（第 3 章 Listing 3.5、3.7）。** GO-GARCH 和 DCC(1,1) 都没有对应函数。
3. **C3 t 分布极大似然（第 5 章 Listing 5.13）。** `QRM::fit.st` 拟合位置–尺度 t（μ、σ、ν）。
   Stata 用 `mlexp` 写 t 的对数密度可以算（收益率乘 100）：ν = 4.5447325，σ = 0.00487767，
   1% VaR（组合价值 1000）= 17.123398。SciPy `t.fit` 给出 ν 4.54473，σ 0.0048777，VaR 17.12343，
   脚本只打印、不比对。
4. **C4 VaR / ES / 回测工具。** 本书第 4、5、8 章全部是这类计算：历史模拟的 VaR（第 ⌈np⌉ 小的收益）
   与 ES、正态 ES φ(Φ⁻¹(p))/p·σ、移动窗口与 EWMA（λ = 0.94）的方差和 VaR、三资产组合的 EWMA
   协方差、违约率（violation ratio）、Kupiec 的伯努利覆盖 LR 检验、Christoffersen 的独立性 LR 检验、
   标准化 ES 回测。目前只有 `GARCHResult.value_at_risk()`（主分支加了 `expected_shortfall()`）。
   脚本里这些都是手写 NumPy，与 Stata/Mata 的同样计算全部一致（✅）。
5. **C5 Hill 估计量（第 9 章）。** `1/mean(log(ysort[1:CT]/ysort[CT+1]))`，CT = 100，结果 2.62971。
6. **C6 Jarque–Bera 检验（第 1 章 `tseries::jarque.bera.test`）。** 脚本用 `sp.sumstats` 的偏度和峰度
   按 n(S²/6 + (K−3)²/24) 计算（与 Stata 一致）。

## D. 不便

1. **D1 `sp.garch` 的速度。** 1000 个观测、GARCH(1,1)、无均值：
   ```python
   %timeit sp.garch(100 * y[:1000], mean=False, vce="oim")   # 约 0.35 s
   %timeit sp.garch(y[:1000], mean=False, vce="oim")         # 约 1.3 s（同一最优点）
   ```
   cProfile：1.74 s 中 1.35 s 花在 `timeseries/garch.py::_garch_filter`（Python 循环，调用 194 次），
   其中大部分来自数值 Hessian `_hess`（1.06 s）。书中的滚动回测要拟合 4676 次，约半小时，
   所以脚本只拟合每第 50 个窗口（94 次），GARCH 的违约率和覆盖检验没有计算。
   把递推改为 numba / C 实现，或用解析梯度，会有很大帮助。
2. **D2 `sp.pwcorr(output="numeric")`（1.47.0）。** 未知的 `output` 取值不报错，静默返回文本表；
   主分支已修。

## 不是 StatsPAI 的问题

1. **Stata `arch ... in t1/t2` 与只保留该窗口再估计结果不同。** 在全部 5676 个观测上
   `arch y100 in 1/1000, noconstant arch(1) garch(1)` 得到对数似然 −1276.626、h₁ = 1.008，
   而 `keep in 1/1000` 后再估计得到 −1276.460、h₁ = 0.969（StatsPAI 与后者一致）：
   看起来 `in` 不改变预样本方差所用的样本。本书每个窗口单独估计，所以 do-file 用 `keep`。
2. **Stata 牛顿法从默认初值停在较低的局部极大值。** 第 5501 天的窗口：`technique(nr)`
   得到对数似然 −1108.331（α .0402，β .8706），`technique(bhhh 20 nr 200)` 得到 −1107.210
   （α .0328，β .9182），与 StatsPAI 相同。do-file 两种都拟合，取似然更高者。
3. **Stata `mgarch dcc` 找不到可行初值。** `mgarch dcc (ra rb = , noconstant), arch(1) garch(1)`
   对股票 A、B 的收益率（原始或百分比）都报 "initial values not feasible"，所以 DCC 没有 Stata 参考值。
