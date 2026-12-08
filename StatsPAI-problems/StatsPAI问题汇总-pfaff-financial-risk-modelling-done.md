# StatsPAI 问题汇总 — Pfaff《Financial Risk Modelling and Portfolio Optimization with R》（第 2 版，2016）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP，个别地方用 R
  （vars 1.6、urca、forecast、fGarch）核对书中代码本身的做法。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  `[Unreleased]` 里有 `GARCHResult.value_at_risk(horizon=)` / `expected_shortfall()`（正态与标准化 t
  的 ES，对应本书第 8 章 `ESgarch` 的公式），以及 `sp.arima` 的子集 ARMA 等，与下面各条无关；
  主分支源码里仍没有 `gev_fit` / `gpd_fit` / `hill`，没有 copula、稳健协方差、组合优化函数。
- 范围：作者随 FRAPO 0.4-2 发布的 70 个 R 清单 `inst/BookEx/C<章>R<号>.R`（第 2–14 章）。脚本在
  [`books/pfaff-financial-risk-modelling/`](../books/pfaff-financial-risk-modelling/)，逐例报告见
  [`parity/PARITY.md`](../books/pfaff-financial-risk-modelling/parity/PARITY.md)（61 ✅ · 6 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` 来自 `books/pfaff-financial-risk-modelling/frapo_data.py`（从 CRAN 的 GitHub
  镜像按固定版本下载 FRAPO、QRM、fBasics、fPortfolio、AER、evir 的数据和 R 自带的
  `EuStockMarkets`，缓存在 `~/.cache/frapo-data`）。

本书能和 Stata 对照的部分（自相关、t-GARCH、Kendall τ、β、描述统计、单位根与协整检验、VECM 和
ARIMA 预测）StatsPAI 基本都算对了：6 个 ⚠️ 都是两边停在同一个似然值上（平坦的似然）或 Stata 自己的
问题；唯一的 ❌（滚动 ARIMA 预测）中有 5 个窗口是 StatsPAI 停在较低的局部极大值（A1），另 3 个窗口是
Stata 的解落在 MA 单位根上。本书的大部分内容（分布拟合、极值、copula、稳健协方差、组合优化、
Black–Litterman、MCMC）StatsPAI 没有对应函数，记为缺功能。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.arima` 的 ARIMA(1,1,1) 在 48 个滚动窗口中有 5 个停在较低的局部极大值（对数似然低 0.13–0.88），更高的极大值在 φ ≈ −θ、\|φ\| = 0.95–0.997 附近，Stata 多起点搜索能找到；预测收益因此差 0.003–1.6 个百分点，无警告 | 算错的数值（局部极大值） | 13 |
| B1 | `sp.ktau` 的结果里 `statistic` 是 tau-b，`estimates` 却只有 `tau_a`（还有 score、z），没有 `tau_b`；有结时两者不同，按字段名取值的人会拿到 tau-a | 不便 / 易误用 | 9, 11 |
| B2 | `sp.arima` 把 statsmodels 的起点警告原样漏给用户（"Non-invertible starting MA parameters found. Using zeros as starting parameters."），这只是 statsmodels 求初值时的提示，与最终估计好坏无关 | 误报警告 | 13 |
| C1 | 没有广义双曲分布族（GHD、HYP、NIG）的拟合、AIC 比较与似然比检验，也没有 shape triangle | 缺功能 | 6 |
| C2 | 没有广义 λ 分布（GLD）：L 矩估计（`lmomco::pargld`）和 `fBasics::gldFit`，以及据此的滚动 VaR | 缺功能 | 6 |
| C3 | 没有极值理论工具：GEV（分块极大值）、r 个最大次序统计量、GPD / 超阈值及其 VaR/ES、点过程与去簇（`evir`、`ismev`、`fExtremes`） | 缺功能 | 7, 13 |
| C4 | 没有 copula：按 Kendall τ 拟合 t copula、从 copula 抽样、Clayton–Gumbel 混合 copula 的极大似然估计、尾部相依系数 | 缺功能 | 9, 10, 11 |
| C5 | 没有稳健协方差估计量：MCD、MVE、OGK、M、MM、S、Stahel–Donoho（`rrcov`、`robustbase`） | 缺功能 | 10 |
| C6 | 没有组合优化：全局最小方差、最大分散化、最小尾部相依、等风险贡献、CVaR / 回撤约束组合，二次规划、线性规划与二阶锥规划求解器 | 缺功能 | 10, 11, 12, 13 |
| C7 | 没有组合风险与绩效指标：分散化比率 `dr`、集中度比率 `cr`、边际风险贡献、高斯 / 修正 ES、年化收益、信息比率、上下行捕获率（FRAPO、PerformanceAnalytics） | 缺功能 | 11, 12 |
| C8 | 没有 Black–Litterman、copula 观点汇总（COP）、熵池（entropy pooling），也不能拟合多元偏 t 分布 | 缺功能 | 13 |
| C9 | 没有对任意对数密度抽样的通用 MCMC（随机游走 Metropolis–Hastings、自适应 MCMC）；`sp.mcmc` 只有回归抽样器和诊断 | 缺功能 | 14 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 12 条逐条处理完毕：3 条已修，1 条此前已修，8 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_arima.py`、`tests/test_book_dec08_rank.py` 和 `tests/test_book_dec08_multilevel_mcmc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。固定阶的混合 ARMA 另从“公因子脊”出发搜索（AR 与 MA 多项式几乎相消的区域，r = ±0.5、±0.9、±0.97），每个起点依次做拟牛顿、单纯形、拟牛顿。五个窗口都达到 Stata 3×3 多起点的结果：HSI_201 593.902680（原来 593.3521）、SP500_251 632.050610、GDAX_251 581.914796、SP500_301 585.054607、SP500_351 578.412128；Stata 从我们的估计出发停在同一个 `e(ll)` 和 `e(b)`。这类拟合的系数变化很大，耗时约为原来的 1.9 倍 |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ktau` 的 `estimates` 加入 `tau_b`，与 Stata `r(tau_b)` 和 R kendall 一致（.887212183909016683） |
| B2 | 此前已修 | 主分支不再把 statsmodels 的起点警告漏给用户，48 个窗口都没有 |
| C1 | 未做 | 新功能（广义双曲分布族），留待后续一轮 |
| C2 | 未做 | 新功能（广义 λ 分布），留待后续一轮 |
| C3 | 未做 | 主分支已有大部分：`sp.gev_fit`、`sp.gpd_fit`（含 VaR / ES）、`sp.hill`、`sp.extremal_index`、`sp.value_at_risk(method="gpd")`。r 个最大次序统计量、点过程、去簇和 GPD 的 PWM 估计是新功能，留待后续一轮 |
| C4 | 未做 | 新功能（copula 拟合与抽样），留待后续一轮 |
| C5 | 未做 | 新功能（稳健协方差估计量），留待后续一轮 |
| C6 | 未做 | 新功能（组合优化与求解器），留待后续一轮 |
| C7 | 未做 | 新功能（组合风险与绩效指标），留待后续一轮 |
| C8 | 未做 | 新功能（Black–Litterman、COP、熵池、多元偏 t），留待后续一轮 |
| C9 | 已修（StatsPAI 495cad4e2，未发布） | 本轮新增 `sp.bayes_custom(logpost, init, ...)`（为 Thompson 一书的问题加入），用多元正态随机游走 Metropolis 对用户写的任意对数后验抽样，burn-in 期间自适应调整步长，支持多链和续跑。用两参数 logit 的网格积分精确后验检验：均值在 4 个 MCSE 以内，sd 误差在 5% 以内 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.arima` 在 ARIMA(1,1,1) 上停在较低的局部极大值。** 第 13 章 `C13R15`：欧元计价周指数的对数
   价格，260 周滚动窗口，每隔 50 个窗口取一个（8 个窗口 × 6 个指数）。例如 DAX 第 251 周起的窗口：
   ```python
   import numpy as np, statspai as sp
   # pel：ch13_tactical_allocation.py 中的 log 周价格（PELWeekly）
   x = pel["GDAX"].iloc[250:510].to_numpy()
   r = sp.arima(x, order=(1, 1, 1))
   r.params, r.log_likelihood     # φ −0.1636, θ 0.0871；对数似然 581.7494
   ```
   Stata（3 × 3 网格起点取最优，`technique(nr)` 紧收敛）：
   ```stata
   arima lGDAX, arima(1,1,1) noconstant from(-0.7 -0.7 `s0', copy)
   * φ .98559836, θ −.96774186, sigma .02557791；e(ll) = 581.9147956
   ```
   statsmodels 在保持 MA 可逆的条件下从多个起点出发，也得到 581.915（φ 0.9856，θ −0.9677），所以这是
   可逆区域内的真极大值，不是边界解。5 个窗口的对比（对数似然，StatsPAI / Stata）：

   | 窗口 | StatsPAI | Stata 多起点 | Stata 的 (φ, θ) | 预测收益 % StatsPAI / Stata |
   |---|---:|---:|---|---|
   | HSI_201 | 593.3521 | 593.9027 | (0.9974, −0.9908) | −0.0262 / 0.3185 |
   | SP500_251 | 631.1666 | 632.0506 | (−0.9732, 0.9437) | 1.2022 / 0.4773 |
   | GDAX_251 | 581.7494 | 581.9148 | (0.9856, −0.9677) | 1.0922 / −0.5251 |
   | SP500_301 | 584.8973 | 585.0546 | (−0.9582, 0.9419) | −0.0455 / −0.1903 |
   | SP500_351 | 578.2822 | 578.4121 | (−0.9530, 0.9373) | −0.0805 / −0.0833 |

   R `arima` 在这些窗口也停在同一个较低点或更低（HSI_201 593.3492，SP500_351 578.1113），书中的数字
   就来自这些较低点。反过来也有 StatsPAI 更好的窗口：日经 225 第 1 个窗口 StatsPAI 474.4902，R 与 Stata
   默认起点都停在 473.82。原因：AR 与 MA 因子近乎相消（φ ≈ −θ，|φ| 接近 1）时似然面上有多个峰，
   StatsPAI 现有的起点都没有落到这些峰的吸引域里。CHANGELOG 中 ARMA(p−1, q−1) 起点只在
   p + q ≥ 3 时加入，ARIMA(1,1) 用不到。建议：对 p = q = 1（以及一般的混合模型）增加沿 φ = −θ 线、
   |φ| ≈ 0.5、0.9、0.97 两侧的起点，或一个粗网格，取对数似然最大者。
   另有 3 个窗口（HSI_51、FTSE100_301、CAC40_351）Stata 的最优点 θ = 1（MA 单位根），对数似然比
   StatsPAI 高 0.06–1.10；StatsPAI 和 R 都把 MA 限制在可逆区域内，这 3 个不算 StatsPAI 的错。

## B. 不便 / 易误用

1. **B1 `sp.ktau` 的 `estimates` 没有 tau-b。** 第 9 章 GM 与 UTX 的日收益（2526 对）：
   ```python
   import statspai as sp
   from frapo_data import read
   from pffit import returnseries
   R = returnseries(read("DJ.df")[["GM", "UTX"]]).reset_index(drop=True)
   kt = sp.ktau(R, "GM", "UTX")
   kt.statistic            # 0.1600432170（tau-b）
   kt.estimates            # {'tau_a': 0.1595751119, 'score': 508897.0, 'se_score': 42324.11, 'z': 12.02}
   ```
   Stata `ktau GM UTX` 同时返回 `r(tau_a)` 和 `r(tau_b)`，R `cor(method="kendall")` 给 tau-b。
   StatsPAI 的 `statistic` 与 R、Stata 的 tau-b 一致，但 `estimates` 字典里只有 `tau_a`：收益率有结
   （同为 0 的日子）时 tau-a 小于 tau-b，从 `estimates` 里按名字取数的人会以为只有 tau-a 可用，或
   把 tau-a 当成书里的 τ。建议在 `estimates` 中加入 `tau_b`，并在 `summary()` 里写明 `statistic` 是哪一个。

2. **B2 `sp.arima` 漏出 statsmodels 的起点警告。** 第 13 章 48 次 ARIMA(1,1,1) 拟合（6 个指数 × 每隔 50 个取一个的
   8 个 260 周窗口）中有两次打印 statsmodels 的 `EstimationWarning`：
   "Non-invertible starting MA parameters found. Using zeros as starting parameters." 和
   "Non-stationary starting autoregressive parameters found. ..."（来自 `statspai/timeseries/arima.py:1482`
   的 `est.start_params`）。这是 statsmodels 内部求初值时的提示，StatsPAI 之后还会换起点重估，
   警告与最终估计是否最优无关（真正停在较低局部极大值的窗口见 A1，StatsPAI 对那些窗口没有给出相应提示）。建议在内部求起点时屏蔽这类警告，只在最终结果有问题时提示。

## C. 缺功能

1. **C1 广义双曲分布族。** `C6R1`–`C6R3`：`ghyp::fit.ghypuv` 拟合 HWP 日收益的 GHD、HYP、NIG，按
   AIC 排序并做似然比检验；`C6R2` 由拟合的分布算 p = 0.001…0.05 的 VaR；`C6R3` 画 1–40 天收益的
   shape triangle。移植中只做了正态部分（`ex6_1_normal`、`ex6_2_var_nor` 等）。
2. **C2 广义 λ 分布。** `C6R4` 用 L 矩（`lmomco::pargld`）在 104 周滚动窗口上拟合 GLD 并算 99% VaR，
   `C6R5` 用 `fBasics::gldFit` 拟合 INDTRACK3 成分股。移植中只做了正态 VaR 的回测（`ex6_4_*`）。
3. **C3 极值理论。** `C7R1`–`C7R4`：`evir::gev`、`ismev::gev.fit` / `rlarg.fit`、`fExtremes::gpdFit`、
   `gpdRiskMeasures`、点过程与 `decluster`；`C13R16` 用 GPD（PWM）算各资产的 ES。Stata 也没有对应
   命令（只能自己写 `mlexp`）。
4. **C4 copula。** `C9R1`：`QRM::fit.tcopula` 按 Kendall τ 拟合四个股指 GARCH 标准化残差的 t copula，
   `rcopula.t` 抽 10 万次算组合 95% ES；`C9R2`：Clayton–Gumbel 混合 copula 用 `optim`（L-BFGS-B）
   做极大似然；`C10R1`–`C10R3` 用 copula 生成蒙特卡罗数据。移植中只做了由 τ 直接换算的部分
   （Clayton θ = 2τ/(1 − τ)、Gumbel θ = 1/(1 − τ)、λ_L = 2^(−1/θ)）。
5. **C5 稳健协方差。** `C10R1`–`C10R6`：MCD、MVE、OGK、M、MM、S、Stahel–Donoho 七种估计量的蒙特卡罗
   比较和用它们做的最小方差回测。
6. **C6 组合优化。** `C10R4`–`C10R10`（`quadprog`、`cccp` 的 SOCP 稳健均值–方差）、`C11R1`（GMV、
   最大分散化、最小尾部相依、ERC）、`C11R6`（`DEoptim` 的 CVaR 预算）、`C12R1`–`C12R10`（`fPortfolio`
   最小方差 / 最小 CVaR，FRAPO `PMaxDD`、`PAveDD`、`PCDaR` 线性规划）、`C13R17`–`C13R19`（`Rglpk`）。
   Stata 也没有二次规划命令，所以这些例子都没有移植。
7. **C7 组合风险与绩效指标。** `C11R5` 用 FRAPO 的 `dr`、`cr` 和 PerformanceAnalytics 的 `StdDev`、
   `ES(method="gaussian")`、`Return.annualized`、`InformationRatio`、`UpDownRatios`。移植中按这些
   包的公式用 NumPy 写（`ex11_5_risk`、`ex11_5_km`，与 Stata 一致），但 StatsPAI 没有现成函数；
   `C11R2` 的修正（Cornish–Fisher）ES 和边际风险贡献同理。
8. **C8 Black–Litterman 与观点汇总。** `C13R3`–`C13R6`（`BLCOP::BLPosterior` 及回测）、`C13R7`–`C13R9`
   （`fMultivar::mvFit(method="st")` 多元偏 t、`COPPosterior`）、`C13R10`–`C13R13`（熵池）。
9. **C9 通用 MCMC。** `C14R1`–`C14R9`、`C14S1.stan`：手写 Metropolis–Hastings、`adaptMCMC::MCMC`、
   `MCMCpack`、`mcmc`、Stan，抽样对象是概率效用的对数密度。

## 不是 StatsPAI 的问题

记录备查，StatsPAI 无需改动。

1. **Stata `ktau` 对近似相等的数当作结，tau-b 偏 3e-5。** 第 11 章 457 只股票对指数的 Kendall τ 中，
   S70 和 S80 两只的收益率有相差约 1e-14 的数对（例如 −6.666666666666665 与 −6.666666666666654，
   来自 `100 * (p1/p0 − 1)` 的舍入）。Stata `ktau` 计算 score 时把它们当作结，而 tau-b 分母中的结数
   按精确相等计，两者不一致：S80 的 tau-b Stata 0.153804707，StatsPAI、R `cor(method="kendall")`、
   scipy 都是 0.153835。由 τ 得到的 λ_L 和低尾部相依组合的权重随之差 1e-4 量级
   （`ex11_3_tau`、`ex11_3_lambda`、`ex11_3_wtd` 的 ⚠️）。
2. **书中 `C11R5` 的组合收益算错了。** `rowSums(RALB * WBeta / 100)` 中矩阵乘向量是逐元素按列循环
   补齐，权重没有按股票对上。移植按原意用 `RALB @ WBeta / 100`（Stata 同），所以 `ex11_5_risk` 的
   标准差和高斯 ES 与书中输出不同；`dr`、`cr` 用协方差矩阵，不受影响。
3. **VECM 预测带宽的 Σ 除数：R 与 Stata 不同。** `C13R2` 用 `vars::vec2var(..., r = 1)` 后 `predict`，
   残差协方差除以 T（R 核对：DAX 第 61 个月的预测标准误 80.4647），与 `sp.vec(...).forecast()` 的
   默认 `sigma_df="ml"` 一致；Stata `fcast compute` 在 `vec` 之后除以 T − d（84.8972）。为对照 Stata，
   脚本用 `sigma_df="unbiased"`，两边一致。StatsPAI 的文档已写明这两种选择。
4. **Stata `arima` 不保持 MA 可逆，默认起点也会停在较低的峰。** 第 13 章滚动 ARIMA(1,1,1)：日经 225
   第 1 个窗口 Stata 默认起点停在 473.8213（R 473.8209），StatsPAI 474.4902，从 StatsPAI 的估计出发
   Stata 得到 474.4902046682；HSI_51、FTSE100_301、CAC40_351 三个窗口 Stata 多起点搜索的最优点 θ = 1。
   do 文件对每个窗口另试 3 × 3 个 (φ, θ) 起点取最优，这三个窗口的差别记在 `ex13_15_arima` 的说明里。
5. **Stata `arch` 在平坦似然上停得早。** 第 8 章滚动窗口 3001 的 ν（StatsPAI 89.760，Stata 89.789，
   对数似然到小数点后 8 位都是 −1270.60299629）和第 9 章 CAC、FTSE 的 t-GARCH（对数似然
   −2752.5164541568 vs −2752.5164541708，−2109.3449450624 vs −2109.3449450630，StatsPAI 都略高）
   的 ⚠️：两边在同一个极大值附近，差别来自停止准则。
6. **urca `ur.df(lags = 1, selectlags = "AIC")` 实际不选滞后阶数。** 最大滞后为 1 时 urca 总是用 1 阶
   滞后差分（与 Stata `dfuller, lags(1)` 一致）；书中写的 "AIC" 选择没有起作用。移植按 urca 的
   实际做法用 1 阶。
