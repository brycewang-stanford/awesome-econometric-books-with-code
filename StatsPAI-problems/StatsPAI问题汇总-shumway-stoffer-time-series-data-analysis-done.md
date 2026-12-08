# StatsPAI 问题汇总 — Shumway & Stoffer《Time Series: A Data Analysis Approach Using R》（第 2 版，2026）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  - A1（`sp.garch` 在 ω 很小时的标准误）**主分支已修**：数值 Hessian 的步长随数据缩放，
    CHANGELOG 中正是本书的 djia 例子（ω 的标准误 6.32e-14 → 4.4980e-7）。
  - C1 的 `ARMAtoMA` / `ARMAtoAR` / `ARMAacf` 主分支已有（`sp.arma_to_ma`、`sp.arma_to_ar`、
    `sp.arma_acf`、`sp.arma_roots`）；D4 的频率参数主分支已有（`sp.periodogram(frequency=)`）。
    尚未发布，本书脚本仍按 1.47.0 写。
  - B1 未变：`[Unreleased]` 中 ARMA(p, q) 一条只加了 ARMA(p−1, q−1) 的起点，没有提 OPG 标准误。
  - C2 未变：主分支 `arima.py` 对 `method="css"` 仍直接报错（"not implemented"）。
  - 其余各条在 `[Unreleased]` 和主分支源码中都没有出现（`aparch`、`arfima`、`coherence`、
    `lowess` 在 `src/statspai` 中都搜不到；`sp.ets` 没有固定初始水平的参数；`sp.threshold`
    的结果里没有 SSR）。
- 范围：作者 `Rcode.md` 第 2–8 章的数值例子。第 1 章只有图和模拟路径。脚本在
  [`books/shumway-stoffer-time-series-data-analysis/`](../books/shumway-stoffer-time-series-data-analysis/)，
  逐例报告见 [`parity/PARITY.md`](../books/shumway-stoffer-time-series-data-analysis/parity/PARITY.md)
  （123 例：119 ✅ · 1 ⚠️ · 3 ❌）。
- 复现数据：`series(...)` / `read(...)` 来自 `books/shumway-stoffer-time-series-data-analysis/tsda_data.py`，
  从 astsa 2.5.11 的源码包读取 `.rda`，缓存在 `~/.cache/tsda-data`。书中用 R 随机数的例子
  （大样本 ACF、抛硬币、10,000 条 MA(1)、8.6 节的蒙特卡洛和 bootstrap 等）在这里用 NumPy 按书中
  种子号重新抽取，写到缓存的 `sim/` 下供 Stata 读取，所以两边一致，但与书中数字不同。
- 与第 5 版大书的移植（[`StatsPAI问题汇总-shumway-stoffer-time-series-done.md`](StatsPAI问题汇总-shumway-stoffer-time-series-done.md)）
  有重复的条目，这里只写本书实际碰到的。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch` 的数值 Hessian 步长大于 ω：djia AR(1)–GARCH(1,1)-t 中 ω = 1.6e-6，其标准误 6.3e-14（Stata 4.5e-7），α₁、β₁ 的标准误小 6% 和 24%；GNP 的 ARCH(1)（ω = 7.3e-5）标准误差 5e-4（相对）。**主分支已修** | 错误（主分支已修） | 8 |
| B1 | `sp.arima` 的 OPG 标准误在 MA 单位根附近失真：白噪声上拟合 ARMA(3,3)，MA 系数的标准误 0.52–1.44、σ² 的 1.41（Stata OPG：约 0.039，σ 0.026）；同一点上 OIM 正常 | 数值问题（有警告） | 4 |
| B2 | `sp.ets("ANN")` 与 `HoltWinters` 是不同的估计量：前者用极大似然同时估计初始水平和 α（.3145），后者固定初始水平为 x₁、按一步预测误差平方和选 α（.3317）；`sp.ets` 不能固定初始水平 | 约定差异 | 5 |
| C1 | 1.47.0 没有 ψ 权、π 权、理论 ACF/PACF（`ARMAtoMA`、`ARMAtoAR`、`ARMAacf`）。**主分支已有** | 缺功能（主分支已修） | 4, 5 |
| C2 | `sp.arima` 没有条件平方和估计（`method="CSS"`；书中例 4.28 的 Gauss–Newton） | 缺功能 | 4 |
| C3 | 没有给定 ARMA 系数的理论谱密度（astsa `arma.spec`） | 缺功能 | 6 |
| C4 | 没有 lowess 趋势（`trend(x, lowess=TRUE)`、`lowess()`） | 缺功能 | 3 |
| C5 | 没有交叉谱、平方相干（`mvspec(cbind(x, y), plot.type="coh")`），也没有平 Daniell 核（`kernel("daniell", m)`） | 缺功能 | 7 |
| C6 | `sp.garch` 没有 APARCH（fGarch `aparch(1,1)`） | 缺功能 | 8 |
| C7 | 没有 ARFIMA / 分数差分（`arfima`、`fracdiff`） | 缺功能 | 8 |
| C8 | 没有独立的 Yule–Walker AR 拟合和按 AIC/BIC 定阶（`ar.yw`、`ar()`），也没有预白化（`pre.white`）；`sp.periodogram(method="ar")` 只按 AIC 定阶、不返回 AIC 表 | 缺功能 | 4, 7, 8 |
| D1 | `sp.threshold` 的结果里没有残差平方和；`vce="iid"` 不被接受（要写 `"ols"`） | 不便 | 8 |
| D2 | 标准误的属性名不一致：`sp.statespace` 的结果是 `.se`，其他估计结果是 `.std_errors` | 不便 | 8 |
| D3 | `sp.arima` 的 `.n` 计未差分的观测数（Stata `e(N)` 计差分后的）；`sp.regress` 的 `residuals()` 是方法而 `sp.arima` 的 `residuals` 是属性 | 不便 | 3, 5, 8 |
| D4 | 1.47.0 的 `sp.periodogram` 没有序列频率参数，谱要自己除以 12（月度）；**主分支已有** `frequency=` | 不便（主分支已修） | 6, 7 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 15 条逐条处理完毕：4 条已修，1 条已补文档，10 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_arima.py`、`tests/test_book_dec08_spectral.py` 和 `tests/test_book_dec08_ts_state.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | 主分支 djia 的 omega 1.6101e-6，SE 4.4980e-7，与 Stata 一致 |
| B1 | 已补文档（StatsPAI 495cad4e2，未发布） | 最坏的根是单位圆上的 MA 根时，近单位根 `AssumptionWarning` 现在写明信息矩阵近乎奇异、标准误不可信；`vce="opg"` 时再说明 OPG 标准误（含新息方差）可能被放大许多倍，建议与 `vce="oim"` 比较。白噪声上的 ARMA(3,3)：σ² 的 OPG SE 1.413，OIM 0.044。对数似然不变 |
| B2 | 此前已修 | 主分支有 `sp.tssmooth(x, method="exponential", s0=x[0])`，即 HoltWinters / Stata `tssmooth exponential` 的估计量，alpha 0.331701；`sp.ets` 的 ETS 极大似然是另一个估计量 |
| C1 | 此前已修 | 主分支有 `sp.arma_to_ma`、`sp.arma_to_ar`、`sp.arma_acf`、`sp.arma_roots` |
| C2 | 此前已修 | 主分支 `sp.arima(method="css")` 与 R `method="CSS"` 一致，`method="condition"` 与 Stata `arima, condition` 一致 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.arma_spectrum`。对 `astsa::arma.spec(ar=c(1,-.9), ma=.5, var.noise=2, n.freq=5)` 逐点一致到 1e-12，例如 31.824367004201448594 |
| C4 | 此前已修 | 主分支有 `sp.lowess(df, "y", "x", convention="r"/"stata")` |
| C5 | 此前已修 | 主分支有 `sp.cross_spectrum`（交叉谱、平方相干、相位）和 `sp.periodogram(kernel="daniell")` |
| C6 | 此前已修 | 主分支有 `sp.garch(model="aparch")` |
| C7 | 此前已修 | 主分支有 `sp.arfima`（精确 ML 与 Whittle）和 `sp.gph` |
| C8 | 已修（StatsPAI 495cad4e2，未发布） | `sp.periodogram(method="ar")` 和 `sp.ar_yw` 新增 `ic="aic"` / `"bic"`，并附逐阶 AIC / BIC 表。对 `spec.ic(x, BIC=TRUE, detrend=FALSE)`：BIC 选 3 阶、AIC 选 8 阶，谱 6.2024440390272000，`BIC[8]` 11.00357902257912，全部一致。`spec.ic` 默认先去线性趋势，docstring 已写明。预白化 `sp.xcorr(prewhiten=)` 主分支已有 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.threshold` 接受 `vce="iid"` / `"homoskedastic"` / `"classical"` / `"conventional"`（都等于 `"ols"`）和 `"white"`（等于 `"hc0"`）。残差平方和 1.47.0 就在 `diagnostics["Residual SS"]`，docstring 已写明 |
| D2 | 已修（StatsPAI 495cad4e2，未发布） | `StateSpaceResult` 新增 `.std_errors` 和 `.pvalues`，分别是 `.se` 和 `table["pvalue"]` 的别名 |
| D3 | 此前已修 | 主分支 `n_used` 为 207（Stata `e(N)`），`n` 仍为 212。`residuals` 一个是方法、一个是属性是有意的设计，误把方法当数据用会立即报错并提示 |
| D4 | 此前已修 | 主分支 `sp.periodogram(x, frequency=12)` 可用 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 错误

1. **A1 `sp.garch` 在 ω 很小时的标准误。** 书中例 8.2，DJIA 日收益的 AR(1)–GARCH(1,1)，t 分布：
   ```python
   import numpy as np, statspai as sp
   from tsda_data import read
   djiar = np.diff(np.log(read("djia")["Close"].to_numpy(float)))
   m = sp.garch(djiar, p=1, q=1, ar=1, dist="t", vce="oim")
   m.params["omega"], m.std_errors["omega"]   # 1.6e-6, 6.3e-14
   m100 = sp.garch(100 * djiar, p=1, q=1, ar=1, dist="t", vce="oim")   # 标准误与 Stata 一致
   ```
   Stata：
   ```stata
   arch r, ar(1) arch(1) garch(1) distribution(t) vce(oim) tolerance(1e-12) ltolerance(1e-14)
   * [ARCH]_cons = 1.6e-6，标准误 4.5e-7
   ```
   - 估计值两边一致到 2e-5；只有标准误不对：ω 的标准误小了 7 个数量级，α₁、β₁ 的小 6% 和 24%。
   - 例 8.1（GNP 增长率的 AR(1)–ARCH(1)，ω = 7.3e-5）同样的问题，程度轻：标准误差 5e-4（相对），⚠️。
   - 原因：1.47.0 数值 Hessian 的步长下限是 1e-2，比 ω 本身还大。把收益乘以 100（ω 放大 1e4 倍）
     后两例完全一致（`ex8_1_pct`、`ex8_2_pct` ✅）。
   - 主分支已修（步长随数据缩放，Hessian 不含罚项），CHANGELOG 用的正是这个 djia 例子。

## B. 数值问题 / 约定差异

1. **B1 `sp.arima` 在 MA 单位根附近的 OPG 标准误。** 书中例 4.30 演示过度拟合：对 1000 个白噪声拟合
   ARMA(3,3)。
   ```python
   import numpy as np, statspai as sp
   x = np.random.default_rng(666).standard_normal(1000)
   r = sp.arima(x, order=(3, 0, 3))              # 默认 vce="opg"
   r.log_likelihood                               # -1404.4527；AssumptionWarning：MA 根模 1.0000
   r.std_errors   # ar 0.022/0.026/0.021，ma 0.959/0.517/1.444，sigma2 1.413
   sp.arima(x, order=(3, 0, 3), vce="oim").std_errors   # ma 0.037/0.048/0.037，sigma2 0.044
   ```
   Stata（从 StatsPAI 的估计值重新起步，见“不是 StatsPAI 的问题”）：
   ```stata
   arima x, arima(3,0,3) from(b0, copy) technique(nr) nrtolerance(1e-7) vce(opg)
   * ll = -1404.4527；L.ma .0389 L2.ma .0390 L3.ma 0（退化） sigma .0259
   ```
   - 估计值两边一致到 3.5e-5，对数似然相同。
   - 这个最大值有一个模为 1.0000 的 MA 根，模型本身不可识别，两边的标准误都有退化（Stata 给
     L3.ma 的标准误 0）。但 StatsPAI 的 OPG 标准误连 σ² 都失真（1.41，σ 的 delta 标准误 0.72，
     Stata 0.026），而 σ² 在此处并无识别问题；同一点上 StatsPAI 的 OIM 结果是正常的。
   - StatsPAI 已发出 MA 根接近单位圆的 `AssumptionWarning`，所以不是静默错误。建议在 MA 根模
     ≥ 1 − ε 时对 OPG 也给出更明确的提示（或改用 OIM），或者至少不让 σ² 的标准误受影响。
   - 本书 `ex4_30` 记为 ❌，原因写在 `PARITY_NOTES` 中。
2. **B2 `HoltWinters` 与 `sp.ets`。** 书中例 5.5：
   ```python
   import numpy as np, statspai as sp
   e = np.random.default_rng(666).standard_normal(151)
   x = np.cumsum(e[1:] - .8 * e[:-1])[50:]    # IMA(1,1)，λ = .8，丢掉前 50 个
   sp.ets(x, "ANN").params["alpha"]           # 0.3145（初始水平一起用极大似然估计）
   ```
   Stata：
   ```stata
   tssmooth exponential s = x, s0(`=x[1]')    // alpha .3317，按一步预测误差平方和
   ```
   - R `HoltWinters(x, beta=FALSE, gamma=FALSE)` 把初始水平固定为 x₁，最小化一步预测误差平方和；
     Stata `tssmooth exponential, s0(x1)` 同样。`sp.ets` 是 ETS 状态空间模型的极大似然，初始水平
     是参数。两者都对，但不是同一个估计量。
   - `sp.ets` 没有固定初始水平或改用 SSE 准则的选项，所以无法复现 `HoltWinters`。建议增加
     `initial_level=` 或 `method="sse"`（R `forecast::ses(initial="simple")` 的做法）。
   - 本书 `ex5_5` 记为 ❌。

## C. 缺功能

1. **C1 ψ 权、π 权和理论 ACF/PACF。** 例 4.3、4.12（`ARMAtoMA`、`ARMAtoAR`），例 4.19 和 5.11、5.12
   （`ARMAacf`，含季节模型），以及第 5 章预测中打印的 ψ 权。1.47.0 没有，本书预测的标准误在
   Stata 中用 Mata 递推 ψ 权。主分支已有 `sp.arma_to_ma` 等，发布后可补。
2. **C2 条件平方和。** 例 4.28 用 Gauss–Newton 对 varve 的 MA(1) 做条件最小二乘。本书在 NumPy 中复现
   这一算法，与 Stata `arima dlv, ma(1) noconstant condition` 一致，但没有 StatsPAI 的估计可比。
   `sp.arima(method="css")` 在 1.47.0 和主分支上都报 "not implemented"。
3. **C3 理论 ARMA 谱。** 例 6.7–6.10 用 `arma.spec(ar=, ma=)` 画白噪声、MA(1)、AR(2) 的谱密度。
   `sp.periodogram(method="ar")` 只给拟合出来的 AR 的谱，不能输入给定系数，也不支持 MA 部分。
   建议增加 `sp.arma_spectrum(ar=, ma=, sigma2=, n_freq=)`。
4. **C4 lowess。** 例 3.20 用 `trend(soi, lowess=TRUE)`（即 `lowess()`）画趋势；StatsPAI 有 `sp.lpoly`
   但没有 lowess（稳健迭代的局部加权回归）。Stata 有 `lowess`。
5. **C5 交叉谱与相干。** 例 7.13：
   ```r
   sr = mvspec(cbind(soi,rec), kernel=kernel("daniell",9), plot.type="coh")
   f  = qf(.999, 2, sr$df-2)
   ```
   `sp.periodogram` 只处理单个序列，没有交叉谱、相位、平方相干，也没有平 Daniell 核（只有修正 Daniell）。
6. **C6 APARCH。** 例 8.3：`garchFit(~arma(1,0)+aparch(1,1), data=djiar, cond.dist="std")`。
   `sp.garch(model=)` 有 `garch`、`egarch`、`gjr`，没有 APARCH（Stata `arch ..., aparch(1) pgarch(1)`）。
7. **C7 ARFIMA。** 例 8.6、8.7：`arfima::arfima(log(varve), order=c(0,0,0))` 估计分数差分参数 d，
   以及 `fracdiff`。StatsPAI 没有长记忆模型（Stata `arfima`）。
8. **C8 Yule–Walker AR、定阶与预白化。**
   - `ar.yw(x, order=p)`（例 4.25、8.6 节）：本书由 `sp.corrgram` 的自相关解 Yule–Walker 方程
     （`tsdafit.yule_walker`），包括 R 的 n/(n−p−1) 方差修正。
   - `pre.white(x, y, diff=TRUE)`（例 8.11）：先差分，用 `ar()` 按 AIC 定阶，再用同一 AR 过滤两条序列，
     本书全部手写。
   - `spec.ic(x, BIC=TRUE)`（例 7.11）：`sp.periodogram(method="ar")` 只按 AIC 定阶，不返回各阶的
     AIC，也没有 BIC；本书对 0–46 阶逐一拟合，用新息方差算 BIC。
   - 建议增加 `sp.ar(x, method="yw"|"burg"|"ols"|"mle", order_max=, ic="aic"|"bic")`，返回系数、
     新息方差和 IC 表；`sp.periodogram(method="ar", ic="bic")` 可以复用它。

## D. 不便

1. **D1 `sp.threshold`。** 例 8.12（flu 的门限 AR）：
   - 结果里有 `model_info["threshold"]`，没有残差平方和，本书用两段回归自己算 SSR；
   - `vce="iid"` 报 "not available"，要写 `vce="ols"`（主分支接受 `"unadjusted"`、`"nonrobust"`，
     仍不接受 `"iid"`）。
2. **D2 `sp.statespace` 的标准误叫 `.se`。** 其他估计结果（`sp.regress`、`sp.arima`、`sp.garch`）
   都是 `.std_errors`，写通用的导出函数时要单独处理。
3. **D3 观测数与残差的接口。**
   - `sp.arima(x, order=(p, 1, q)).n` 是差分前的观测数，Stata `e(N)` 是差分后的；本书在
     `tsdafit.arima_fit(..., lost=d)` 中减去。
   - `sp.regress` 结果的 `residuals()` 是方法，`sp.arima` 结果的 `residuals` 是数组属性。
4. **D4 谱的频率单位。** astsa `mvspec` 把谱除以序列频率（月度数据为 12），横轴单位为每年周期数。
   1.47.0 的 `sp.periodogram` 不知道序列频率，本书手工除以 12（或 20、40）。主分支已有 `frequency=`。

## 不是 StatsPAI 的问题

- **Stata `arima` 停在较低的局部最大值（例 4.30）。** 用 Stata 的默认初值，ARMA(3,3) 停在
  对数似然 −1411.30；StatsPAI 到 −1404.45。用 `from(b0, copy)` 从 StatsPAI 的估计重新起步，
  Stata 也到 −1404.4527。对照用的是重新起步的结果。
- **Stata `corrgram` / `pac` 最多 100 阶。** 例 8.11 的 `acf2(x, 208)` 在 Stata 中用 `ac ..., generate()`
  只比较 ACF（208 阶），不比较 PACF。
- **Stata `pergram` 不去趋势、不加锥度、不补零、不平滑。** 第 6、7 章用 Mata 移植的 `mvspec`
  （`stata/tsda_mvspec.do`）作对照。
- **Stata `regress` 在残差自由度为 0 时照常给出系数。** 例 6.2（7 个观测、7 个参数）StatsPAI 要求
  `coef_only=True`，有清楚的提示，不是问题。
- **仓库工具：** `tools/compare.py` 跳过名为 `alpha`、`rho`、`sigma` 等的项，例 5.5 的平滑参数因此
  改名为 `a`。
- **与书中数字不同的原因：**
  - 书中模拟序列来自 R 的随机数，这里用 NumPy 重抽，所以两边一致但与书不同；
  - fGarch 的方差递推起点与 Stata `arch`、`sp.garch` 不同，书中 GARCH 估计在第三、四位不同；
  - astsa `ssm` 的初始方差用了随机的 `jitter`，这里两边都去掉（影响第五位）；
  - `ksmooth` 的带宽 b 对应高斯核标准差 0.3706506 b（`ksmooth` 把核的四分位点放在 ±b/4）；
  - `sarima` 的 AIC/BIC 是 R 的值除以 n，AICc 的参数个数不含 σ²。
