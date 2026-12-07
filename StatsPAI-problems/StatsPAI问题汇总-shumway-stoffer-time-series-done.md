# StatsPAI 问题汇总 — Shumway & Stoffer《Time Series Analysis and Its Applications: With R Examples》第 5 版（2025）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面。也查了 StatsPAI 主分支源码
  （`da3360381`）：`garch.py` 的 `_numeric_hessian` 步长、`var.py` 的趋势列构造都和 1.47.0 相同。
- 范围：第 1–6 章中 StatsPAI 和 Stata 都能算的例子。脚本在
  [`books/shumway-stoffer-time-series/`](../books/shumway-stoffer-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/shumway-stoffer-time-series/parity/PARITY.md)（82 ✅ · 1 ⚠️ · 1 ❌）。
- 复现数据：`series(...)` 来自 `books/shumway-stoffer-time-series/ss_data.py`（从 GitHub 下载固定提交的
  astsa 源码包，读其中的 `.rda`，缓存在 `~/.cache/shumway-stoffer-data`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch` 的 OIM 标准误在参数很小时（日收益率的 ω ≈ 1.6e-6）错误：ω 的标准误 6.3e-14（Stata 4.5e-7），α、β 的标准误偏小 6%、24% | 算错的数值 | 5 |
| B1 | `sp.var(trend="ct")` 的趋势从估计样本第一期的 1 开始；R `vars` 和 Stata（`exog(trend)`、`trend=_n`）从 p+1 开始，常数项相差 p·β_trend，文档没写 | 约定差异，未说明 | 5 |
| B2 | `sp.periodogram` 不能指定序列的频率（`frequency(x)`），月度数据的谱是 R `spec.pgram`/`mvspec` 的 12 倍，需要手工换算 | 不便 / 文档 | 4 |
| C1 | `VARResult.forecast()` 不接受外生变量的未来值：带 `exog=` 的 VAR 不能预测 | 缺功能 | 5 |
| C2 | 没有分数差分 / ARFIMA（Stata `arfima`，R `arfima`/`fracdiff`），也没有 Whittle 估计与 GPH 回归的现成函数 | 缺功能 | 5 |
| C3 | `sp.arima` 只有精确似然，没有条件平方和（CSS，R `arima(method="CSS")`，Stata `arima, condition`） | 缺功能 | 3 |
| C4 | `sp.periodogram` 的 `spans` 只给修正 Daniell 核，没有普通 Daniell 核（`kernel("daniell", m)`）；没有交叉谱 / 相干（coherence） | 缺功能 | 4 |
| C5 | 没有 ARMA 的 ψ 权重、理论 ACF/PACF（R `ARMAtoMA`、`ARMAacf`）与特征根（`polyroot`）的工具函数 | 缺功能 | 3 |
| C6 | ~~没有简单指数平滑 / Holt–Winters~~ 部分撤销：`sp.ets(model="ANN"/"AAN"/"AAA")` 在 1.47.0 已有（ML 估计初值）；仍没有 R `HoltWinters`、Stata `tssmooth exponential` 的最小二乘口径；`sp.simple_forecast` 只有 mean/naive/snaive/drift | 缺功能 | 3 |
| C7 | 没有 VAR 的多元混成检验（Hosking / `serial.test(type="PT.adjusted")`），只有 LM 检验 | 缺功能 | 5 |
| C8 | 没有 APARCH（Stata `arch, aparch`）、门限 AR（`uTAR`）、Keenan/Tsay 非线性检验 | 缺功能 | 5 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 11 条逐条处理完毕：11 条已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_garch.py`、`tests/test_book_dec05_var.py`、`tests/test_book_dec05_tsmisc.py`、`tests/test_book_dec05_arima.py` 和 `tests/reference_parity/test_book_dec05_arma_utils_parity.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ⚠️ correctness fix。`sp.garch` 的数值差分步长按参数尺度设定，不再有固定的 1e-2 下限。djia AR(1)-t 的 ω 标准误 4.4980e-7，与 Stata `arch, vce(oim)` 的 4.49805e-7 一致；把 y 乘以 100 后标准误按比例不变 |
| B1 | 已修 | 只改文档，数值不变。docstring 写明 `_cons(sp) = _cons(vars) + lags·_trend`，与 R vars 的恒等式成立到 1e-12 |
| B2 | 已修 | `sp.periodogram` 新增 `frequency=`，按 R `spec.pgram` 的口径换算频率、谱和带宽，与 R `spec.pgram`、`spec.ar` 一致到 1e-10 |
| C1 | 已修 | `VARResult.forecast(..., exog=)` 接受未来期的外生变量。点预测与 Stata `fcast compute` 一致，区间与 R `vars::predict(dumvar=)` 一致 |
| C2 | 已修 | 新增 `sp.arfima`（精确 ML 与 Whittle）和 `sp.gph`。对 Stata 18 `arfima` 参数差约 1e-7、SE 差约 1e-6，`arfima y, ar(1)` 的 ll −717.556325658833，d .152675169402503。`sp.gph` 与 `fracdiff::fdGPH` 完全一致（d 0.102640623677251）。Whittle 与 `longmemo::WhittleEst` 差在 1e-4 以内，剩下的差来自 longmemo 的优化器停得早 |
| C3 | 已修 | `sp.arima(method="css")` 对应 R `method="CSS"`，`method="condition"` 对应 Stata `arima, condition`。R `arima(x, c(1,0,1), method="CSS")` 的系数 .407375871658 / .452445249631、ll −214.458659861 一致；Stata 一侧 ll −213.962933723654 一致。季节项、子集滞后、外生变量和预测都对过。原来 `method="css"` 会报错，现在真的做 CSS 估计 |
| C4 | 已修 | `sp.periodogram` 新增 `kernel=`（`"daniell"` 或 `"modified.daniell"`），新增 `sp.cross_spectrum`（交叉谱、平方相干、相位）。三套设置与 R `spec.pgram` 差约 1e-13，例如 `kernel("daniell",4)` 的 df 15.4524680073126，第 57 行相干 0.75199695176513 |
| C5 | 已修 | 新增 `sp.arma_to_ma`、`sp.arma_to_ar`、`sp.arma_acf`（含 PACF）和 `sp.arma_roots`，与 R `ARMAtoMA`、`ARMAacf`、`polyroot` 一致到 1e-12 |
| C6 | 已修 | 新增 `sp.tssmooth`，含按最小二乘估计参数的 exponential、hwinters、shwinters。与 R `HoltWinters` 的起始值差别写在 Notes 里 |
| C7 | 已修 | 新增 `VARResult.portmanteau(lags, adjusted)`。PT.asymptotic 19.55502133284、PT.adjusted 21.38628567548，与 R `serial.test` 一致 |
| C8 | 已修 | `sp.garch(model="aparch")` 与 rugarch apARCH 一致（−1476.752662127518）。新增 `sp.tsay_test`，等于 `TSA::Tsay.test`（22.25，p 5.269e-13）；新增 `sp.keenan_test`，`constant=False` 时等于 `TSA::Keenan.test`（70.85221922769288）。`keenan_test` 默认 `constant=True`，是 Keenan 原文的形式，与 TSA 的差别是有文档的口径差异。门限 AR 不用新函数，`sp.threshold` 用滞后列已与 `tsDyn::setar` 和 `NTS::uTAR(p1=2, p2=2)` 一致到 1e-12（门限 0.28512682315916）；两个区制 AR 阶数不同的情形还不支持 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录在案 |

## A. 算错的数值

1. **A1 `sp.garch` 的标准误在参数很小时出错。** 例 5.7，DJIA 日对数收益率的 AR(1)–GARCH(1,1)，t 分布：
   ```python
   import numpy as np, statspai as sp
   from ss_data import series
   r = np.diff(np.log(series("djia", "Close").to_numpy()))       # 2517 个观测
   g = sp.garch(r, p=1, q=1, ar=1, dist="t")
   g.params        # mu .000813, ar[1] -.05531, omega 1.610e-06, alpha[1] .12444, beta[1] .87001, nu 5.979
   g.std_errors    # mu 1.380e-04, ar[1] .02022, omega 6.32e-14, alpha[1] .01570, beta[1] .01170, nu .7913
   g.gradient_norm # 210.3
   ```
   Stata：
   ```stata
   arch r, ar(1) arch(1) garch(1) distribution(t) vce(oim)
   * omega 1.610e-06 (se 4.498e-07), L.arch .12444 (se .01666), L.garch .87001 (se .01535)
   ```
   估计值与 Stata 一致（相对差 2e-5），标准误不一致：ω 的标准误差了 7 个数量级，α、β 的标准误偏小
   6% 和 24%。把收益率乘以 100（ω 变为 1.6e-2），所有标准误都与 Stata 一致（`ex5_7_pct`）。
   例 5.5（GNP 增长率，ω = 6.2e-5）也受影响，只是轻一些：ω 的标准误 1.7712e-5，Stata 1.7739e-5（0.15%）。
   原因：`garch.py` 的 `_numeric_hessian` 用步长 `h = 1e-4 * max(|θ|, 1e-2)`，ω = 1.6e-6 时
   h = 1e-6，是 ω 本身的 60%，`θ ± 2h` 让条件方差的递推接近 0，二阶差分没有意义。
   建议：步长按参数自身的量级取（例如 `eps**(1/4) * max(|θ|, 1e-8)`，或在 ω 的对数尺度上求 Hessian），
   并在 `gradient_norm` 很大时给出警告。

## B. 约定差异与文档

1. **B1 `sp.var(trend="ct")` 的趋势起点。**
   ```python
   import numpy as np, pandas as pd, statspai as sp
   from ss_data import series
   x = pd.DataFrame({k: series(k).to_numpy() for k in ("cmort", "tempr", "part")})
   sp.var(x, lags=1, trend="ct").params["cmort:_cons"]     # 73.2128
   x["trend"] = np.arange(1.0, len(x) + 1)
   sp.var(x, ["cmort", "tempr", "part"], lags=1, trend="c", exog=["trend"]).params["cmort:_cons"]  # 73.2273
   ```
   R `vars::VAR(x, p=1, type="both")` 和 Stata `var cmort tempr part, lags(1) exog(trend)`（`trend = _n`）
   都给 73.2273（书上的数）；VAR(2) 是 56.0766 对 56.0987。`var.py` 第 661 行用
   `np.arange(1, T + 1)` 在估计样本上（去掉前 p 期之后）构造趋势，所以常数项差 p·β_trend，其余系数与
   标准误相同。不是错误，但文档只写"constant + trend"，没有说趋势从哪里开始。建议在文档中写明，或
   改为与 `vars` 一致（第 t 期取 t）。

2. **B2 `sp.periodogram` 没有频率参数。** R 的 `mvspec`/`spec.pgram` 把谱除以 `frequency(x)`，频率乘以它；
   `sp.periodogram` 读的是数组，等于频率为 1。ENSO（月度）上 StatsPAI 的谱是 R 的 12 倍
   （第 18 个频率：3.2182 对 0.2682）。其余都一致：去趋势、补零到 `nextn`、频率 0 用邻点平均、修正 Daniell
   核循环平滑、自由度（例 4.15、4.18、4.19、4.21 全部 ✅，见 `ch04_spectral.py`）。建议加
   `frequency=` 参数，或接受带频率的序列。

## C. 缺功能

1. **C1 `VARResult.forecast()` 不能带外生变量。** 签名是 `forecast(steps, alpha, *, sigma_df, param_uncertainty)`，
   没有外生变量的未来值。B1 的变通办法（把趋势作为外生变量）因此不能用于预测，例 5.11 的预测只能用
   `trend="ct"` 的拟合（同一个模型的另一种写法）。Stata 的 `fcast compute` 读取数据中外生变量的未来值
   （但它在有外生变量时不给渐近标准误，do 文件用 VMA 权重自己算）。

2. **C2 ARFIMA。** 例 5.1、5.2（`arfima(log(varve))`）没法做，Stata 有 `arfima`。例 5.3 的 Whittle 估计
   （`optim` 最大化 Whittle 似然）也没有对应函数；对数周期图回归（GPH）可以用 `sp.periodogram` + `sp.regress`
   手工完成（`ex5_3_gph`，与 Stata 一致）。

3. **C3 CSS 估计。** 例 3.32 用 Gauss–Newton 条件最小二乘估计 MA(1)；`sp.arima` 只有精确似然
   （`method` 只有 `statespace` 等）。Stata 有 `arima, condition`，R 有 `method="CSS"`。

4. **C4 普通 Daniell 核与相干。** 例 4.16（`kernel("daniell", 4)`）和例 4.25（`kernel("daniell", 9)` 下 SOI 与
   Recruitment 的平方相干）没法做：`spans` 总是生成修正 Daniell 核（`_daniell_kernel` 首尾权重减半），
   也没有双变量的交叉谱、相干、相位。

5. **C5 ARMA 工具函数。** 例 3.8–3.15、4.9（ψ 权重、理论 ACF/PACF、AR 多项式的根与周期）没有对应函数
   （R `ARMAtoMA`、`ARMAacf`、`polyroot`）。

6. **C6 指数平滑。** 例 3.38 的 `HoltWinters(x, beta=FALSE, gamma=FALSE)`（简单指数平滑）没法做，见
   Becketti 汇总的 C4。

7. **C7 VAR 多元混成检验。** 例 5.11 的 `serial.test(fit, lags.pt=12, type="PT.adjusted")`（R 给 162.35，
   df 90）没有对应；脚本改用 `.lm_test()`（与 Stata `varlmar` 一致）。Stata 也没有这个检验。

8. **C8 其他非线性模型。** 例 5.6 的 Keenan、Tsay 非线性检验，例 5.8 的 APARCH（Stata 有
   `arch, aparch`），例 5.9 结尾的 `uTAR` 门限 AR 估计，都没有对应函数。

## 不是 StatsPAI 的问题（记录在案）

- **Stata `arima` 收敛到不可逆的 MA 根。** 例 3.39 的 ARIMA(1,1,1) 和例 3.45 的季节 ARIMA：Stata 用
  Newton–Raphson（`technique(nr)`）从它自己的初值出发，分别收敛到 θ = −1.129 ≈ −1/0.886 和
  Θ = −1.155 ≈ −1/0.866（σ 相应缩小）。从 Stata 默认优化器的解出发再用 NR 收紧，就得到可逆的解，
  与 StatsPAI 一致。
- **Stata `mswitch` 停在较低的局部极大。** 例 6.19（流感死亡率差分的两状态切换 AR(2)）：Stata 从默认初值
  得到对数似然 160.90；`sp.mswitch` 的 5 组初值到达两个极大，取较高的 225.19。Stata 从其附近出发也到达
  225.1904，所有估计与标准误一致。
- **Stata 默认 float。** `generate`/`predict` 不加 `double` 时，趋势变量（1970 前后的年份）和残差只有
  7 位有效数字，残差的 ACF 差到 1e-6；do 文件已全部改为 `double`。
- **书上的数与这里不同的地方。** 例 4.15、4.18、4.19 书中用 `mvspec(..., lowess=TRUE)`（lowess 去趋势），
  这里与 Stata 都去直线趋势（例 4.15 第 18 个频率 0.2682，书 0.2741）。例 5.5、5.7 书中用 fGarch，它的
  方差递推初值、AR 部分的条件化与 Stata `arch` 不同，估计略有差别；StatsPAI 的 `presample="stata"` 与 Stata 一致。
