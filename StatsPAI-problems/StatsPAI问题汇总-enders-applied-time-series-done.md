# StatsPAI 问题汇总 — Enders《Applied Econometric Time Series》（第 4 版，2015）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  另用 StatsPAI main（2026-12-08，commit 5f4db8efc，装在临时环境）重跑了 A1、B1、B3、C1：A1、B3、C1 在 main 已修好，B2 在 main 有 `n_used`；B1 仍在（文档写明是设计如此）。下文每条注明 main 上的状态。
- 范围：作者 RATS 程序 `AETS4pNNN.RPF`（第 2–7 章，共 40 个，其中 7 个只有模拟作图）。脚本在
  [`books/enders-applied-time-series/`](../books/enders-applied-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/enders-applied-time-series/parity/PARITY.md)（272 项：261 ✅ · 6 ⚠️ · 5 ❌）。
- 复现数据：`frame(...)` 来自 `books/enders-applied-time-series/aets_data.py`（从 time-series.net 下载 25 个
  Excel 文件到 `~/.cache/aets-data`，并写出 Stata 用的 CSV）。
- 例题编号带 RATS 程序的页码：`sec3_158_tarch_t` 是 `AETS4p158.RPF` 中的 t 分布 TARCH。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch(vce="oim")` 在日对数收益（未乘 100，ω≈1.3e-7）上标准误偏差：ω 的 SE 5.31e-8 vs Stata 6.21e-8（差 15%），β 0.004123 vs 0.004457（8%），无任何警告；收益乘 100 后与 Stata 完全一致（main 已修） | 算错的标准误 | 3 |
| B1 | `sp.garch(model="gjr")` 强制 `alpha >= 0`：Stata 无约束最大值 alpha = −0.022、对数似然 −4524.62；StatsPAI 停在边界 alpha = 0、−4528.10（有边界警告，但没有放开约束的选项） | 约束导致的不同极大值 | 3 |
| B2 | `sp.arima` 有差分时 `result.n` 是差分前的 212，Stata `e(N)` 是差分后进入似然的 207（main 有 `n_used`） | 约定差异 | 2 |
| B3 | `sp.arima` 对利差的 AR(7) 报 `ConvergenceWarning`（"optimiser did not report convergence"），但估计与 Stata 一致到 1e-6（main 已修） | 误报警告 | 2 |
| C1 | `sp.arima` 1.47.0 不能拟合子集 ARMA（Stata `ar(1 2 7)`、`ma(1 7)`），书中有 5 个这样的模型（main 已支持） | 缺功能 | 2, 3 |
| C2 | `sp.garch` 的均值方程只有 AR 项，没有 MA 项（Stata `arch, ma()`），也不能放任意回归元（RATS `regressors`、Stata `arch y x1 x2`） | 缺功能 | 3 |
| C3 | `sp.garch` 没有 IGARCH（RATS `i=drift`；Stata 用约束 `arch + garch = 1`） | 缺功能 | 3 |
| C4 | `sp.garch` 没有方差方程回归元（RATS `xregressors` 的加性哑变量；Stata `het()` 为乘性） | 缺功能 | 3 |
| C5 | 没有多元 GARCH（CCC、DCC、对角 VECH、BEKK；Stata `mgarch ccc/dcc/dvech`）及波动率脉冲响应 | 缺功能 | 3 |
| C6 | 没有门限回归 / TAR（RATS `@threshtest`、Stata `threshold`）：书中 6 处门限搜索只能用 `sp.regress` 网格手写 | 缺功能 | 7 |
| C7 | 没有 HEGY 季节单位根检验（RATS `@hegyqnew`；R `uroot::hegy.test`；Stata SSC `hegy4`） | 缺功能 | 2, 4 |
| C8 | 没有带有理分布滞后的传递函数模型（RATS `boxjenk(inputs=)`；R `TSA::arimax(xtransf=)`） | 缺功能 | 5 |
| D1 | `sp.regress(...).residuals` 是方法，`sp.arima(...).residuals` 是属性；`sp.pwcorr` 默认返回字符串而不是表 | 不便 | 2, 6 |
| 不是 StatsPAI 的问题 | Stata `svar` 默认收敛准则停得早；`enders_granger.xls` 与程序不符 | 记录备查 | 5, 7 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 13 条逐条处理完毕：2 条已修，6 条此前已修，1 条不是问题，4 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_garch.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | 主分支在未乘 100 的日对数收益上 omega SE 6.20928e-08、alpha .0041520、beta .0044573，与 Stata 一致 |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增可选的 `constraints="positive_variance"`，不再限制 alpha 的符号。NYSE 的 `ar=2, dist="t", model="gjr"`：ll −4524.6220895，alpha（= arch + tarch）−0.02206，与 Stata `arch y, ar(1/2) arch(1) tarch(1) garch(1) distribution(t)`（ll −4524.62208956）一致。默认不变 |
| B2 | 此前已修 | 主分支有 `n_used`（差分后进入似然的观测数，207，对应 Stata `e(N)`），`n` 仍是 212 |
| B3 | 此前已修 | 主分支对利差 AR(7) 不再误报收敛警告，ll −133.738273 |
| C1 | 此前已修 | 主分支 `sp.arima(order=([1,2,7],0,0))` 可拟合子集 ARMA，ll −142.4710162812，与 Stata 一致 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | MA 项主分支已有（`ma=`）。本轮新增 `exog=`，均值方程可以放任意回归元，`mean=False` 对应 Stata `noconstant`。模拟数据上与 Stata `arch y x1 x2, ma(1) arch(1) garch(1)` 等三个模型一致（估计差 5e-4 以内，SE 差 2e-3 以内） |
| C3 | 此前已修 | 主分支有 `sp.garch(model="igarch")` |
| C4 | 未做 | 新功能（方差方程回归元），留待后续一轮 |
| C5 | 未做 | 新功能（多元 GARCH 与波动率脉冲响应），留待后续一轮 |
| C6 | 此前已修 | 报告的说法不对：`sp.threshold` 1.47.0 已有，带网格搜索、`trim=`、门限置信区间和 `n_boot=` 的线性 bootstrap 检验，可以用滞后列作门限变量 |
| C7 | 未做 | 新功能，留待后续。HEGY 需要 `uroot` 的响应面 p 值（GPL 源码）或自己做模拟，这一轮没有做 |
| C8 | 未做 | 新功能（有理分布滞后的传递函数模型），留待后续一轮 |
| D1 | 不是问题 | 有意的接口。`sp.regress` 的 `residuals` 是方法，误当数据用时立即报 `TypeError`；`sp.pwcorr` 默认像 Stata 一样显示文本，`output="dataframe"` 返回表，文档已写明 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的标准误

1. **A1 GARCH(1,1) 的 OIM 标准误依赖数据尺度。** 书中 3.169 页，三种汇率的日对数收益：
   ```python
   import numpy as np, statspai as sp
   from aets_data import frame
   fx = frame("exrates_daily")
   d = np.log(fx.euro).diff().dropna().to_numpy()
   g = sp.garch(d, vce="oim")
   g.std_errors   # mu 1.0022e-04, omega 5.3059e-08, alpha 0.0040992, beta 0.0041230
   g = sp.garch(100 * d, vce="oim")
   g.std_errors   # omega 6.2093e-04, alpha 0.0041520, beta 0.0044573  (= Stata, 换算尺度后)
   ```
   Stata：`arch deuro, arch(1) garch(1) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) vce(oim)`
   给出 omega 6.2095e-08、alpha .0041521、beta .0044573。估计值和对数似然（12270.92099）两边一致，只有标准误错。
   英镑差 10%，瑞郎差 6%。怀疑原因：数值 Hessian 的差分步长按绝对量取，ω 只有 1e-7 量级时步长相对过大
   （Tsay 报告 A3 同源）。
   **main 上已修好**：差分步长改为相对参数尺度，main 的 ω SE 为 6.20928e-08、α .0041520、β .0044573，与 Stata 一致；仍建议在 1.47 用户的发布说明里点名。

## B. 约束、约定与警告

1. **B1 GJR 的 `alpha >= 0` 约束。** 书中 3.158 页，NYSE 收益的 AR(2)-TARCH(1,1)-t：
   ```python
   ny = frame("nyse_returns"); r = ny.rate.dropna().to_numpy()
   g = sp.garch(r, ar=2, dist="t", model="gjr", vce="oim")
   g.log_likelihood   # -4528.0987；alpha[1] = 4.5e-17（边界），gamma 0.1361，beta 0.9216
   ```
   Stata：`arch rate, ar(1/2) arch(1) tarch(1) garch(1) distribution(t) technique(nr) ...` 对数似然
   −4524.6221，arch + tarch = −0.02206（SE .00728），−tarch = 0.15273，garch 0.93426。
   StatsPAI 发出了 "alpha[1] is on the boundary" 的 RuntimeWarning，所以不算静默；但用户无法得到 Stata / RATS
   的无约束解（负的 alpha 在 alpha + gamma > 0 时方差仍为正）。建议提供放开非负约束的选项（例如只要求
   `alpha + gamma >= 0` 与 `alpha >= 0` 二选一），或在警告里给出无约束解的对数似然。
   **main 上仍如此**：main 的 docstring 写明 `'gjr'` 要求 `alpha >= 0`，Stata 的估计有 `arch + tarch < 0` 时停在 alpha = 0 并警告；main 上对数似然同样是 −4528.0987。

2. **B2 差分 ARIMA 的样本量。** 书中 2.98 页 M1 的 ARIMA(1,1,0)×(0,1,1)₄：
   `sp.arima(lx, order=(1,1,0), seasonal_order=(0,1,1,4), trend="n", vce="oim").n` 为 212，Stata
   `arima lx, arima(1,1,0) sarima(0,1,1,4) noconstant` 的 `e(N)` 为 207；估计、标准误、对数似然（634.5638）一致。
   **main 上已处理**：`ARIMAResult.n_used` 给出差分后的样本量（与 Stata `e(N)` 相同），`n` 仍是原序列长度。

3. **B3 误报不收敛。** 书中 2.88 页利差的 AR(7)（1961Q4 起，205 个观测）：
   `sp.arima(y, order=(7,0,0), trend="c", vce="oim")` 发 `ConvergenceWarning: the optimiser did not report convergence
   for ARIMA(7, 0, 0)`，但系数与 Stata `arima y if t >= 8, ar(1/7)` 一致到 1e-6，对数似然 −133.738273 相同。
   50 次滚动预测中的每次重估也都发这个警告。
   **main 上已修好**：同一调用不再发警告，对数似然仍为 −133.738273。

## C. 缺功能

1. **C1 子集 ARMA。** 书中的 AR(1,2,7)、ARMA(2,(1,7))（利差，2.88、3.136 页）、油价的 AR(1,3)、MA(1,3)、
   ARMA(1,(3))（3.134 页）。本书用 statsmodels `SARIMAX` 代替，与 Stata 一致。（AR(1)+MA(12)、AR(2)+MA(16)
   这种只有一个高阶 MA 项的模型可以写成季节 MA(1)，已用 `sp.arima` 拟合。）
   **main 上已支持**：`sp.arima(y, order=([1, 2, 7], 0, 0))` 可以运行（对数似然 −144.680）；1.47.0 报 `TypeError: int() argument must be ... not 'list'`。
2. **C2 GARCH 均值方程。** 油价的 MA(1)-GARCH(1,1)（以及 t 分布、IGARCH、GARCH-M、EGARCH 各变体）和利差的
   ARMA(2,(1,7))-GARCH 都无法拟合。RATS 的 `garch(regressors) ; # constant y{1 2}` 把滞后收益当回归元，
   `sp.garch(ar=2)` 只能写成 AR 扰动（同一模型，常数项含义和前两个观测的处理不同），本书按后者与 Stata
   `arch, ar(1/2)` 对照。
3. **C3 IGARCH。** NYSE 的 IGARCH(1,1)-t（书中选定的模型）及其标准化残差上的杠杆效应检验都未复现。
   main 的 `model` 仍只有 `garch` / `gjr` / `egarch`；只有当似然越过平稳边界时才自动停在 Σα + Σβ = 1（并警告），
   不能主动指定 IGARCH。
4. **C4 方差回归元。** GDP 增长率的 ARCH(1) 方差中含 1984 年结构断点哑变量（3.135 页）。
5. **C5 多元 GARCH。** 欧元、英镑、瑞郎的 CCC、DCC、对角 VECH、BEKK（3.169 页）和 BEKK 的波动率脉冲响应
   （3.173 页）。
6. **C6 门限回归。** `@threshtest`（Hansen 门限检验，含自助法 p 值）用在 y_break、失业率、泰勒规则、恐怖袭击
   伤亡四个例子。本书用 `sp.regress` 在排序后的门限值网格上手写搜索，与 Stata `regress` 网格一致；但
   StatsPAI 本身没有 `threshold` 命令，也没有门限效应的自助法检验。
7. **C7 HEGY。** M1 季节单位根（2.98、4.226 页）只能手写 HEGY 回归。
8. **C8 传递函数。** 意大利旅游份额对恐怖袭击的 (0,2,1)、(1,1,1) 等传递函数（5.277 页）。

## D. 不便

1. **D1** `EconometricResults.residuals` 是方法（`r.residuals()`），`ARIMAResult.residuals` 是数组属性，写通用
   代码时容易出错；`sp.pwcorr(df)` 默认返回排版好的字符串，取相关系数要另找参数。

## 不是 StatsPAI 的问题

1. **Stata `svar` 默认停得早。** 5.323 页的过度识别 SVAR（B 模型）：Stata 默认收敛准则下对数似然
   2332.80333977，比 `sp.svar` 的 2332.80333992 低 1.5e-7，B[4,1]–B[4,3] 相对差 3e-4；加上
   `nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-16)` 后 Stata 与 StatsPAI 一致到 1e-8。do-file 已加紧准则。
2. **数据不符。** 网站上的 `enders_granger.xls` 是 1979–2002 年的月度利率，而 464 页的程序读 1958Q1–1994Q1
   的季度 `r_short`、`r_10`，该例无法复现。`terrorism.xls` 有 164 个季度（1970Q1 起），309 页程序的日历从
   1970Q4 开始；本书按文件的日期取 1979Q4 为第 40 个观测。
3. **RATS 与精确极大似然。** RATS `boxjenk` 默认条件最小二乘，书中表格的 ARMA 系数与 StatsPAI/Stata 的精确
   ML 在第三位小数上不同，属估计方法不同，不是错误。
