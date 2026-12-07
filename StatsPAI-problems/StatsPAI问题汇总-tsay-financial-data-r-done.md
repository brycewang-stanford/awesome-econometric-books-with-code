# StatsPAI 问题汇总 — Tsay《An Introduction to Analysis of Financial Data with R》（2012）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面（那里只有常数项命名统一、
  IV 系数顺序、`sp.ologit`/`sp.oprobit` 等结果对象的调整，与本书无关）。也查了 StatsPAI 主分支源码
  （`da3360381`）：`GARCHResult` 仍没有协方差矩阵，`sp.arima` 仍只接受整数阶数，`sp.garch` 的
  `model` 仍只有 `garch` / `gjr` / `egarch`。
- 范围：作者 R 脚本 `ch1rscripts.txt`–`ch7rscripts.txt`（第 3 章没有脚本）。脚本在
  [`books/tsay-financial-data-r/`](../books/tsay-financial-data-r/)，逐例报告见
  [`parity/PARITY.md`](../books/tsay-financial-data-r/parity/PARITY.md)（86 ✅ · 11 ⚠️ · 8 ❌）。
- 复现数据：`read(...)` 来自 `books/tsay-financial-data-r/ts_data.py`（从 Tsay 的芝加哥大学主页下载
  各章数据到 `~/.cache/tsay-data`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch` 停在较低的局部极大值：CSCO 日收益 GARCH(1,1) 对数似然 5867.340，Stata 5868.173（α 0.082 vs 0.030，β 0.895 vs 0.962） | 算错的数值 | 5 |
| A2 | `sp.garch` 强制 `alpha + beta < 1`：Stata 的最大值在 1.0005 时，StatsPAI 停在边界上一个差得多的点（对数似然 −1270.14 vs −1263.07；t 分布 −1250.75 vs −1245.81），没有任何警告 | 算错的数值 / 未说明的约束 | 5 |
| A3 | `sp.garch(vce="oim")` 在 ω 很小时（1.9e-6）给出 ω 的标准误 6e-14（Stata 7.7e-7）：数值 Hessian 的差分步长 1e-7 大于 ω 本身 | 算错的标准误 | 7 |
| B1 | `sp.arima` 在外生变量尺度很大时（时间趋势 1…14661）提前停止：趋势系数差 0.5%（似然在该方向很平，差 7.7e-6），无警告 | 优化未收敛（静默） | 2 |
| B2 | `sp.arima` 有差分（`d>0` 或 `D>0`）时 `result.n` 是差分前的观测数（107），Stata `e(N)` 与 R 都是差分后实际进入似然的观测数（102） | 约定差异，未说明 | 2 |
| B3 | `sp.arima` 对航空模型 ARIMA(0,1,1)×(0,1,1)₄ 和回测中的 AR(3) 报 `ConvergenceWarning`（"optimiser did not report convergence"），但估计与 Stata 一致到 2e-7 | 误报警告 | 2, 5 |
| C1 | `sp.arima` 不能拟合子集 ARMA（Stata `ar(1 3)`、`ma(1 3 9)`；R `fixed=`），书中有 4 个这样的模型 | 缺功能 | 2 |
| C2 | `GARCHResult` 没有系数协方差矩阵（`vcov` / `cov_params`），GJR 的 `alpha + gamma`、持续性 `alpha + beta` 等无法做 `lincom` 式的推断 | 缺功能 | 4, 5 |
| C3 | `sp.garch` 没有 IGARCH / RiskMetrics（`alpha + beta = 1`、可无截距）、APARCH、NGARCH，也不能对参数加约束；没有偏 t 分布（fGarch `sstd`） | 缺功能 | 4, 5, 7 |
| C4 | 没有极值理论工具：Hill 估计量、GEV（分块极大值）、GPD / 超阈值（POT）及其 VaR/ES、极值指数 | 缺功能 | 7 |
| C5 | 没有 ACD（自回归条件持续期）模型，高频持续期只能做到 `lm(log(dt) ~ f1 + f1^2)` | 缺功能 | 6 |
| C6 | `GARCHResult.value_at_risk()` 只给一步 VaR，不给期望损失（ES），也没有多步（h 日收益）的 VaR | 不便 | 7 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 12 条逐条处理完毕：11 条已修，1 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_garch.py` 和 `tests/test_book_dec05_arima.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ⚠️ 数值变化。`sp.garch` 增加了起点并放低 ω 的起始下限。CSCO 对数似然 5868.17285、α .030336、β .962416，与 Stata 一致 |
| A2 | 已修 | ⚠️ 数值变化。估计贴近平稳性边界时，`sp.garch` 在边界 α + γ/2 + β = 1 上求约束最优，发 `RuntimeWarning` 并写入 `result.diagnostics`，标准误按约束模型计算。petro AR(3) 对数似然 −1263.0712、t 分布 −1246.28346，与 Stata `arch, constraints()` 一致。平稳性约束本身保留，所以与 Stata 不加约束、越过 1 的解不同 |
| A3 | 已修 | ⚠️ correctness fix。数值差分步长按参数尺度设定，ibm t 分布的 ω 标准误 7.7262e-7（Stata 7.72492e-7），差别来自 Stata 的停止点 |
| B1 | 已修 | ⚠️ 数值变化。默认路径下尺度过大或过小的回归元先标准化再搜索，最后换算回去。趋势系数 −7.2037e-09，与 Stata 一致 |
| B2 | 已修 | `result.n` 不变（预测索引要用它），新增 `n_used`（差分后的观测数，对应 Stata `e(N)`），`summary()` 显示 "n : 107 (102 after differencing)"。AIC / BIC 本来就用 `n_used` |
| B3 | 已修 | 优化器报失败时先检查中心差分梯度，梯度已足够小就不再发 `ConvergenceWarning`；真正不收敛仍会告警 |
| C1 | 已修 | `sp.arima(order=([1, 3], 0, [1, 3, 9]))` 可以拟合子集 ARMA。对数似然 −425.8958432801，Stata `ar(1 3) ma(1 3 9)` 为 −425.8958435889，系数一致到 1e-4 |
| C2 | 此前已修 | `GARCHResult.vcov` 已存在 |
| C3 | 已修 | `sp.garch` 新增 `model=` 取 igarch、aparch、tgarch、ngarch，`dist="skewt"` 和 `fixed=`。IGARCH 与 Stata `arch` 加约束一致（ll −1498.994629973358），无均值时与 Tsay 的 `Igarch` 一致（−1507.74032442982）；RiskMetrics 用 `model="igarch", mean=False, fixed={"omega": 0}`，复现 Tsay 的 `RMfit`（λ .9099778）。APARCH、TGARCH、NGARCH 与 rugarch / fGarch 一致；偏 t 密度与 fGarch `dsstd` 一致到 1e-12，sGARCH-sstd 的 ll −1909.223267 与 rugarch 相同 |
| C4 | 已修 | 新增 `sp.hill`、`sp.gev_fit`（含 `.return_level` 和 Tsay `evtVaR` 的 `.value_at_risk`）、`sp.gpd_fit` 和 `sp.extremal_index`。Hill 在 IBM 数据上复现 Tsay 的 `Hill.R`（0.3800632，SE 0.0362376），`convention="evir"` 与 `evir::hill` 一致；GPD 与 Stata `mlexp` 一致（xi .0943871038，ll 287.852763054）；极值指数与 `evd::exi` 一致（0.72、0.8947368、0.9633109）。evir 的 GEV / GPD 停得早，sigma 的 SE 差 18%，所以 GEV 对照的是推到紧最优点的 R 结果 |
| C5 | 已修 | 新增 `sp.acd`，新息可取指数、Weibull 和广义 gamma。与 Tsay 的 `acd.r` 一致，指数 −1614.64271709784、Weibull −1559.464704734085、广义 gamma −1559.069383656228，SE 差 0.1% 以内。`presample="acdm"` 与 R `ACDm::acdFit` 一致（−1615.571108） |
| C6 | 已修 | `value_at_risk()` 新增 `horizon=`，新增 `expected_shortfall()`（正态与标准化 t）。t 分布 0.99 下 VaR .0195487930、ES .0254204455，与 R `RMeasure` 一致到 1e-10。默认调用结果不变 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 GARCH(1,1) 停在较低的局部极大值。** 书中 5.2 节：
   ```python
   import numpy as np, statspai as sp
   from ts_data import read
   c2c = read("d-c2c-0110"); csco = np.log(c2c.CSCO.to_numpy() + 1)
   g = sp.garch(csco, vce="oim")
   g.log_likelihood   # 5867.3402
   g.params           # mu 3.224e-04, omega 1.558e-05, alpha 0.08230, beta 0.89473
   ```
   Stata：
   ```stata
   arch csco, arch(1) garch(1) technique(nr) vce(oim)
   * log likelihood 5868.1729；_cons 2.830e-04, ARCH:_cons 4.114e-06, L.arch .030337, L.garch .962415
   ```
   Stata 的解在 StatsPAI 的可行域内（α + β = 0.9927 < 1），对数似然高 0.83，所以 StatsPAI 的结果不是
   最大似然估计；`gradient_norm` 只有 1.6e-8，也没有警告。由它算出的时变相关系数（`sec5_2_cor`）
   随之不同。同一章 CAT、CSCO+CAT、CSCO−CAT 等其余 6 个 GARCH(1,1) 两边一致。
   推测：起始值网格（`_start`）没有覆盖 α 小、β 接近 1 的区域，局部优化从较差的起点收敛到另一个
   局部极大值。建议增加起始点（例如 α = 0.03、β = 0.96），或多起点后取似然最大者。

2. **A2 平稳性约束导致停在边界上的差点。** 书中 5.4 节汽油价格的 AR(3)–GARCH(1,1)（无均值）：
   ```python
   cprice = np.diff(read("w-petroprice").US.to_numpy())
   adjcp = cprice[10:716] - 0.0983 * cprice[5:711] - 0.1152 * cprice[0:706]
   g = sp.garch(adjcp, ar=3, mean=False, vce="oim")
   g.log_likelihood   # -1270.1443
   g.params           # ar 0.3289 -0.0958 0.0301, omega 0.0481, alpha 0.1674, beta 0.8326（α+β = 1.0000）
   ```
   Stata：
   ```stata
   arch adjcp, ar(1/3) arch(1) garch(1) noconstant technique(nr) vce(oim)
   * log likelihood -1263.0691；ar .3234 -.0925 .0406，ARCH:_cons .01683，L.arch .09022，L.garch .91028
   ```
   Stata 的最大值 α + β = 1.0005，在 `_feasible()` 要求的 `alpha + beta < 1` 之外。StatsPAI 停在
   α + β = 1 的边界上，但并不是边界上的最好点：Stata 加约束 `constraint 1 [ARCH]L.arch +
   [ARCH]L.garch = 0.9999` 后对数似然为 −1263.072，比 StatsPAI 高 7.1。t 分布版本同样（−1250.75 vs −1245.81）。`summary()` 显示 Persistence 1.0000，但
   没有警告说约束起作用。
   建议：要么像 Stata / R 一样不强制平稳性（只要求方差为正），要么在约束起作用时给出警告并在
   边界上继续优化。

3. **A3 ω 很小时 ω 的标准误错误。** 书中 7.3 节，IBM 日损失的 GARCH(1,1)–t：
   ```python
   xt = -np.log(read("d-ibm-0110")["return"].to_numpy() + 1)
   g = sp.garch(xt, dist="t", vce="oim")
   g.params["omega"], g.std_errors["omega"]   # 1.9223e-06, 6.3e-14
   ```
   Stata `arch xt, arch(1) garch(1) distribution(t) vce(oim)`：ARCH:_cons = 1.9224e-06，标准误 7.727e-07。
   其余参数和标准误一致（对数似然同为 7218.6896）。推测原因在 `garch.py` 的 `_hess`：差分步长
   `h = 1e-5 * max(|θ_i|, 1e-2)`，对 ω 是 1e-7，比 ω 本身大 50 倍，中心差分跨过 ω < 0。建议步长
   用 `1e-5 * |θ_i|`（或对 ω 取对数参数化后再变回）。

## B. 静默行为 / 约定差异

1. **B1 `sp.arima` 在尺度很大的外生变量下提前停止。** 书中 2.6 节：S&P 500 日对数指数的一阶差分对
   AR(2) 加线性时间趋势回归。
   ```python
   import numpy as np, pandas as pd, statspai as sp
   from ts_data import read
   sp5 = np.log(read("d-sp55008").close.to_numpy()); dsp5 = np.diff(sp5)
   tdx = np.arange(1, len(dsp5) + 1, dtype=float)            # 1 ... 14661
   r = sp.arima(dsp5, order=(2, 0, 0), exog=pd.DataFrame({"tdx": tdx}), vce="oim")
   r.params   # tdx -7.1663e-09, const 3.5127e-04, ar1 0.072145, ar2 -0.038665
   r = sp.arima(dsp5, order=(2, 0, 0), exog=pd.DataFrame({"tdx": tdx / 1000}), vce="oim")
   r.params   # tdx -7.2037e-06（即 -7.2037e-09 × 1000）, const 3.5166e-04, ar1 0.072139, ar2 -0.038688
   ```
   Stata：
   ```stata
   arima dsp5 tdx, ar(1/2) technique(nr) nrtolerance(1e-7) tolerance(1e-12) vce(oim)
   * tdx -7.2037e-09, _cons 3.5166e-04, ar1 .0721389, ar2 -.0386882
   ```
   把趋势除以 1000 后 StatsPAI 与 Stata 完全一致，说明原尺度下是优化器停得太早（`tdx` 的尺度
   与其他参数相差 10^8），不是模型不同。对数似然只低 7.7e-6（48286.954430 vs 48286.954438），
   但趋势系数差 0.5%、常数差 0.1%；没有任何不收敛的警告。
   推测：优化器的收敛判据是参数步长或梯度的绝对值，没有按参数尺度归一化。建议在估计前对外生变量
   做标准化、估计后再换回原尺度（Stata `arima` 内部也会这样做），或在收敛后检查梯度并给出警告。

2. **B2 有差分时 `result.n` 与 Stata / R 的观测数不同。** 书中 2.8 节可口可乐季度每股收益的
   航空模型：
   ```python
   ko = sp.arima(koeps, order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
   ko.n    # 107
   ```
   Stata `arima koeps, arima(0,1,1) sarima(0,1,1,4) noconstant`：`e(N)` = 102；R `arima()` 的
   `nobs` 也是 102。系数、标准误、σ 都一致，只有观测数不同。`sp.arima(vix, order=(0,1,1))` 同样
   给 496（Stata 495）。建议 `n` 报告进入似然的观测数（差分后），或在文档里写明，并另给
   `n_used`。

3. **B3 收敛警告误报。** 书中 2.8 节：
   ```python
   ko = sp.arima(koeps, order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
   # ConvergenceWarning: arima: the optimiser did not report convergence for ARIMA(0, 1, 1)x(0, 1, 1, 4);
   # the estimates may not be the maximum likelihood ones.
   ```
   系数 −0.42092 / −0.80994、σ 与标准误都与 Stata `arima koeps, arima(0,1,1) sarima(0,1,1,4)
   noconstant` 一致到 2e-7。第 5 章回测（`sp.arima(adjcp[:n], order=(3,0,0), trend="n")`，56 次拟合）
   也有一次同样的警告，回测的 RMSE/MAE 与 Stata 完全一致。推测：底层优化器的 `converged` 标志
   在已到达最大值、但最后一步线搜索未满足精度时为 False；建议改用梯度范数判断后再发警告。

## C. 缺功能

1. **C1 子集 ARMA。** `sp.arima(y, order=([1, 3], 0, 0))` 抛出 `TypeError`。书中 2.4 节的 AR(1,3)、
   2.5 节的 MA(1,3,9)（全样本和前 986 个观测两次）都要用 statsmodels `SARIMAX` 代替（`order` 接受
   滞后列表）；Stata 写作 `arima y, ar(1 3)`、`arima y, ma(1 3 9)`。建议 `order` 的 p、q 接受滞后
   列表，或增加 R 式的 `fixed=`。

2. **C2 `GARCHResult` 没有协方差矩阵。** `sp.garch(eu, model="gjr")` 的参数化是
   `alpha + gamma·1[e<0]`；Stata `arch, tarch()` 的阈值项写在正冲击上，对照时需要
   `alpha = arch + tarch`，其标准误要用 `lincom [ARCH]L.arch + [ARCH]L.tarch`。StatsPAI 一侧只有
   `std_errors`，无法计算 `alpha + gamma`、`alpha + beta`（持续性）或 EGARCH 半衰期的标准误。建议
   像 `sp.regress` 一样提供 `vcov`（或 `cov_params()`）。

3. **C3 GARCH 族不全。** 书中第 4 章的 IGARCH（`Igarch.R`）、APARCH（fGarch `aparch`）、NGARCH
   （`Ngarch.R`），第 7 章的 RiskMetrics（`RMfit.R`：无漂移的 IGARCH(1,1)），第 4、5 章的偏 t 分布
   （`cond.dist="sstd"`）都做不了。`sp.garch` 不能约束 `alpha + beta = 1`，也没有 `dist="skewt"`。
   （Stata 同样没有偏 t；IGARCH 可以用 `constraint` 实现。）

4. **C4 极值理论。** 第 7 章的 Hill 估计量（`Hill.R`、`evir::hill`）、GEV 分块极大值（`evir::gev`、
   `rlevel.gev`）、超阈值 / GPD（`evir::pot`、`gpd`、`riskmeasures`）和极值指数（`exindex`）在 StatsPAI
   里都没有对应函数。这一节是用极值理论算 VaR/ES 的核心内容。

5. **C5 ACD 模型。** 第 6 章用 `acd.R` 拟合指数 / Weibull 分布的 ACD(1,1)、ACD(1,2)，StatsPAI 没有
   持续期模型（Stata 也没有）。

6. **C6 VaR 工具。** `GARCHResult.value_at_risk(alpha)` 只返回一步 VaR。书中 `RMeasure.R` 同时给
   VaR 和 ES，并对 15 日收益（均值求和、方差为各步预测方差之和）计算 VaR/ES；这里都要用
   `forecast(h)` 和正态 / 标准化 t 分布的公式手算。建议增加 `expected_shortfall()` 和
   `horizon=` 参数。

## 不是 StatsPAI 的问题

- **与书中数字的差异来自 R。** fGarch 的方差递推起点与 Stata `arch`（`sp.garch` 默认
  `presample="stata"` 跟随 Stata）不同，所以书中的 GARCH 估计在第三、四位小数上不同；R 的
  `arima` 用 CSS-ML，结果与这里的精确 ML 在第四位左右不同。
- **书中的 EGARCH（`Egarch.R`）参数化不同**：`ln h_t = w + a(|e| + t·e) + b ln h_{t-1}`，相当于
  Nelson EGARCH 的 `gamma = a`、`theta = a·t`、`omega = w + a·sqrt(2/pi)`，递推起点也不同，
  所以这里两边都拟合标准的 Nelson EGARCH(1,1)。
- **Stata 的 `predict, mse` 在差分模型后给的是差分序列的预测方差**，不是水平值的。可口可乐收益的
  对数水平预测标准误在 Stata 一侧用 ψ 权重手算（见 `stata/ch02.do`）。
- **Stata `arch`/`arima` 的默认收敛判据**会在最大值前约 1e-4 处停下；对照时用 `technique(nr)` 和
  更紧的容差。`nrtolerance(1e-12)` 在浮点下达不到，会一直 "backed up" 到迭代上限，所以用 `1e-7`。
  EGARCH 从默认初值用纯 Newton–Raphson 不收敛，先用 BHHH 20 步。
- **标准误类型**：Stata 的 `arima`/`arch` 在 `technique(nr)` 下默认报告 OIM 标准误（与 R 相同）；
  `sp.arima` 默认 OPG，所以这里显式写 `vce="oim"`。
- **脚本自身的问题**：第 5 章全局最小方差组合与 EWMA 相关系数用到脚本中未定义、数据包里也没有的
  收益序列（`ba`、`ibm`、`msft`、`pg`、`abt`、`wmt`、`rtn`）；第 6 章已实现波动率读取的
  `taq-cat-jan2010.txt` 等文件不在数据包里；第 4 章 `sp500.txt` 也不在。第 7 章分位数回归第二个
  模型的 `xt` 未定义，按上下文是 `nibm`。
