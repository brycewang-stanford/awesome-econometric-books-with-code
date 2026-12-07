# StatsPAI 问题汇总 — Becketti《Introduction to Time Series Using Stata》修订版（2020）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面（那里只有常数项统一为
  `Intercept`、IV 系数顺序改为 Intercept/内生/外生等，脚本按名字取系数，两种都兼容）。
  也查了 StatsPAI 主分支源码：`sp.garch` 仍无 MA 项，`sp.liml` 仍无 `small` 参数。
- 范围：作者 do 文件覆盖的第 1–9 章。脚本在
  [`books/becketti-time-series-stata/`](../books/becketti-time-series-stata/)，逐例报告见
  [`parity/PARITY.md`](../books/becketti-time-series-stata/parity/PARITY.md)（329 ✅ · 4 ⚠️ · 2 ❌）。
- 复现数据：`read_data(...)` 来自 `books/becketti-time-series-stata/bk_data.py`（下载 Stata Press 的
  itsus1r 数据到 `~/.cache/becketti-data`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `VECResult.lm_test()` 在没有滞后差分的 VECM（Stata `lags(1)`）上与 `veclmar` 不一致（12.56 / 9.23 vs 3.47 / 7.66） | 算错的数值（疑似） | 9 |
| B1 | `sp.var(exog=...)`：外生变量首行缺失时，整行在构造滞后项之前被删掉，样本少 1 个观测 | 静默行为 | 8 |
| B2 | `sp.xcorr(y, x)` 的滞后符号与 Stata `xcorr y x` 相反（StatsPAI 的 lag k = Stata 的 lag −k），文档没写 | 约定差异，未说明 | 8 |
| B3 | `sp.unitroot` 文档说 `trend="n"` 只用于 ADF，实际 `test="pp", trend="n"` 可用且与 `pperron, noconstant` 一致 | 文档错误 | 9 |
| C1 | `sp.garch` 的均值方程只有常数 + AR(k)，没有 MA / ARMA 项（`arch y, ma(1 2) arch(...)`、`arima(2,0,1)` 均值的 ARCH/GARCH/EGARCH 都做不了） | 缺功能 | 7 |
| C2 | `sp.svar` 不能约束简化式 VAR 的系数（Stata `svar ..., varconst()`） | 缺功能 | 8 |
| C3 | `sp.vec` 不能约束 α、β（`aconstraints()` / `bconstraints()`）；`VECResult` 没有系数协方差矩阵、没有正态性检验（`vecnorm`）；`sp.johansen` 没有各秩的 LL 与 SBIC/HQIC/AIC（`vecrank, ic`） | 缺功能 | 9 |
| C4 | 没有 `tssmooth`（`nl` 各平滑器、`ma`、`exponential`、`dexponential`、`hwinters`、`shwinters`）；`sp.ets` 的初值由 ML 估计，无法得到 Stata 的结果 | 缺功能 | 3, 4, 6 |
| C5 | `sp.arima` / `sp.var` 没有 `predict` 的 `structural`、`dynamic(t0)`、`t0()`、`stdp`，也不能从样本内某一期开始做动态预测（`fcast compute, dynamic()`） | 缺功能 | 6, 8 |
| C6 | `sp.unitroot`：没有 `dfuller, drift`；`dfgls` 不给 Stata 式的整张滞后表（所有滞后用同一样本，附 MAIC/SIC/Ng–Perron 选阶） | 缺功能 | 9 |
| C7 | 没有游程检验 `runtest` | 缺功能 | 5 |
| C8 | `sp.iv(method="gmm")` 没有 HAC 权重矩阵（`wmatrix(hac bartlett #)`）；替代的 `sp.gmm(vcov="hac")` 的 `hac_bandwidth` 是"滞后数 + 1"，文档没写清楚 | 缺功能 / 文档 | 5 |
| C9 | `sp.liml` 没有 `small=False`（总做小样本校正），要得到 `ivregress liml` 需改用 `sp.iv(method="liml", small=False)` | 不便 | 5 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 13 条逐条处理完毕：9 条已修，1 条部分修复，2 条此前已修，1 条无需改动；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_var.py`、`tests/test_book_dec05_tsmisc.py` 和 `tests/test_book_dec05_systems.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 无需改动 | 这是 Stata 的行为：`lags(1)` 时 `veclmar` 的辅助回归退回到 `var` 默认的两阶滞后，还要用估计样本之前的数据。`VECResult.lm_test` 的 Notes 已写明，不加复现开关 |
| B1 | 已修 | ⚠️ correctness fix。`sp.var(exog=...)` 只把 exog 缺失的行排除在估计之外，这一行仍为后面的行提供滞后。样本从 47 变为 48，系数与 Stata `var ..., exog(z)` 一致到 1e-9 |
| B2 | 此前已修 | `sp.xcorr` 的 docstring 已写明符号约定：Stata `xcorr x y` 的滞后 h 对应 `sp.xcorr(y, x)` 的 −h |
| B3 | 已修 | 文档改为 `trend="n"` 适用于 ADF 和 PP，PP 不带常数项时与 Stata `pperron, noconstant` 一致（Zt −2.05815168781403379） |
| C1 | 已修 | `sp.garch` 新增 `ma=`，可以是阶数或滞后列表（如 Stata `ma(1 4)`），能与 `ar=`、各种模型、`in_mean=` 和各种分布同用。`arch y, ar(1) ma(1) arch(1) garch(1)` 在 Stata 估计值处的对数似然为 −1106.3144576071527，Stata −1106.314457607153。`ma(1 2) arch(1)`、ARMA-EGARCH 和 ARMA-GJR 也与 Stata 一致 |
| C2 | 已修 | `sp.var` 新增 `constraints=`（Stata 写法，如 `[y1]L.y2 = 0`）和 `isure=`，再接 `sp.svar`，对应 `var, constraints()` 再 `svar, varconst()`。书中 varexample 数据的约束 VAR 为 .564408805925025，LL −612.405753515209，与 Stata 一致。书中只给 `aeq()`、B = I 的 svar 例子 Stata 停在局部极大值（LL −1262.67），我们找到更高的 LL −1201.59 |
| C3 | 已修 | 此前已加 `params`、`vcov`、`normality_test()` 等。`sp.vec` 新增 `alpha_constraints=` 和 `beta_constraints=`，书中 conwages 数据 LL −1276.79049963005、β vawage −.86157811060663（SE .0139801）、约束的 LR 3.92026777，与 Stata 一致。各秩的 LL 与信息准则（`vecrank, ic`）已经实现，五种 trend 下与 Stata 一致，现在作为 `sp.johansen(...).ic_table` 返回（`attrs["selected"]` 给出各准则选中的秩），与私有实现逐行相等 |
| C4 | 已修 | 新增 `sp.tssmooth`，方法有 ma、nl、exponential、dexponential、hwinters、shwinters，起始值规则与 Stata 相同，系数一致到约 1e-10。Stata 的 `split`、nl 偶数跨度、shwinters 的 `s0` 等少数选项未实现 |
| C5 | 部分修复 | `sp.arima` 的结果新增 `predict(dynamic=, t0=, structural=)`，与 Stata `predict, dynamic()` / `t0()` / `structural` 和 `mse` 一致到约 1e-7。差分模型的 `mse` 是水平值的 MSE，Stata 给的是差分序列的，docstring 已写明。`sp.var` / `sp.vec` 的样本内动态预测和 `stdp` 本轮没有做 |
| C6 | 已修 | 此前已加 `trend="drift"` 和 DF-GLS 的 `lag_table`。现在 `sp.unitroot(test="dfgls")` 的 `lags=` 可取 `"maic"`、`"sic"`、`"seqt"`，按 Stata `dfgls` 的规则选阶。`dfgls y, maxlag(8)` 的 maiclag 4、siclag 1、optlag 1，第 4 阶统计量 −1.72625546030764，与 Stata 一致。没有任何阶数通过时 Stata 返回 optlag = −1，我们回落到 0 阶 |
| C7 | 已修 | 新增 `sp.runtest`，5 种设定与 Stata `runtest` 一致到 1e-12 |
| C8 | 已修 | `sp.iv(method="gmm")` 新增 `wmatrix="hac"`、`hac_lags=`、`hac_kernel=`，与 Stata `ivregress gmm, wmatrix(hac bartlett 2)` 一致到 1e-15；`hac_bandwidth = lags + 1` 已写进文档 |
| C9 | 此前已修 | `sp.liml(..., small=False)` 已可用，标准误等于 `sp.iv(method="liml", small=False)` |
| 不是 StatsPAI 的问题 | 无需改动 | 均为 Stata 一侧的收敛准则、存储类型或约定 |

## A. 算错的数值（疑似）

1. **A1 无滞后差分的 VECM，`lm_test()` 与 `veclmar` 不一致。** 书中 `coint-2.do` 的最终模型：
   ```python
   import numpy as np, statspai as sp
   from bk_data import read_data, tq
   c = read_data("conwages")
   for x in ("dc", "md", "va"):
       c[f"{x}wage"] = (100 * c[f"conwg{x}"] / c[f"conwg{x}"].iloc[0]).astype("float32").astype(float)
   W = ["dcwage", "mdwage", "vawage"]
   v = sp.vec(c[c.date >= tq(1990, 4) - 1].reset_index(drop=True), W, lags=0, rank=2, trend="rc")
   v.lm_test(2)        # lag 1: chi2 = 12.5574, p = 0.1837;  lag 2: chi2 = 9.2264, p = 0.4166
   ```
   Stata：
   ```stata
   vec dcwage mdwage vawage if date>=tq(1990:4), rank(2) lags(1) trend(rconstant)
   veclmar             // lag 1: chi2 = 3.4711, p = 0.9427;  lag 2: chi2 = 7.6575, p = 0.5690
   ```
   系数、β、残差（逐期）、`vecstable` 都与 Stata 一致；同一数据上 `lags(3) trend(rtrend)` 的模型
   `lm_test()` 也与 `veclmar` 一致（4.1633，见 `sec9_4_veclmar_rtrend3`）。不用 `if`、全样本拟合
   `lags(1) trend(rconstant)` 也不一致（StatsPAI 11.30，Stata 2.619）。所以差异只出现在没有滞后差分时。
   推测：Stata 的 `veclmar` 在 VAR 表示下做辅助回归（levels 的 VAR(1) 加滞后残差），而
   `lm_test()` 用 `self._X`（只有误差修正项，没有滞后差分）加滞后残差去回归 `ΔY`；
   当滞后差分个数为 0 时两种辅助回归不等价。我试过在辅助回归里加常数、改用水平值，都没有得到
   3.47，需要对照 Stata 的 `veclmar.ado` 确认其辅助回归的构成。

## B. 静默行为、约定和文档

1. **B1 外生变量首行缺失时丢一个观测。**
   ```python
   import numpy as np, pandas as pd, statspai as sp
   rng = np.random.default_rng(0)
   d = pd.DataFrame(rng.standard_normal((50, 3)), columns=["y1", "y2", "z"])
   d.loc[0, "z"] = np.nan
   sp.var(d, ["y1", "y2"], lags=2, exog=["z"]).n_obs      # 47
   ```
   Stata `var y1 y2, lags(1 2) exog(z)` 用 48 个观测：第 1 行的 `z` 缺失只影响该行作为被解释行，
   它的 `y1`、`y2` 仍是第 2、3 行的滞后值。书中 `var-8.do` 的 `var ... exog(taylor) lags(1 2)`：
   Stata N = 167，StatsPAI N = 166。推测：`sp.var` 先对整张表 `dropna()` 再构造滞后。应先构造滞后，
   再只按"被解释行需要的变量"删缺失。脚本里把首行（不参与估计）的 `taylor` 置为占位值绕开，
   之后三个方程与 Stata 完全一致。

2. **B2 `sp.xcorr` 的滞后方向与 Stata 相反。** 书中 `var-7.do`：
   `xcorr unrate inflation if date<=tq(2002q1), lags(12)` 在 Stata 的 lag −12 处是 0.6747、lag 12 处是 −0.0054；
   `sp.xcorr(unrate, inflation, lags=12).table.xcorr` 正好左右颠倒（lag −12 处 −0.0054，lag 12 处 0.6747）。
   两种约定都常见（R 的 `ccf` 与 StatsPAI 相同），但文档声称对应 Stata 的 `xcorr`，应在文档中写明，
   或提供 `convention="stata"`。不是计算错误。

3. **B3 文档说 `trend="n"` 只用于 ADF。** `sp.unitroot(x, test="pp", trend="n")` 实际可用，
   结果与 `pperron x, noconstant` 一致（书中随机游走：Z(rho) = −0.1402，Z(t) = −0.1026）。修正文档即可。

## C. 缺功能

1. **C1 `sp.garch` 的均值方程没有 MA 项。** `garch-2.do` 的 `arch growth, ma(1 2) arch(1)`（及 `arch(1 2)`、
   `arch(1 2 3)`），`garch-3.do` 的 `arch inflation, arima(2,0,1) arch(1 2 3)`、`garch(1)`、`arch(1) garch(1)`
   以及 `earch()`/`egarch()` 的两个模型都做不了。AR 均值（`ar=1`）与 Stata 完全一致（OPG 标准误、
   `predict variance` 也一致）。建议增加 `ma=` 参数（或接受 `order=(p, 0, q)`）。

2. **C2 SVAR 不能约束 VAR 系数。** `var-6.do` 的 `svar ..., aeq(A) beq(B) varconst(1/3)`、
   `var-6.do` / `var-8.do` 的泰勒规则模型（`constraint` 把 `[fedfunds]L.inflation` 等固定为 1.5/4、
   −1.25/4，`varconst(1/8)`）。短期 A/B 约束、过度识别 LR 检验、长期约束 C 都与 Stata 一致。

3. **C3 VECM 的约束与后估计。**
   - `vec ..., aconstraints(1/2) bconstraints(3/6)`（`coint-3.do` 的最终模型，`coint-2.do` 注释掉的那一段）；
   - `VECResult` 没有系数协方差矩阵（`e(V)`），`test [D_y1]_trend [D_y2]_trend [D_y3]_trend` 只能
     借助"每个方程的 se 与 `sigma_ml` 成比例"拼出来，常数与趋势的联合检验做不了；
   - 没有 `vecnorm`（`VARResult` 有 `normality_test()`，`VECResult` 没有）；
   - `sp.johansen` 没有 `vecrank, ic` 的各秩 LL、SBIC、HQIC、AIC。
   迹统计量、最大特征值统计量、特征值（5 种趋势 × 3 种滞后 × 2 套数据）、各模型的 LL、LR 检验、
   系数、β、`vecstable`、IRF、`fcast` 都与 Stata 一致。

4. **C4 没有 `tssmooth`。** 第 3、4 章和 `gdp-1.do` / `gdp-4.do` 的 Holt–Winters 全靠它。
   `sp.ets(model="ANN", alpha=0.3)` 给的是状态空间模型，初值按似然估计，Stata 的规则是：
   `exponential` 取前一半样本均值为 S0；`dexponential` 由前一半样本对时间回归得 S1_0、S2_0；
   `hwinters` 由前 `samp0` 个观测对时间回归得 a0、b0。脚本里的
   [`bk_smooth.py`](../books/becketti-time-series-stata/bk_smooth.py) 按 `[TS] tssmooth` 写出了
   `nl`（中位数、hanning、端点规则 e）、`ma`、`exponential`、`dexponential`、`hwinters`，与 Stata 一致，
   可直接参考。缺：`3rssh` 等带分裂（S）与重复（R）的复合平滑器、`shwinters`（季节 Holt–Winters）。

5. **C5 预测选项。** `predict, structural`、`predict, dynamic(tq(2008q1))`、`predict, t0()`（`sp.arima`），
   `predict, stdp`、`fcast compute Z_, dynamic(tq(2000q3))`（`sp.var`），`fcast compute w_, dynamic(tq(2006:1))`
   （`sp.vec`）都只能用估计出的系数手算（手算结果与 Stata 一致）。`.forecast()` 只能从样本末尾开始。

6. **C6 单位根检验选项。**
   - `dfuller lgdp, lags(4) drift`：统计量同常数项版本，p 值按 t 分布（书中 0.0233）；`sp.unitroot` 没有 `trend="drift"`。
   - `dfgls lgdp, maxlag(4) notrend`：Stata 对 4、3、2、1 阶都用最长滞后允许的同一样本（GLS 去趋势用全样本），
     并给出 Ng–Perron、SIC、MAIC 选阶；`sp.unitroot(test="dfgls", lags=k)` 每个 k 用各自的样本。
     k = 4 时一致（3.0871），k = 3、2、1 时分别是 3.1676 / 3.0812 / 3.8756（Stata 3.1978 / 3.1466 / 3.9391）。
     建议增加 `common_sample=True` 或直接返回 Stata 式的整张表。

7. **C7 没有游程检验。** `ar1-1.do` 的 `runtest`（以中位数为阈值的游程数与 z 统计量），脚本里用 NumPy 写出。

8. **C8 GMM 的 HAC 权重。** `ivregress gmm ..., wmatrix(hac bartlett 1)`：`sp.iv` 没有 HAC 权重矩阵；
   `sp.gmm(moment_fn, ..., vcov="hac", hac_bandwidth=2)` 才与 Stata 的 `hac bartlett 1` 一致，
   即 `hac_bandwidth` = 滞后数 + 1（Bartlett 核的带宽），文档应写明与 Stata 滞后数的换算。

9. **C9 `sp.liml` 没有 `small=False`。** `ivregress liml`（不加 `small`）要用 `sp.iv(..., method="liml", small=False)`；
   `sp.liml` 只给小样本校正后的标准误。

## 不是 StatsPAI 的问题

- Stata `arima` / `arch` 的默认收敛准则在离最大值约 1e-4（相对）处就停；do 文件改用
  `technique(nr)` 加严格容差后，与 StatsPAI 完全一致（第 5–7 章所有 ARIMA/ARCH 模型）。
- `tssmooth exponential` 不指定 `parms()` 时，Stata 的搜索在准则很平坦处（α ≈ 0.9998）停下，
  `bk_smooth` 找到的 α 更接近 1、误差平方和不更大（4 个 ⚠️，均为此原因；`hwinters` 加严格容差后差异 < 2e-4）。
- Stata `dfuller, noconstant` 不报告 p 值，脚本也不比较。
- Stata `generate` 默认存 float、`generate int` 超过 32,740 变缺失、`predict, residuals` 会在 `if`
  样本外也算残差 —— 都是 Stata 的行为，脚本已按此复现。
- `irf create` / `fcast compute` 在 `vec` 之后用除数 T − d 的残差协方差；StatsPAI 的
  `sigma_df="unbiased"` 正是为此提供的，用了以后 IRF 与预测标准误完全一致。
