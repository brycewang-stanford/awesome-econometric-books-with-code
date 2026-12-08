# StatsPAI 问题汇总 — Tsay & Chen《Nonlinear Time Series Analysis》（2018）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：子集 ARIMA
  （`sp.arima(order=([1, 3], 0, 0))`）、偏 t / APARCH 的 `sp.garch` 已在主分支加入，不再列为问题；
  下面各条在主分支上仍然存在（A1 用主分支源码重跑过，结果不变）。
- 范围：作者的 `rcommands_ch1.txt`–`rcommands_ch7.txt`（第 8 章序贯蒙特卡洛不在范围内）。脚本在
  [`books/tsay-chen-nonlinear-time-series/`](../books/tsay-chen-nonlinear-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/tsay-chen-nonlinear-time-series/parity/PARITY.md)（44 ✅ · 1 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` / `scan(...)` 来自 `books/tsay-chen-nonlinear-time-series/nts_data.py`（从作者
  芝加哥大学主页下载各章 zip 到 `~/.cache/nts-data`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.garch(model="egarch", vce="oim")` 的 mu 与方差常数项标准误比 Stata 小 18%（.0155 vs .0190，.0035 vs .0040）；估计值和对数似然一致 | 标准误与 Stata 不同 | 5 |
| B1 | `sp.mswitch` 一行的参照概率（最后一个状态）落在 0 时，同一行内部的转移概率（0.052、0.948）报告标准误 0 和宽度为 0 的置信区间，而不是 NaN | 误导的标准误 | 7 |
| C1 | 没有非线性检验：Keenan、Tsay F、阈值检验（NTS `thr.test`、`F.test`、`tlrt`）、PRnd | 缺功能 | 1, 2 |
| C2 | 没有 STAR / LSTAR 模型（tsDyn `lstar`），只能用 `sp.nls` 手写 logistic 转移函数；`sp.threshold` 不能像 TSA `tar` 那样按 AIC 选各区制的阶数 | 缺功能 | 2 |
| C3 | 没有 lowess、R 式平滑样条（`smooth.spline`）；`sp.lpoly` 没有交叉验证带宽（np `npreg` 的最小二乘 CV） | 缺功能 | 3 |
| C4 | 没有 CART 回归树 / 分类树（`tree`、剪枝、`cv.tree`）、袋装树与随机森林回归、前馈神经网络（`nnet`）这类可用于时间序列预测的学习器（`sp.ctree` 是条件推断树，不是 CART） | 缺功能 | 4 |
| C5 | 没有计数时间序列模型：GLARMA（负二项）、ACM（自回归条件均值） | 缺功能 | 5 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：1 条已修，1 条部分修复，2 条不改，3 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_garch.py`、`tests/test_book_dec08_ts_state.py` 和 `tests/test_book_dec08_risk_nonparam.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 不改 | 提议的改法（按参数自然尺度的 1e-3 取 Hessian 步长）经不起检验，已撤回。用双精度数据时与 Stata 的差约 6%（mu .015508 对 .016536），不是 18%；SPY 上有一个观测的 \|z\| 拐点离 mu 估计只有 1e-4，落在 Stata 的差分步长之内，SE 随步长在 0.94–1.11 倍之间摆动。在没有拐点问题的模拟 EGARCH（T=2000）上，我们现有的 OIM SE 与 Stata 18 `arch y, earch(1) egarch(1) vce(oim)` 五个参数都一致到 1e-5，改了反而让 mu 差 4.9%。加了一条测试固定这个一致性 |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。某行的参照概率落在 0 时，该行改以最大的元素为参照重写并重算 Hessian；其余行数值不变。SP500 三状态模型 p21 / p22 的 SE 从 0 变为 0.017392，置信区间有了宽度。Stata `mswitch` 在这个边界上报 r(430) 失败，无法对照；改为在内点拟合上对所有行强制重写，与原来的 delta 方法 SE 一致到 1e-10 |
| C1 | 未做 | 主分支已有 `sp.keenan_test` 和 `sp.tsay_test`（与 TSA 一致）。`thr.test`、`F.test`、`tlrt`、PRnd 是新功能，留待后续一轮 |
| C2 | 未做 | 新功能（STAR / LSTAR、各区制按 AIC 定阶的 TAR），留待后续一轮 |
| C3 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.lowess` 主分支已有。本轮新增 `sp.lpoly(bandwidth="cv")`（最小二乘 CV，另有 `"aicc"`），在 np 的带宽处准则值与 R np `npregbw` 一致到 1e-9。`smooth.spline` 留待后续 |
| C4 | 不改 | CART、随机森林、神经网络是通用机器学习工具，scikit-learn 已经提供，不在本包范围内 |
| C5 | 未做 | 新功能（GLARMA、ACM 计数时间序列模型），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 标准误与 Stata 不同

1. **A1 EGARCH 的 OIM 标准误。** 书中 5.4 节用 SPY 日收益（这里乘 100）：
   ```python
   import statspai as sp
   from nts_data import read
   y = 100 * read("SPY0717").rtn.to_numpy()
   g = sp.garch(y, model="egarch", vce="oim")
   g.params        # mu .017605, omega .001819, theta -.169438, gamma .121641, beta .973086
   g.std_errors    # mu .015508, omega .003506, theta .014363, gamma .016562, beta .004191
   g.log_likelihood  # -3599.933179
   ```
   Stata：
   ```stata
   arch y, earch(1) egarch(1) technique(bhhh 20 nr 200) difficult vce(oim)
   * ll -3599.933180；_cons .0175860 (.0189820)，ARCH:_cons .0018221 (.0039976)
   * L.earch -.1694395 (.0143871)，L.earch_a .1216393 (.0165884)，L.egarch .9730845 (.0042588)
   ```
   两边的对数似然函数在估计点附近逐点相同（在 mu ± 0.01、omega ± 0.001 处差别小于 1e-7），
   所以差别在 Hessian 的数值计算。EGARCH 的 `|z_{t-1}|` 项使似然对 mu 有折点，二阶差分
   依赖步长：用 StatsPAI 自己的 `_general_filter` 计算负对数似然的中心差分 Hessian，相对步长
   `1e-4·max(|θ|, 1e-2)`（即 `_numeric_hessian` 的做法，mu 的步长约 1.8e-6）给出 mu 的标准误
   .0155；所有参数用绝对步长 1e-4 给出 .0191、omega .0040，就是 Stata 的数。主分支的
   "Steps now scale with the data" 修复只改了 GARCH/GJR 的路径，EGARCH 结果不变。
   建议：EGARCH（以及其它含 `|z|` 的模型）的 Hessian 步长不要按参数大小缩到 1e-6，可按
   数据尺度取（例如 1e-4 × sd(y)），或在文档中说明该模型的 OIM 标准误依赖步长。

## B. 误导的标准误

1. **B1 参照概率在边界上时，同一行的内部概率标准误为 0。** 书中 7.2 节 S&P 500 月收益的
   3 状态高斯 HMM：
   ```python
   import statspai as sp
   from nts_data import sp500
   ret = sp500()["ret"].to_numpy(float)
   m = sp.mswitch(ret, states=3, model="dr", switch_variance=True, starts=20, seed=1)
   # UserWarning: 4 transition probabilit(ies) are at 0 or 1; they are held fixed and have no standard error.
   m.transition_table
   #  state1 -> state2  7.006e-14  se NaN
   #  state2 -> state1  5.226e-02  se 0.000000  ci [0.052263, 0.052263]
   #  state2 -> state2  9.477e-01  se 0.000000  ci [0.947737, 0.947737]
   #  state2 -> state3  4.891e-15  se NaN
   #  state3 -> state1  2.032e-10  se NaN
   ```
   边界上的概率被固定、标准误为 NaN 并有警告，这是对的。但第 2 行的参照概率 p23（最后一个状态，
   参数化 q_ij = ln(p_iK / p_ij)）趋于 0，使 q21、q22 一起趋于 −∞ 而被固定，于是明显在内部的
   p21 = 0.052、p22 = 0.948 报告标准误 0 和零宽度的置信区间，看起来像"精确估计"。
   Stata 在这个模型上不收敛（960.399 处 "not concave"），无法对照。
   建议：被连带固定的内部概率标准误报 NaN；或在这一行换一个不在边界上的参照状态，
   重新计算这一行的协方差（p21 与 p22 之和为 1 − p23 ≈ 1，二者的标准误应相同且大于 0）。

## C. 缺功能

1. **C1 非线性检验。** Keenan 检验、Tsay 的 F 检验在这里用 `sp.regress` + `sp.test` 按 TSA 的
   公式手写（见 `ntsfit.keenan`、`ntsfit.tsay_f`；注意 TSA 的 Keenan 不含常数项，并把 F 的分母
   自由度从 N−p−1 调成 N−p−2）。NTS 的阈值非线性检验 `thr.test`、`F.test`、似然比检验 `tlrt`
   和 PRnd 检验没有对应函数。`sp.bds` 已有。
2. **C2 STAR 模型与 TAR 的阶数选择。** tsDyn `lstar(x, m=8, thDelay=4)` 的加法形式
   `y = (c_L + φ_L'x) + (c_H + φ_H'x)·G(z)` 只能用 `sp.nls` 手写，起始值也要自己给（这里用书中的估计）。
   `sp.threshold` 不能像 TSA `tar(x, p1, p2, d)` 那样按 AIC 选每个区制的阶数。
3. **C3 非参数平滑。** 没有 `lowess`、`smooth.spline`（广义交叉验证选平滑参数）；
   `sp.lpoly(bandwidth=None)` 用经验法则带宽，没有 np `npreg` 的最小二乘交叉验证带宽。
4. **C4 树与神经网络。** 第 4 章用 `tree`（CART）、`prune.tree`、`cv.tree`、`randomForest`、
   `nnet` 和 `darch` 预测 PM2.5、油价和成交价变动；StatsPAI 没有 CART 回归/分类树、袋装树、
   随机森林回归和前馈神经网络回归器（`sp.ctree` 是条件推断树）。这些结果本来也依赖 R 的随机数，
   即使有对应函数也只能比较到蒙特卡洛误差。
5. **C5 计数时间序列。** GLARMA（`glarma`，负二项，MA(7) 结构）和 ACM（NTS `ACMx`，泊松 /
   负二项 / 双泊松）没有对应模型。

## 不是 StatsPAI 的问题

- **书中数字与这里的差异来自数据。** 书中第 1 章失业率的 Keenan 统计量 7.43、Tsay F 2.626 用的
  是另一版本的序列：在作者主页发布的 `q-unrate.txt` 上，TSA 自己的 `Keenan.test`、`Tsay.test` 给出
  7.507 和 2.630，与 StatsPAI、Stata 相同。第 5 章 `SPY0717.txt` 上 fGarch 的 mu 是 6.04e-4，
  书中是 6.842e-4，所以书中用的 SPY 序列也不同。
- **书中 HMM 的局部极大值。** S&P 500 月收益 2 状态 HMM：StatsPAI 与 Stata 都到达 949.645，
  高于书中 Baum–Welch 停下的 949.064。
- **边界解本身不是问题。** 美国 GDP 的 3 状态 MS-AR(3)（第 2 章）有两个转移概率约 1e-7、
  一个状态标准差 0.00048：这是似然的真实极大值，Stata 从 StatsPAI 的估计出发到达同一对数似然
  944.79657，固定这两个参数后其余估计与标准误一致。
- **Stata `mswitch` 在 3 状态 S&P 500 HMM 上不收敛**（在 960.399 处 "not concave" 数千次迭代），
  所以这个模型只展示 StatsPAI 的结果（961.005），不做对照。
- **局部水平模型的对数似然约定。** `dlm` 以方差 1e7 起始水平，似然多一项 −0.5 ln(1e7) = −8.06；
  `sp.statespace(init="diffuse")` 与 `dlm` 相同（`kappa=1e7`），`init="exact"` 与 Stata
  `sspace, method(dejong)` 的精确扩散似然相同（−259.894160），两种设定的估计一样。
- **`sp.arima` 默认 OPG 标准误。** Stata `arima` 默认也是 OPG；这里两边都写明 OIM
  （`vce="oim"` / `vce(oim)`）。
- **KernSmooth `locpoly` 是分箱近似。** 局部多项式在 5 个固定点上比较，StatsPAI 与 Stata
  `lpoly` 都是精确计算，与 `locpoly` 只在分箱精度内一致。
- **Stata 的设置细节**（记录备查）：`threshold` 的门限值在 `e(thresholds)[1,2]`（第 1、3 列是
  ±1e10）；`nl` 用命名参数时每个参数各占一个方程，`pex` 只导出第一个；`arima` 不接受 `sar()`，
  季节项写 `mar(1,12) mma(1,12)`；`sspace` 的随机游走状态要同时约束 `[mu]L.mu = 1` 并用
  `method(dejong)`；ARMA(3,2) 从默认起点停在 −230.28，要从书中的估计出发。
- **脚本自身的问题**：第 1 章 `lynx`、第 3 章 `faithful`、第 5 章 `Asthma`、`sundaydemand` 是
  R 自带数据，不在作者的数据包里；第 4 章 `Amzn.csv`、`GSPC.csv` 是实时下载的数据；第 1 章
  IBM / 微软收益用 `quantmod` 实时下载，日期不明。
