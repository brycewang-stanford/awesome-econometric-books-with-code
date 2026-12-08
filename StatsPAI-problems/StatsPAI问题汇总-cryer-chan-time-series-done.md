# StatsPAI 问题汇总 — Cryer & Chan《Time Series Analysis with Applications in R》（第 2 版，2008）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  - C1（子集 ARMA）和 C3 的 `ARMAacf` 部分在主分支上已有：`sp.arima(order=([1, 3], 0, [1, 3, 9]))`
    和 `sp.arma_acf`。尚未发布，本书脚本仍按 1.47.0 写，相关例子没有移植。
  - B1 未变：主分支 `garch.py` 中 ARCH/GARCH 系数的搜索区间仍是 `(0.0, 0.9999)`。
  - 其余各条在 `[Unreleased]` 中都没有出现。
- 范围：作者 R 脚本 `chap3.R`、`chap6.R`–`chap15.R`，即第 3、6–15 章。第 1、2、4 章只有图和模拟路径；
  第 5 章唯一的估计是 `BoxCox.ar`（见 C9）。脚本在
  [`books/cryer-chan-time-series/`](../books/cryer-chan-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/cryer-chan-time-series/parity/PARITY.md)（113 例：111 ✅ · 0 ⚠️ · 2 ❌）。
- 复现数据：`read(...)` 来自 `books/cryer-chan-time-series/tsa_data.py`。它从 CRAN 的 GitHub 镜像
  下载 TSA 1.3.1 的 `.rda` 文件，`hkrate` 取自 Chan 的主页，缓存在 `~/.cache/tsa-data`。
  书中用 R 随机数生成的序列（第 7、11、12、13、14 章）在这里用 NumPy 重新抽取，写到缓存的
  `sim/` 下供 Stata 读取。所以这些例子两边一致，但与书中数字不同。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.garch` 把 ARCH/GARCH 系数限制为非负。CREF 的 GARCH(1,2) 停在 α₁ = 3e-14 的边界上（对数似然 −481.8297，有边界警告）；Stata 不加约束，最大值在 α₁ = −0.0045（−481.8246） | 约定差异（有警告） | 12 |
| C1 | 1.47.0 的 `sp.arima` 不能拟合子集 ARMA（R `fixed=c(NA,0,…)`）。书中有 3 处：hare AR(3) 中 φ₂ = 0、销售模型固定 MA 系数、boardings 中 θ₁ = θ₂ = 0。**主分支已有**（滞后列表） | 缺功能（主分支已修） | 8, 11 |
| C2 | `sp.arima` 只有精确极大似然，没有条件平方和（`method="CSS"`） | 缺功能 | 7 |
| C3 | 没有理论 ARMA 谱（R `ARMAspec`）。理论 ACF（`ARMAacf`）1.47.0 没有，**主分支已有** `sp.arma_acf` | 缺功能 | 10, 13 |
| C4 | 没有模型识别工具：扩展 ACF（`eacf`）、最优子集 ARMA（`armasubsets`）、Yule–Walker 拟合 AR 并按 AIC 定阶（`ar()`） | 缺功能 | 6, 7, 11, 12 |
| C5 | 没有干预分析与异常值：传递函数（`arimax(xtransf=, transfer=)`）、`detectAO` / `detectIO`、新息异常值（`arimax(io=)`） | 缺功能 | 11 |
| C6 | `sp.garch` 的均值方程不能放回归元（书中 HK 汇率的 AR(1)–GARCH(3,1) 带异常值虚拟变量） | 缺功能 | 12 |
| C7 | `sp.periodogram` 只有修正 Daniell 核，没有平 Daniell 核（R `kernel("daniell", m)`） | 缺功能 | 14 |
| C8 | 没有非线性 / 门限检验与 TAR 工具：Keenan 检验、Tsay 检验、门限似然比检验（`tlrt`）；两个机制阶数不同的 TAR、按最小 AIC 定阶、骨架 / 模拟 / 预测（`tar.skeleton`、`tar.sim`、`predict`） | 缺功能 | 15 |
| C9 | 没有 AR 模型的 Box–Cox 剖面似然（`BoxCox.ar`）；`sp.boxcox_lambda` 是 Guerrero 方法，`sp.boxcox` 针对回归 | 缺功能 | 5, 6 |
| C10 | 没有基于模型的 ARIMA bootstrap（`arima.boot`，对新息重抽样）；`sp.bootstrap_series` 只对序列本身重抽样 | 缺功能 | 7 |
| C11 | `sp.corrgram` 不返回 ACF 的 Bartlett 标准误（Stata `corrgram` 的图带、R `ci.type="ma"`），只有 AC、PAC、Q、Prob>Q | 缺功能 | 6 |
| D1 | 对一般序列没有偏度、峰度和 Jarque–Bera 检验；主分支的 `GARCHResult.normality_test()` 只针对 GARCH 拟合 | 不便 | 12 |
| D2 | 残差的取法不一致：`sp.regress` 结果的 `residuals()`、`fitted_values()` 是方法，`sp.arima` 结果的 `residuals` 是属性 | 不便 | 3, 8, 15 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 14 条逐条处理完毕：5 条已修，1 条部分修复，4 条此前已修，1 条不是问题，3 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_garch.py` 和 `tests/test_book_dec08_spectral.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增可选的 `constraints="positive_variance"`，只要求样本内条件方差为正，不限制系数符号。CREF GARCH(1,2)：ll −481.8246452182，alpha1 −0.00449，与 Stata 18 `arch y, noconstant arch(1/2) garch(1) vce(oim)`（ll −481.824645227，L.arch −.004488996）一致。默认 `"stationary"` 不变（−481.8297） |
| C1 | 此前已修 | 主分支 `sp.arima` 接受滞后列表，可以拟合子集 ARMA，例如 `order=([1,3],0,[1,3])`；Enders 的 AR(1,2,7) 对数似然 −142.4710162811，与 Stata 完全一致 |
| C2 | 此前已修 | 主分支 `sp.arima` 有 `method="css"`（R `method="CSS"`）和 `method="condition"`（Stata `arima, condition`） |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.arma_spectrum`。对季节模型 `TSA::ARMAspec(list(ar=.5, ma=-.3, seasonal=list(sar=.4, period=4), sigma2=1.5))` 逐点一致到 1e-12（例如 8.16666666666666607）。理论 ACF `sp.arma_acf` 主分支已有 |
| C4 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `sp.eacf`，与 `TSA::eacf(x,3,4)` 数值一致到 1e-12，x / o 表完全相同。Yule–Walker 加 AIC 定阶主分支已有（`sp.ar_yw`），本轮又加了 `ic="aic"` / `"bic"`。`armasubsets` 需要 leaps 式最优子集搜索，留待后续 |
| C5 | 未做 | 新功能（传递函数、AO / IO 异常值检测），留待后续一轮 |
| C6 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增 `exog=`，均值方程可以放回归元（如异常值虚拟变量）。模拟数据上与 Stata `arch y x1 x2, ma(1) arch(1) garch(1)` 等三个模型比对，估计差 5e-4 以内、SE 差 2e-3 以内；我们的 ll 最多高 2e-6，是 Stata 提前停止 |
| C7 | 此前已修 | 主分支 `sp.periodogram(kernel="daniell", spans=)` 即平 Daniell 核 |
| C8 | 未做 | 主分支已有 `sp.keenan_test`（`constant=False` 即 TSA 的 Keenan 检验）和 `sp.tsay_test`。`tlrt`、两机制阶数不同的 TAR、骨架 / 模拟 / 预测是新功能，留待后续一轮 |
| C9 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.boxcox_ar`。`method="yule-walker"` 与 `TSA::BoxCox.ar` 一致到 1e-11；`method="mle"`（R 默认）的 mle 与区间与 R 相同，对数似然相对差小于 1e-5，差异来自 R `arima0` 没收敛（它自己报了警告）。electricity 数据上 mle −0.1，区间 [−0.4, 0.2]，与 R 相同 |
| C10 | 未做 | 新功能（基于模型的 ARIMA bootstrap），留待后续一轮 |
| C11 | 已修（StatsPAI 495cad4e2，未发布） | `sp.corrgram(se=True)` 增加 `se_AC`（Bartlett 公式）和 `se_PAC`（1/√n）两列，与 R `ci.type="ma"` 的算法一致到 1e-13（lag 2 为 0.088359223755419714）。默认列不变 |
| D1 | 此前已修 | 主分支 `sp.jarque_bera(x)` 对一般序列给出统计量、p 值、偏度和峰度；另有 `sp.sktest` |
| D2 | 不是问题 | 有意的接口差别。`sp.regress` 的 `residuals` 是方法，误当数据用时立即报 `TypeError` 并提示写成 `result.residuals()`；`sp.arima` 的是数组属性 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 静默行为 / 约定差异

1. **B1 `sp.garch` 的非负约束。** 书中 12.4 节，CREF 日收益（乘以 100）的 GARCH(1,2)，均值为零：
   ```python
   import numpy as np, statspai as sp
   from tsa_data import series
   r = 100 * np.diff(np.log(series("CREF")))
   m2 = sp.garch(r, p=1, q=2, mean=False)
   m2.log_likelihood   # -481.8297，RuntimeWarning：系数在边界上
   m2.params           # alpha1 ≈ 3e-14，即停在 alpha1 >= 0 的边界
   ```
   Stata：
   ```stata
   arch r, noconstant arch(1/2) garch(1) technique(nr) nrtolerance(1e-7) vce(oim)
   * log likelihood = -481.8246；[ARCH]L1.arch = -.0045
   ```
   - 差异只在 α₁ 的符号约束，不是优化失败。StatsPAI 有警告，并写入 `result.diagnostics`；
     Stata 的最大值确实更高（−481.8246 > −481.8297）。
   - 非负约束保证条件方差为正，是常见做法（rugarch 的默认参数界也是非负）。所以这条不一定要改。
   - 建议提供不加约束的选项（如 `constrain=False`，只要求条件方差在样本内为正），以便与 Stata `arch`
     对照；或者在文档中写明与 Stata 的这一差别。
   - 本书 `ex12_30_m2` 记为 ❌，原因写在 `PARITY_NOTES` 中。

## C. 缺功能

1. **C1 子集 ARMA。** 1.47.0 的 `sp.arima(order=)` 只接受整数阶数。书中：
   - `arima(sqrt(hare), order=c(3,0,0), fixed=c(NA,0,NA,NA))`（图表 8.5）；
   - 蓝鸟销售模型固定部分 MA 系数为零（图表 11.18–11.19）；
   - boardings 模型 θ₁ = θ₂ = 0（图表 11.22）。

   主分支已支持 `order=([1, 3], 0, [1, 3, 9])`（Stata `ar(1 3) ma(1 3 9)`）。发布后可以补上这几个例子。
2. **C2 条件平方和。** 书中图表 7.4、7.6–7.7 对比 MoM、CSS 和 ML。`sp.arima(method=)` 的三个取值
   `statespace`、`css_ml`、`innovations_mle` 都是精确 ML（`css_ml` 是 `innovations_mle` 的别名）。
   Stata `arima, condition` 是条件 ML，也可作为对照。
3. **C3 理论 ACF 与谱。** 图表 10.1–10.8 是季节 ARMA 的理论 ACF（`ARMAacf`）；图表 13.9–13.17 是
   AR、MA、ARMA 的理论谱密度（`ARMAspec`）。主分支的 `sp.arma_acf` 覆盖前者（与 R 一致到 1e-12），
   后者仍没有。`sp.periodogram(method="ar")` 只给拟合出的 AR 的谱，不能输入任意给定的 ARMA 系数。
4. **C4 模型识别。**
   - `eacf`（图表 6.17、6.24、第 11、12 章）和 `armasubsets`（图表 6.22、6.25）在 StatsPAI 中没有对应。
   - `ar(x)` 用 Yule–Walker 估计 AR，并按 AIC 定阶（图表 6.15、第 7 章、第 11 章的预白化）。
     StatsPAI 没有独立的 Yule–Walker AR 拟合，本书在 `tsafit.yule_walker` 中由 `sp.corrgram` 的自相关
     手算；`sp.xcorr(prewhiten=)` 的 `ar_method` 有 `"ols"`。
5. **C5 干预分析。** 第 11 章：
   - 航空里程的 9/11 干预用 `arimax(..., xtransf=, transfer=list(c(1,0)))`（图表 11.1–11.4），即
     一阶传递函数；
   - 异常值检测 `detectAO`、`detectIO`；
   - CO₂ 模型中的新息异常值 `arimax(..., io=)`（图表 11.10）。

   `sp.arima(exog=)` 只能放静态回归元。StatsPAI 有 `sp.outlier_indicator`，但它不是 ARIMA 残差上的
   AO/IO 检验。
6. **C6 GARCH 均值方程的回归元。** 图表 12.35 是带异常值虚拟变量的 AR(1)–GARCH(3,1)（书中用 SAS
   `proc autoreg`）。`sp.garch` 的均值方程只有常数和 `ar=`；Stata `arch y x, arch() garch()` 可以放
   回归元。
7. **C7 平 Daniell 核。** R `kernel("daniell", m)` 是等权的 2m+1 点核（图表 14.2–14.3）。
   `sp.periodogram(spans=)` 只有修正 Daniell（两端半权），没有 `kernel=` 选项。
8. **C8 门限模型。** 第 15 章：
   - Keenan 检验：本书在 `ch15_threshold.py` 中用两次 `sp.regress` 手算，与 Stata 手算一致；
   - Tsay 检验、门限似然比检验 `tlrt`（图表 15.10–15.11）；
   - `tar()` 的两个机制可以阶数不同（p1 ≠ p2），并按最小 AIC 选阶数和延迟（图表 15.11–15.12）；
   - 拟合后的骨架、模拟和预测（`tar.skeleton`、`tar.sim`、`predict`；图表 15.13–15.25）。

   `sp.threshold` 两个机制用同一组回归元，没有这些。
9. **C9 `BoxCox.ar`。** 图表 5.11、6.27：在 AR 模型下对 λ 做剖面似然。`sp.boxcox_lambda` 是
   Guerrero 的季节变异法，`sp.boxcox` 是回归模型的 Box–Cox，都不是这个。
10. **C10 ARIMA 模型 bootstrap。** `arima.boot`（图表 7.10–7.11）由拟合的 hare AR(3) 重抽新息、
    重新生成序列并重估。StatsPAI 的 `sp.bootstrap_series` 是块 / 平稳 bootstrap，不基于模型。
11. **C11 ACF 的 Bartlett 标准误。**
    - R `acf(..., ci.type="ma")` 和 Stata `corrgram` 的置信带都用 Bartlett 公式
      `se_k = sqrt((1 + 2 Σ_{j<k} r_j²)/n)`。
    - `sp.corrgram` 的表只有 `AC`、`PAC`、`Q`、`Prob>Q`，不能据此判断"哪些滞后超出了 MA 带"（第 6 章）。
    - 建议加一列 `se_AC`（以及 PAC 的 `1/sqrt(n)`）。

## D. 不便

1. **D1 偏度、峰度、JB。** 第 12 章对 CREF 收益和标准化残差计算偏度、峰度和 Jarque–Bera。
   本书用 NumPy 手算（`tsafit.moments`）；Stata 用 `summarize, detail`。StatsPAI 没有对任意序列的
   函数，主分支的 `GARCHResult.normality_test()` 只对 GARCH 拟合的标准化残差。
2. **D2 残差的接口。** `sp.regress(...)` 的结果用 `m.residuals()`、`m.fitted_values()`（方法），
   `sp.arima(...)` 的结果用 `m.residuals`（数组属性）。同一个名字一处是方法、一处是属性，
   在两类结果之间切换时容易写错。

## 不是 StatsPAI 的问题

- **非识别模型（`ex12_23_g22`，❌）。** 对模拟的 GARCH(1,1) 拟合 GARCH(2,2)，模型不可识别：
  - `sp.garch` 停在 β₂ = 0 的边界（对数似然 −475.696，有边界警告）。
  - Stata `arch` 在 100 次迭代后仍报 "not concave"，停在 −475.809（β₁ .286，β₂ .469）。
  - 从 StatsPAI 的点出发，Stata 走到 β₂ = −0.020（−475.685），同样不收敛。

  两边都没有可比的最大值，记为 ❌ 并写明原因。
- **Stata `threshold` 拒绝 10% 和 15% 的修剪比例**（"not enough observations at the specified trim
  level"），而书中 `tar()` 是 10%–90%。最小值在内部（53 个观测中 30 个在门限以下），`sp.threshold`
  在 10%、15%、20% 下给出同一门限 4.6606，所以两边都用 20%。
- **Stata `pac` 的滞后数上限。** n = 31 的 hare 序列，`pac` 最多 12 阶，所以两边都取 12 阶，而不是 R 的 14 阶。
- **Stata 在差分模型后的 `predict, mse`** 给的是差分序列的预测误差方差，不是水平值的；所以 CO₂
  季节模型的 48 步预测只比较点预测。
- **TSA 的约定，不是错误，两边都按它复现：**
  - `Keenan.test` 的辅助回归不含截距，统计量乘以 (n−2m−2)/(n−m−1)；
  - `skewness`、`kurtosis` 用除数 n；
  - `periodogram()` 是 `spec.pgram` 的两倍（f = 0.5 处除外）。
- **与书中数字不同的原因：**
  - 书中模拟序列来自 R 的随机数，这里用 NumPy 重抽，所以两边一致但与书不同；
  - tseries `garch` 的方差递推起点和 OPG 标准误与 Stata `arch` 不同；
  - 书中 ADF 检验的滞后阶数由 `ar()` 选，这里固定为 0 和 8 两种。
