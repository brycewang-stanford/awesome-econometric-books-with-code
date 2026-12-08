# StatsPAI 问题汇总 — Pfaff《Analysis of Integrated and Cointegrated Time Series with R》（第 2 版，2008）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：
  - `vecm.py` 仍是 `d_omega = d + (1 if case in ("rc", "rt") else 0)`（B1 未改）；
  - `sp.arima(auto=True)` 仍只按 AICc 选，没有 `ic=`（C7 未改）；
  - `sp.johansen` / `sp.vec` 仍没有外生项、季节虚拟变量参数（C1 未改）；
  - `[Unreleased]` 新增了 `VARResult.portmanteau(lags=16, adjusted=False)`（R `serial.test` 的
    PT 检验），所以 C3 中的多元混成检验在主分支**已有、尚未发布**；多元 ARCH-LM、fluctuation
    检验、瞬时因果检验仍没有。
- 范围：作者随 urca 1.3-4 附带的 51 个程序清单 `Rcode-1-1.R`–`Rcode-8-17.R`。脚本在
  [`books/pfaff-cointegrated-time-series/`](../books/pfaff-cointegrated-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/pfaff-cointegrated-time-series/parity/PARITY.md)（109 ✅ · 6 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` 来自 `books/pfaff-cointegrated-time-series/urca_data.py`（从 CRAN 的 GitHub
  镜像下载 urca 1.3-4 与 vars 1.6-1 的 `.rda` 到 `~/.cache/urca-data`）。第 1–4 章的模拟数据由各章
  脚本用 NumPy 生成并写到 `~/.cache/urca-data/sim/`，Stata 读同一份。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.vec`（`trend="c"`，K=5、r=2）的标准误是 Stata 的 1/√(52/51)：残差协方差的小样本除数用 T − 8，Stata 用 T − floor(46/5) = T − 9；估计值和对数似然一致 | 约定差异（标准误） | 8 |
| B2 | `sp.arima` 把 MA 部分限制在可逆域内：失业率 ARMA(3,2) 停在对数似然 −47.16，Stata 的最大值 −44.03（MA 根在单位圆上），没有警告 | 静默约束 | 1 |
| B3 | `VECResult.forecast()` / `.irf()` 默认用 ML 除数 T，Stata `vec` 之后的 `fcast`、`irf` 用 T − d；同库的 `sp.var` 默认跟随 Stata，两者默认不一致 | 默认值不一致 | 4 |
| C1 | `sp.johansen` / `sp.vec` / `sp.johansen_lrtest` 不接受季节虚拟变量和外生变量（urca `ca.jo(season=, dumvar=)`） | 缺功能 | 8 |
| C2 | 没有结构 VECM（vars `SVEC`：长期/短期约束、过度识别检验、IRF、FEVD），没有 `bh6lrtest`，没有 Lütkepohl–Saikkonen–Trenkler 检验（`cajolst`） | 缺功能 | 8 |
| C3 | VAR 诊断不全：多元 ARCH-LM（`arch.test`）、fluctuation 稳定性检验、瞬时因果检验（`causality()$Instant`）都没有；多元混成检验只在主分支；`VECResult` 没有正态性检验（Stata `vecnorm`） | 缺功能 | 2, 4, 8 |
| C4 | 单位根检验缺 ERS 点最优检验（`ur.ers(type="P-test")`）、Schmidt–Phillips 检验（`ur.sp`）、HEGY 季节单位根检验；协整检验缺 Phillips–Ouliaris（`ca.po`） | 缺功能 | 5, 6, 7 |
| C5 | 没有单序列 Jarque–Bera 检验（`tseries::jarque.bera.test`）；`sp.sktest` 是 Stata 的 D'Agostino 检验，统计量不同 | 缺功能 | 7 |
| C6 | 没有长记忆工具：ARFIMA 模拟/估计（`fracdiff`）、R/S、GPH（`fdGPH`）、`fdSperio` | 缺功能 | 3 |
| C7 | `sp.arima(auto=True)` 只按 AICc 选模型，没有 `ic="aic"`/`"bic"`（`forecast::auto.arima(ic=)`） | 缺选项 | 1 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 10 条逐条处理完毕：3 条已修，3 条部分修复，2 条此前已修，1 条不是问题，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ts_var.py` 和 `tests/test_book_dec08_arima.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.vec` 的标准误除数改为 T − floor(n_params/K)，即 Stata `_vecu.ado` 的规则。UKpppuip（K=5、r=2、`lags(2)`、trend c）的 `_se[D_p1:L._ce1]` .01359641105333549，Stata .0135964110533338（原来 .013465）；ts_coint 上五种 trend 的 SE 与 Stata `vec` 一致到 1e-10，`beta_se` 也随之改正。二变量、三变量系统不变 |
| B2 | 部分修复（StatsPAI 495cad4e2，未发布） | ARMA(3,2) 在 npext 上仍返回 −47.163492，与 R `arima(method="ML")` 完全相同。Stata 的 −44.032579 是 MA 根在单位圆上的极大值；新加的“公因子脊”起点能找到它（1e-6），现在记进 `model_info["boundary_maximum"]` 并发 `AssumptionWarning`，不再没有提示。是否采用边界极大值留给负责人决定：模拟中采用会让 40 个内点真值的拟合里 9 个跑到 θ = −1 的退化点。负责人决定（2026-12-08）：不采用边界极大值，保留与 R 一致的内点解；边界解在 `model_info["boundary_maximum"]`，差距大时发警告 |
| B3 | 不是问题 | 有意的默认值，docstring 写明 `sigma_df="ml"` 用 T、`sigma_df="unbiased"` 是 Stata 的口径 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.vec`、`sp.johansen` 和 `sp.johansen_lrtest` 新增 `exog=` 和 `season=`。与 urca `ca.jo(season=4, ecdet="const")` 在 denmark 上一致（max-eig 30.08745143783，V[,1] 一致到 1e-9），与 Stata `vec ..., sindicators()`（ll −1535.21982354508）和 `vecrank, sindicators()` 的迹统计量一致 |
| C2 | 未做 | 新功能（SVEC、`bh6lrtest`、`cajolst`），留待后续一轮 |
| C3 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `VARResult.arch_test`（Canada VAR(2) 538.889684101，等于 vars `arch.test`）、`VARResult.instant_causality`（3.27057660535，等于 `causality()$Instant`）、`VARResult.fluctuation_test`（OLS 波动检验，e 2.41221331014，等于 `stability(type="fluctuation")` + `sctest`）和 `VECResult.arch_test`（denmark 194.958936703）。`VECResult.normality_test` 主分支已有。VEC 的波动检验没有做，留待后续 |
| C4 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `sp.unitroot(test="ers")`（ERS 点最优检验），与 `urca::ur.ers(type="P-test")` 一致（Canada prod 16.903081140688538）；Phillips–Ouliaris 主分支已有。Schmidt–Phillips 没做：urca `ur.sp` 的长期方差权重 (2(l−j)/l)² 看起来有误，又拿不到原文核对，留给负责人决定。HEGY 没做：需要 `uroot` 的响应面 p 值（GPL 源码）或自己做模拟。负责人决定（2026-12-08）：Schmidt-Phillips 与 HEGY 不做，没有可核对的非 GPL 参考 |
| C5 | 此前已修 | 主分支 `sp.jarque_bera(x)` 对单个序列可用，等于 `scipy.stats.jarque_bera` |
| C6 | 此前已修 | 主分支有 `sp.arfima`（精确 ML 与 Stata `arfima` 一致；Whittle）和 `sp.gph`（`fdGPH`）。R/S、`fdSperio` 和 ARFIMA 模拟器仍没有，留待后续 |
| C7 | 已修（StatsPAI 495cad4e2，未发布） | `sp.arima` 新增 `ic="aicc"` / `"aic"` / `"bic"`（默认 aicc），用于 `auto=True` 的选择。在三个准则选出不同模型的种子序列上，与 R forecast 9.0.2 `auto.arima(y, ic=, stepwise=FALSE, approximation=FALSE)` 的阶数、均值项、对数似然和准则值一致到 1e-6 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 静默行为 / 约定差异

1. **B1 `sp.vec` 标准误的小样本除数与 Stata 不同。** 书中清单 8-1/8-2 的英国 PPP/UIP 数据（不含
   虚拟变量），秩 2 的 VECM：
   ```python
   import statspai as sp
   from urca_data import read
   uk = read("UKpppuip")
   v = sp.vec(uk, ["p1", "p2", "e12", "i1", "i2"], lags=1, rank=2, trend="c")
   v.coefs["D_p1"]      # 系数与 Stata 一致到 1e-9；se 都是 Stata 的 0.990148 倍
   v.beta_se            # 同样是 Stata 的 0.990148 倍
   ```
   Stata：
   ```stata
   vec p1 p2 e12 i1 i2, lags(2) rank(2)
   ```
   比值 0.990148 = √(51/52)：T = 60，StatsPAI 用 T − 8（一个方程的系数个数：2 个 `L._ce` + 5 个
   滞后差分 + 常数），Stata 手册（`vec` 的 Methods and formulas）用 T − d，d = floor(nparms/K)，
   nparms 还包括 β 的自由元素 (K − r)·r = 6，所以 d = floor(46/5) = 9。
   原因：`timeseries/vecm.py` 第 689 行 `d_omega = d + (1 if case in ("rc", "rt") else 0)` 用 “+1”
   近似 Stata 的公式，只在 β 的自由元素恰好让 floor 多出 1 的情形对（`rc`/`rt` 的常见情形，以及
   Becketti 书中 K=3、r=2、本书第 4 章 K=3、r=2 和第 8 章加拿大 K=4、r=1 的情形）。这里 `trend="c"`
   时 nparms/K = 9.2，需要 +1 而代码给 +0。建议直接按 floor((K·d_eq + (K − r)·r [+ 受限确定项])/K)
   计算。对数似然、β、α 都不受影响。

2. **B2 `sp.arima` 静默地把 MA 多项式限制为可逆。** 书中清单 1-3 对 npext 失业率做
   `auto.arima` 的 AIC 网格，16 个模型中 15 个与 Stata 一致，只有 ARMA(3,2) 不同：
   ```python
   un = read("npext")["unemploy"].dropna()       # 1909–1988 的对数失业率，同第 1 章脚本
   f = sp.arima(un, order=(3, 0, 2), vce="oim")
   f.log_likelihood    # -47.16；AIC 108.327
   ```
   Stata：
   ```stata
   arima unemploy, arima(3,0,2) technique(nr) nrtolerance(1e-7)
   * log likelihood -44.03；AIC 102.065；MA 根 1.000 与 -0.77
   ```
   Stata 的最大值在 MA 根落在单位圆上的边界处（不可逆），StatsPAI 的优化器只在可逆域内搜索，停在
   域内一个低 3.13 的点，既没有警告也没有在 `result.diagnostics` 里说明。（同一网格的 ARMA(2,3)
   StatsPAI 会发 `AssumptionWarning` 说 MA 根接近 1，但 ARMA(3,2) 没有。）R 的 `arima` 也不强制
   MA 可逆。按 AIC 选出的模型（ARMA(2,3)）两边相同，所以书中结论不变。建议：当约束起作用（估计
   贴在边界上）时给出警告，或提供 `enforce_invertibility=False` 选项。

3. **B3 `VECResult` 的预测与脉冲响应默认用 ML 协方差。** 书中清单 4-4（`vec2var` 后
   `predict`、`irf`、`fevd`），第 4 章模拟数据：
   ```python
   vm = sp.vec(ymat, ["y1", "y2", "y3"], lags=1, rank=2)
   vm.forecast(10)            # y*_se 都是 Stata 的 0.987829 倍
   vm.irf(10)                 # 正交化 IRF 也是 0.987829 倍
   vm.forecast(10, sigma_df="unbiased")   # 与 Stata 一致
   ```
   Stata：`vec y1 y2 y3, lags(2) rank(2)`，`fcast compute F_, step(10)`，`irf create ...`，
   `irf table oirf`。0.987829² = 242/248（T = 248，d = 6）。`sigma_df="unbiased"` 的文档已写明它
   复现 Stata，所以这不是错误；但 `sp.var` 的预测默认跟随 Stata（`se_df="stata"`），`sp.vec` 默认
   却是 ML，同一库内两个默认相反，容易让人以为 VECM 的结果与 Stata 不符。FEVD 与协方差尺度无关，
   两边一致。

## C. 缺功能

1. **C1 Johansen 程序不能加季节和外生虚拟变量。** 书中英国 PPP/UIP 模型（清单 8-1）用
   `ca.jo(..., season=4, dumvar=D)`，丹麦货币需求（清单 8-7）用 `season=4`。StatsPAI 的
   `sp.johansen(data, variables, lags, trend, test, alpha)`、`sp.vec(..., lags, rank, trend)` 和
   `sp.johansen_lrtest` 都没有 `exog=` / `season=`；Stata 的 `vecrank`/`vec` 也没有，但 R 的 urca
   有，Johansen–Juselius 的标准做法就是把中心化季节虚拟变量放进短期部分。本书只能在两边都去掉
   虚拟变量后对照，书中数字因此无法复现。

2. **C2 没有 SVEC、`bh6lrtest`、`cajolst`。** 清单 8-14 至 8-17 的结构 VECM（vars `SVEC`：长期矩阵
   与短期矩阵的零约束、过度识别 LR 检验、自助法 IRF、FEVD）；清单 8-6 的 `bh6lrtest`（部分协整向量
   已知、在子空间内）；清单 8-8 的 Lütkepohl–Saikkonen–Trenkler 检验（`cajolst`，允许水平漂移）。
   Stata 也没有内置命令。

3. **C3 VAR/VECM 诊断不全。**
   - 多元 ARCH-LM 检验（vars `arch.test(multivariate.only=TRUE)`，清单 2-2、4-4、8-11）；
   - fluctuation 稳定性检验（`stability(type="fluctuation")`，清单 2-3）；OLS-CUSUM 可以用
     `sp.cusum_test(data, y, X, method="ols")` 逐方程算，与 Stata `estat sbcusum, ols` 一致；
   - 瞬时因果检验（`causality(var, cause="y2")$Instant`，清单 2-4）；
   - 多元混成检验（`serial.test(type="PT.asymptotic")`）：1.47.0 没有，主分支 `[Unreleased]` 已
     加 `VARResult.portmanteau`；
   - `VECResult` 没有 `normality_test()`（Stata `vecnorm`，vars 对 `vec2var` 的 `normality.test`），
     只有 `lm_test`。

4. **C4 缺若干单位根/协整检验。** ERS 点最优检验（`ur.ers(type="P-test")`，清单 5-3；DF-GLS
   部分已有且一致）、Schmidt–Phillips τ/ρ 检验（`ur.sp`，清单 5-4）、HEGY 季节单位根检验
   （`uroot::HEGY.test`，清单 6-3）、Phillips–Ouliaris Pu/Pz 检验（`ca.po`，清单 7-3）。Stata 也
   没有内置命令。

5. **C5 没有单序列 Jarque–Bera 检验。** 清单 7-1 对长期回归残差做 `jarque.bera.test`，这里只能用
   `scipy.stats.jarque_bera`。StatsPAI 的 JB 只在 `GARCHResult.normality_test()`（标准化残差）和
   `VARResult.normality_test()`（多元）里；`sp.sktest` 是 Stata 的 D'Agostino–Belanger–D'Agostino
   检验，统计量不同。（Shapiro–Wilk 已有 `sp.swilk`，与 Stata `swilk` 一致。）

6. **C6 没有长记忆工具。** 清单 3-2 至 3-4 用 `fracdiff.sim` 模拟 ARFIMA、算 R/S 统计量与
   Hurst 指数、做 GPH 回归。这里用 NumPy 的 MA(∞) 权重模拟，R/S 手算，GPH 用
   `sp.periodogram` + `sp.regress` 拼出（`sp.periodogram` 的默认值与 R `spec.pgram` 相同：线性去趋势、
   10% 余弦锥化，与 Mata 实现一致到 1e-12）。没有 `fracdiff` 式的 ARFIMA 估计、`fdGPH`、`fdSperio`。

7. **C7 `sp.arima(auto=True)` 没有 `ic=` 选项。** 清单 1-3 的 `auto.arima(..., ic="aic")` 按 AIC 选；
   StatsPAI 固定用 AICc，只能自己拟合网格再比较 AIC。

## 不是 StatsPAI 的问题

- **书中数字来自 R 的随机数。** 第 1 章的两个模拟、第 2–4 章全部例子用 R 的 `rnorm`/`dse1`/
  `fracdiff.sim` 生成数据，NumPy 无法复现；这里两边读同一份 NumPy 模拟数据，结果可以精确对照，
  但不是书中的数字。
- **Stata `vec, bconstraints()` 不收敛。** 清单 8-4/8-5 的 H3.2（β 的一列在给定子空间内）和
  H5.2（已知 β 向量）用 Stata 的切换算法估计，迭代 20000 次仍不收敛，LR 统计量 16.8328、13.7491；
  用 Johansen 的闭式特征值解（Mata，`stata/jolr.mata`）得 16.6744、2.7508，与
  `sp.johansen_lrtest` 一致到 1e-12。这些例子对照的是 Mata 闭式解。
- **Stata `svar` 默认初值停在差的局部极大值。** 清单 2-8 的 A 模型（A 对角为 1、非对角自由，
  B = I）在默认初值下停在对数似然 −1677.79（a₁₂ = a₂₁ = 1.65），过度识别 LR 1008；从网格初值
  出发，最好的解是 −1174.8901，即 StatsPAI 的结果（另一个局部极大 −1174.9724 是非对角元素大致
  对调的解）。
- **约定差异，已对齐。** vars 和 StatsPAI 的 VAR 线性趋势从第一个估计样本点记为 1，Stata 的
  `exog(t)` 按同样方式构造；Stata 读 CSV 会把变量名 `U` 改成小写 `u`；vars `causality()` 的 F 检验
  分母自由度是 K·(T − Kp − 1)，StatsPAI `.granger_test()` 是单方程的 T − Kp − 1（与 Stata
  `var, small` 后的 `test` 相同）；`vars::predict` 不含参数不确定性，这里用
  `param_uncertainty=True` 对照 Stata `fcast compute`。
- **书中清单 3-4 的写法**：`sin(freq/2)` 里的频率是每期周期数而非角频率，标准误用 π/6 而非 π²/6；
  两边都照书中写法计算。
- **R 的 `pacf` 是 Yule–Walker 偏自相关**，`sp.corrgram` 与 Stata `corrgram` 是回归法，二者本来
  就略有差别。
