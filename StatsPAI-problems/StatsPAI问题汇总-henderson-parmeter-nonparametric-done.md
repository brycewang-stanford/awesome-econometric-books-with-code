# StatsPAI 问题汇总 — Henderson & Parmeter《Applied Nonparametric Econometrics》（2015）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：`sp.nls` 已接受 `**`、
  加了不收敛警告和按尺度设定的差分步长；CES 的 A1 在主分支上部分改善（见下）。核密度、局部多项式部分
  没有与本书有关的新改动：主分支仍没有多元核回归、LSCV/LCV/AICc 带宽选择、三权核、非参数检验和半参数估计量。
- 范围：作者的 R 脚本 `chapter1–12.replicate.R` 与 `sourcecode/*.R`。脚本在
  [`books/henderson-parmeter-nonparametric/`](../books/henderson-parmeter-nonparametric/)，逐例报告见
  [`parity/PARITY.md`](../books/henderson-parmeter-nonparametric/parity/PARITY.md)。
  本书的大部分内容（多元核回归、混合数据核、带宽选择、非参数检验、半参数、非参数 IV、面板、约束估计）
  StatsPAI 都没有对应函数，只能列为缺功能；能对照 Stata 的是一元核密度、一元局部常数/局部线性回归、
  参数基准模型（NLS、OLS、IV）及其野自助法标准误。
- 复现数据：`read(...)` 来自 `books/henderson-parmeter-nonparametric/anp_data.py`（作者复现页面的 Google Drive
  文件，以及 SemiPar 1.0-4.2 的 `age.income`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.nls` 拟合 CES 时停在平坦脊上、离最小值还差得远（SSR 591.40，最小值 588.47），`model_info` 没有不收敛的标记，也没有警告；主分支改善到 589.38，但仍报 `converged=True` | 优化未收敛（静默） | 5 |
| B1 | `sp.nls` 起点靠近参数边界（δ = 0.9999999）时直接抛出 `numpy.linalg.LinAlgError: SVD did not converge`，没有可读的错误信息（主分支已不再崩溃，并收敛到 588.4688） | 崩溃 | 5 |
| B2 | `sp.nls` 的公式不接受 `**`（只接受 Stata 式 `^`），报错信息 “unexpected '*'” 难以理解（主分支已接受 `**`） | 不便 | 5 |
| C1 | 没有多元核回归（局部常数 / 局部线性 / 局部二次，多个连续回归元），也没有梯度（偏效应）输出；Stata 有 `npregress kernel` | 缺功能 | 5, 6, 8, 11 |
| C2 | 没有混合数据（连续 + 无序/有序离散）核：Aitchison–Aitken、Li–Racine 核，以及离散变量的核密度 | 缺功能 | 7, 8 |
| C3 | 没有数据驱动的带宽选择：核密度的 LSCV、似然交叉验证（LCV），核回归的 LSCV、AICc（Hurvich–Simonoff–Tsai）；`sp.kdensity(bw_method=)` 只有经验法则 | 缺功能 | 1, 2, 5, 8 |
| C4 | `sp.kdensity` / `sp.lpoly` 没有三权核（triweight，(35/32)(1−u²)³） | 缺功能 | 2 |
| C5 | 没有多元核密度和条件核密度（R `np::npudens`、`npcdens`） | 缺功能 | 3 |
| C6 | 没有非参数检验：两密度相等（Li 1996）、参数密度设定（Fan）、独立性、对称性、Silverman 多峰检验；回归设定检验（Ullah 1985、Li–Wang 1998、Horowitz–Härdle）、遗漏变量检验（Lavergne–Vuong）、异方差检验（Zheng） | 缺功能 | 4, 6, 9 |
| C7 | 没有核半参数估计量：Robinson 部分线性模型、单指数模型、核后向拟合的可加模型、光滑系数模型（`sp.dml`、`sp.gam` 是别的估计量） | 缺功能 | 9 |
| C8 | `sp.kernel_iv` 只接受一个处理变量和一个工具变量，不能加外生回归元；没有局部多项式控制函数式的非参数 IV | 缺功能 | 10 |
| C9 | 没有非参数面板估计量：局部线性随机效应 WLS、Wang (2003)、Henderson–Carroll–Li (2008) 固定效应 | 缺功能 | 11 |
| C10 | 没有形状约束的核回归（Racine–Parmeter–Du 约束加权） | 缺功能 | 12 |
| D1 | 回归结果的 `fitted_values`、`residuals` 是方法（要加括号），而 `sp.lpoly` 的 `fitted`、`sp.kdensity` 的 `density` 是属性，同名概念用法不一 | 不便 | 1, 5 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 14 条逐条处理完毕：3 条已修，2 条此前已修，1 条不是问题，8 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_nls_misc.py` 和 `tests/test_book_dec08_risk_nonparam.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nls` 的 `converged` 只在搜索按容差停止、且估计处的相对偏移不超过 1e-5（R `nls` 的准则）时为 True，否则发 `ConvergenceWarning`；平坦脊上的 Gauss–Newton 收尾最多走 500 步（原来 50 步）。书中起点 (1, .5, .25, 1) 的 SSR 从 589.3817 降到 588.46878（低于 scipy 紧容差的 588.4719），偏移仍为 7e-4，所以报告 `converged=False` 并警告。估计处 Jacobian 非有限时报可读的 `NumericalInstability`，不再是裸的 `LinAlgError` |
| B1 | 此前已修 | 主分支从 δ = 0.9999999 出发不再崩溃，收敛到 SSR 588.468776 |
| B2 | 此前已修 | 主分支 `sp.nls` 的公式接受 `**`（`'y ~ {a1}*k**{a2}*h**{a3}'` 可以拟合） |
| C1 | 未做 | 新功能（多元核回归与梯度输出），留待后续一轮 |
| C2 | 未做 | 新功能（混合数据核），留待后续一轮 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.kdensity` 新增 `bw_method="lscv"` / `"lcv"`，`sp.lpoly` 新增 `bandwidth="cv"` / `"aicc"`。准则精确计算、不分箱，先网格搜索再用 Brent 细化。在 np 的带宽处准则值与 R np `npudensbw` / `npregbw`（`nmulti=20`）一致到 1e-9，我们找到的极小值不高于 np 的，带宽相差 ≤ 1e-5（相对），例如 density cv.ls 0.2983002640 对 np 0.2983002346 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.kdensity` / `sp.lpoly` 新增 `kernel="triweight"`，即 (35/32)(1−u²)³。与 statsmodels `KDEUnivariate(kernel="triw")` 的密度差 1.1e-16；测试另核对 ∫K = 1、∫u²K = 1/9、R(K) = 350/429 |
| C5 | 未做 | 新功能（多元与条件核密度），留待后续一轮 |
| C6 | 未做 | 新功能（各类非参数检验），留待后续一轮 |
| C7 | 未做 | 新功能（核半参数估计量），留待后续一轮 |
| C8 | 未做 | 新功能（多处理、多工具变量、带外生回归元的 `sp.kernel_iv` 和控制函数式 NPIV），留待后续一轮 |
| C9 | 未做 | 新功能（非参数面板估计量），留待后续一轮 |
| C10 | 未做 | 新功能（形状约束的核回归），留待后续一轮 |
| D1 | 不是问题 | 有意的设计。误把 `fitted_values` / `residuals` 当数据用时立即报 `TypeError`，提示加括号调用 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 优化未收敛

1. **A1 CES 停在平坦脊上，没有任何提示。** 书中第 5 章（表 5.2）用 `micEconCES::cesEst(vrs=TRUE)`
   拟合 CES：y = γ (δ k^(−ρ) + (1 − δ) h^(−ρ))^(−ν/ρ)，y、k、h 都除以各自均值。
   ```python
   import numpy as np, pandas as pd, statspai as sp
   from anp_data import read
   hp = read("hp.data").dropna()
   d = pd.DataFrame({c: hp[c].to_numpy(float) / hp[c].mean() for c in "ykh"})
   CES = "y ~ {g}*({dl}*k^(-{r})+(1-{dl})*h^(-{r}))^(-{nu}/{r})"
   r = sp.nls(CES, d, start={"g": 1, "dl": 0.5, "r": 0.25, "nu": 1})
   r.params                       # g .99207, dl .9999907, r 10.6513, nu 1.01891
   r.diagnostics["Residual SS"]   # 591.4027
   # 换起点 (1, .5, -.5, 1)：r 10.6416，SSR 591.4087；(.5, .3, 1, .8)：r 10.7417，SSR 591.2736
   ```
   - 真正的最小值：`scipy.optimize.least_squares`（xtol = ftol = gtol = 1e-15）给出 γ .992541、
     δ = 1 − 2e-8、ρ 16.189、ν 1.016428，SSR **588.4719**。按 ρ 剖面：ρ = 10.7 时 SSR 591.31，
     ρ = 15 时 588.56，ρ = 20 时 589.13。
   - StatsPAI 1.47.0 停在 SSR 591.40，三个不同起点停在三个不同的点，都不报不收敛。
   - 主分支（`fc0722aeb`）从同一起点停在 ρ 15.41、SSR **589.3817**，`model_info["converged"]` 为 True，
     仍比最小值高 0.91。
   - Stata `nl (y = {g=1}*({dl=0.5}*k^(-{r=0.25})+(1-{dl})*h^(-{r}))^(-{nu=1}/{r})), eps(1e-12)`
     停在另一个局部极小 ρ = −3.92、SSR 930.64（见“不是 StatsPAI 的问题”）。
   - 怀疑原因：δ 贴着上界 1，ρ 方向极平，信赖域在脊上步长缩到容差以下就停；收敛判据只看步长/相对下降，
     不看梯度。建议：停止时检查标准化梯度，或对 δ 做 logit 变换、对 ρ 做多起点。

## B. 崩溃与不便

1. **B1 起点靠近边界时 SVD 崩溃。**
   ```python
   sp.nls(CES, d, start={"g": 0.99, "dl": 0.9999999, "r": 15, "nu": 1.017})
   # numpy.linalg.LinAlgError: SVD did not converge   （nls.py 第 449 行，计算 Jacobian 的奇异值）
   ```
   1.47.0 中 Jacobian 含 NaN/inf（1 − δ ≈ 1e-7 乘 h^(−15)）时直接崩溃。主分支同一调用收敛到
   SSR 588.4688（γ .992606、ρ 16.465、ν 1.016397），与 scipy 的最小值一致。Stata 在这个起点报
   “cannot calculate derivatives / equation/system not identified”（r(481)）。
2. **B2 公式不接受 `**`。** `sp.nls("y ~ {a1}*k**{a2}*h**{a3}", ...)` 在 1.47.0 报
   `unexpected '*' in '_nls_parameter_a1*k**_nls_parameter_a2*h**_nls_parameter_a3'`；写成 `^` 才行。
   另外不写大括号时报“the formula has no parameter”，提示是清楚的。主分支 CHANGELOG 已写明接受 `**`。

## C. 缺功能

本书的核心方法 StatsPAI 基本都没有，以下各条在本书中都列为 “Not covered”：

1. **C1 多元核回归。** 第 5 章表 5.4、5.5、5.7（LCLS、LLLS、LQLS，回归元 k、h，带梯度、要素份额、
   规模报酬及野自助法标准误）。`sp.lpoly` 只接受一个回归元。Stata：
   `npregress kernel y k h, estimator(constant|linear) kernel(gaussian) bwidth(H, copy)`。
2. **C2 混合数据核。** 第 7 章（离散分布的核估计）、第 8 章表 8.4（k、h 连续，region 无序、year 有序，
   Li–Racine 核）。Stata 的 `npregress kernel` 对因子变量用 Li–Racine 核。
3. **C3 带宽选择。** 作者用 `bobyqa` 最小化 LSCV / 最大化 LCV（密度），LSCV / AICc（回归）。StatsPAI
   的 `sp.kdensity(bw_method=)` 只有 silverman / stata / scott / sheather-jones 等经验或插入法则，
   `sp.lpoly` 没有交叉验证。本书把这些准则翻译成 NumPy（`hpfit.py`），选出的带宽同时交给 StatsPAI
   与 Stata，所以带宽本身不在比较之列。
4. **C4 三权核。** 作者的四种核之一，(35/32)(1−u²)³，|u| ≤ 1。Stata 的 `kdensity`、`lpoly` 也没有。
5. **C5 多元与条件密度。** 第 3 章全部用 `np::npudens`、`npcdens`。
6. **C6 非参数检验。** 第 4 章（`li.test`、`fan.test`、`ind.test`、`symmetry.test`、`bump.r`）、
   第 6 章（`ullah.nls`、`lw.nls`、Lavergne–Vuong、Zheng）、第 9 章（Ullah、Horowitz–Härdle）。
7. **C7 半参数估计量。** 第 9 章：部分线性（时间趋势作为非参数部分）、单指数、可加模型、光滑系数。
8. **C8 非参数 IV。** 第 10 章：第一阶段局部多项式（k 对 h、k1），第二阶段对 (k, h, V̂) 局部多项式并对 V̂
   取平均（控制函数），bootstrap 带宽。`sp.kernel_iv(data, y, treat, instrument)` 没有外生控制变量。
9. **C9 非参数面板。** 第 11 章全部（混合 LCLS/LLLS、随机效应局部线性 WLS、Wang 2003、
   Henderson–Carroll–Li 2008）。
10. **C10 约束核回归。** 第 12 章（`cons_lib.R`，`quadprog`）。

## D. 接口不一致

1. **D1** `sp.regress` / `sp.nls` 的结果：`r.fitted_values()`、`r.residuals()` 是方法；
   `sp.lpoly` 的 `fitted`、`se`，`sp.kdensity` 的 `density` 是属性。写 `np.asarray(r.fitted_values)`
   得到的是方法对象，后面的算术报 “unsupported operand type(s) for /: 'float' and 'method'”。

## 不是 StatsPAI 的问题

1. **作者的 `kdensity()` 除以 (n − 1)h。** `chapter2.code.R` 和 `chapter4.code.R` 的
   `est.den <- solve((n-1)*bw.prod)*colSums(KK.store)` 在不留一（`loo = 0`）时也除以 n − 1，所以书中的
   密度是通常估计（StatsPAI、Stata、R `density()` 都除以 n）的 n/(n − 1) 倍（CO₂ 数据为 152/151）。
   本书对照的是通常估计。
2. **作者自己注明的 `dpi()` 有误。** `chapter2.code.R` 的直接插入带宽函数里有 “this part below is
   incorrect” 的注释；本书按原样翻译（`hpfit.dpi_bw`），只把它当作一个给定的带宽。
3. **第 4 章人力资本除了两次劳动力。** `chapter4.replicate.R` 先 `h <- h/l` 再 `h <- h/l`，正态性检验
   用的是 h/l²。本书照原样保留。
4. **Stata `nl` 的 CES 停在局部极小。** 从起点 (1, .5, .25, 1) 出发，Stata 收敛到 ρ = −3.92、
   SSR 930.64（γ .97461、δ .99989、ν .98818），远差于 ρ ≈ 16 处的 588.47；从靠近最小值的起点出发，
   Stata 无法计算导数（r(481)）。所以 `ex5_2_ces` 的 ❌ 两边都有原因。
5. **第 5 章作者的自助法跳过第 140 次。** `if(jj!=140)` 让第 140 次自助法沿用第 139 次的 Cobb–Douglas
   估计；本书没有照搬（自助法抽样本来就与 R 不同）。
