# StatsPAI 问题汇总 — Chan, Koop, Poirier & Tobias《Bayesian Econometric Methods》（第 2 版，2019）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：下面各条在主分支上仍然
  存在（`sp.bvar` 的先验均值、`bayes_regress(model="t")` 的固定自由度、`DLMResult` /
  `MarkovSwitchingResult` 的接口都与 1.47.0 相同）。
- 范围：作者网站第 11–20 章的 Matlab 程序（第 1–10 章是解析习题，没有代码）。脚本在
  [`books/chan-koop-bayesian-methods/`](../books/chan-koop-bayesian-methods/)，逐例报告见
  [`parity/PARITY.md`](../books/chan-koop-bayesian-methods/parity/PARITY.md)
  （37 项：29 ✅ · 8 🎲 · 0 ⚠️ · 0 ❌）。🎲 是 MCMC 后验均值或蒙特卡洛概率，在三倍蒙特卡洛标准误内一致。
- 复现数据：`table(...)` 来自 `books/chan-koop-bayesian-methods/bem_data.py`（从作者 Purdue 主页下载
  到 `~/.cache/bem-data`）。书中用时钟种子模拟的数据（SUR、probit、ordered probit、随机前沿、
  `mlcalc.m`）在 `bem_data.py` 里用 NumPy 按同一设计各抽一次，Stata 读同一份 CSV。
- **所有能对照的数字都一致**：没有数值差异类问题。下面是接口问题和缺功能。这本书大部分习题是
  贝叶斯模型的 MCMC 实现，StatsPAI 没有对应函数的，只能对照其极大似然或 OLS 版本（"锚点"）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.mswitch` 的结果 `params` 是 DataFrame，没有 `std_errors`，`tidy()` 抛 `MethodIncompatibility`；要对照只能用 `theta` 和 `vcov` 自己拼 | 接口 | 18 |
| B2 | `sp.dlm(method="mle")` 只给方差的点估计（`variances`），没有标准误；`params` 是最后一期的平滑状态而不是估计的参数；`tidy()` 抛错 | 接口 | 18 |
| B3 | 逆 Wishart 先验的两种写法：`bayes_mixed(re_prior=(df, scale))` 是 IW(df, df·scale)，`bayes_sur(sigma_prior=(df, scale))` 是 IW(df, scale)，同样的元组含义不同 | 接口不一致 | 12, 13 |
| C1 | `bayes_regress(model="t")` 的自由度固定，不能给 ν 设先验一起估计 | 缺功能 | 12 |
| C2 | 没有贝叶斯回归的扩展：已知形式的异方差、AR(p) / MA(1) 误差（`bayes_arima` 不带回归元）、不等式约束、Poisson 变点 | 缺功能 | 12 |
| C3 | `sp.bvar`（Minnesota）的先验均值固定为随机游走（自身一阶滞后 1），不能设成 0；也没有独立 Normal–Wishart 先验的 VAR Gibbs、SSVS-VAR、MCMC 的 TVP-VAR、VAR-SV | 缺功能 | 20 |
| C4 | 没有贝叶斯的门限自回归（未知门限和延迟）、Markov 转换、带 AR(2) 周期的 UC 产出缺口模型、动态因子模型 | 缺功能 | 17, 18 |
| C5 | 没有贝叶斯 ARCH / GARCH、UC-SV、SV-in-mean（只有 `sp.stochvol`） | 缺功能 | 19 |
| C6 | 没有贝叶斯随机前沿、有序处理模型、偏正态回归、Smith–Kohn 变量选择，也没有从 Gibbs 输出算边际似然的 Gelfand–Dey / Chib 估计 | 缺功能 | 14, 15, 16 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 9 条逐条处理完毕：3 条部分修复，1 条已补文档，5 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ts_state.py`、`tests/test_book_dec08_multilevel_mcmc.py` 和 `tests/test_book_dec08_ts_var.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 部分修复（StatsPAI 495cad4e2，未发布） | `MarkovSwitchingResult` 新增 `std_errors`（与 `theta` 对齐，即 Stata e(b) / e(V) 的尺度）、`coef_table` 和自己的 `tidy()`，给出自然尺度上的系数、sigma 和转移概率。对 Stata 18 `mswitch dr y, states(2)`：SE .0889526289、.1065138055 等，sigma .8549157（.0554152），p11 .8670165（.0360364），差 ≤ 1e-5（相对）。`params` 仍是 DataFrame，改成 Series 会破坏 `fit.params["term"]`，要走弃用流程，留给负责人决定。负责人决定（2026-12-08）：`params` 保持表格形式，Stata 顺序的向量用 `theta` / `std_errors`，不为此走弃用流程 |
| B2 | 部分修复（StatsPAI 495cad4e2，未发布） | `dlm(method="mle")` 的 `variances` 新增 OIM 标准误和截断在 0 的 Wald 区间，`DLMResult.tidy()` 给出方差行（Gibbs 用后验 sd 和可信区间）。对 Stata `ucm y, model(llevel)`：uspce 上 var(level) 的 SE .1206007（Stata .1206011），var(y) .6340478（Stata .6340484）。`params` 仍是最后一期的平滑状态，新增别名 `last_coefficients`；是否把 `params` 改成方差要走弃用流程，留给负责人决定。负责人决定（2026-12-08）：`params` 保持最后一期平滑状态，方差在 `variances`，另有 `last_coefficients` |
| B3 | 已补文档（StatsPAI 495cad4e2，未发布） | `bayes_mixed` 的 `re_prior` 与 `bayes_sur` / `bayes_ivreg` 的 `sigma_prior` 三处 docstring 互相引用，写明各自与 Stata `iwishart(d, df, S)` 的对应关系和换算：`sigma_prior=(df, S)` 等于 `re_prior=(df, S/df)`。数值不变 |
| C1 | 未做 | 新功能（t 回归的自由度先验），留待后续一轮 |
| C2 | 未做 | 新功能（异方差、AR / MA 误差、不等式约束、Poisson 变点的贝叶斯回归），留待后续一轮 |
| C3 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.bvar` 新增 `prior_mean=`。对 Stata `bayes, minnfixedcovprior(mean(0,0.5,0.9))`（10 万次抽样），自身滞后和常数项的均值在 4 个 MCSE 以内（gdp:L.gdp .337318 对 .337152，MCSE .00017）。默认输出不变。独立 Normal–Wishart Gibbs、SSVS-VAR、MCMC 的 TVP-VAR 和 VAR-SV 是新功能，留待后续 |
| C4 | 未做 | 新功能（贝叶斯 TAR、MS Gibbs、UC-AR(2) 缺口模型、动态因子模型），留待后续一轮 |
| C5 | 未做 | 新功能（贝叶斯 ARCH / GARCH、UC-SV、SV-in-mean），留待后续一轮。目前只有 `sp.stochvol` |
| C6 | 未做 | 新功能（贝叶斯随机前沿、有序处理、偏正态回归、Smith–Kohn、Gelfand–Dey / Chib 边际似然），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 接口问题

1. **B1 `sp.mswitch` 的结果对象。** 书中 18.5（美国 GDP 增长，2 状态均值转换）的极大似然锚点：
   ```python
   import numpy as np, statspai as sp
   from bem_data import table
   m = sp.mswitch("y", data=table("usgdp"), states=2, model="dr", seed=1)
   type(m.params)          # DataFrame（state, term, estimate, se, ...）
   hasattr(m, "std_errors")  # False
   m.tidy()                # MethodIncompatibility: MarkovSwitchingResult has no estimate table
   m.theta                 # state1:const -.255738, state2:const 1.082015, lnsigma -.186535, q11 -1.004030, q21 2.549859
   np.sqrt(np.diag(m.vcov))  # .277148, .095540, .052216, .495704, .461317
   ```
   Stata `mswitch dr y, states(2)`：`State1:_cons` −.2557379 (.2771475)，`State2:_cons` 1.0820152
   (.0955403)，`lnsigma` −.1865351 (.0522165)，`p11` −1.0040300 (.4957041)，`p21` 2.5498591
   (.4613170)——数字完全一致，只是结果对象不能像其它估计量那样直接用。
   建议：`params` / `std_errors` 给出与 `theta` 同序的 Series（名称可按 Stata 的
   `State1:_cons`、`lnsigma`、`p11`），DataFrame 版本放到 `coef_table` 之类的属性；`tidy()` 返回
   这张表。

2. **B2 `sp.dlm(method="mle")` 没有方差的标准误。** 书中 18.1（美国 PCE 通胀的局部水平模型）：
   ```python
   r = sp.dlm("y ~ 1", data=table("uspce"), method="mle")
   r.variances      # obs 5.733881, state:Intercept 0.212103
   r.params         # Intercept 3.515270  ← 最后一期的平滑水平，不是估计的参数
   hasattr(r, "std_errors")  # False；r.tidy() 抛 MethodIncompatibility
   ```
   Stata `ucm y, model(llevel)`：`var(level)` .2121023 (.1206011)，`var(y)` 5.7338815 (.6340484)。
   点估计一致（相对差 1e-6 以内），标准误 StatsPAI 不给。
   建议：报告方差（或其对数）的 OIM 标准误，`params` 放估计的方差，平滑状态放在
   `last_coefficients` / `smoothed`。

3. **B3 两个逆 Wishart 先验的约定不同。** 两个函数的文档：
   - `bayes_mixed`：`re_prior : (df, scale)` — "``D ~ InvWishart(df, df * scale)``"
   - `bayes_sur`：`sigma_prior : (df, scale)` — "``Sigma ~ InvWishart(df, scale)``"

   书中 13.4 的大鼠模型（`rats_gibbs.m`：Σ⁻¹ ~ Wishart((ρR)⁻¹, ρ)，ρ = 5，R = diag(10², 0.5²)）
   在 `bayes_mixed` 中要写 `re_prior=(5, R)`，同样的先验在 `bayes_sur` 的写法下是
   `sigma_prior=(5, 5 * R)`。都有文档，但同名形状的参数含义不同，照另一个函数的习惯写就会把
   尺度放大或缩小 df 倍，且不报错。
   建议：统一为一种约定（或改名为 `re_prior_mean_scale` 之类以示区别），在两个文档里互相注明。

## C. 缺功能

1. **C1 Student-t 误差的自由度不能估计。** 书中 12.14（`ch13q3_000.m`）给 ν 一个指数先验，
   用 MH 步与 β、h 一起抽样。`sp.bayes_regress(model="t", dof=5)` 只接受固定的 `dof`。Stata
   可以用 `bayesmh ..., likelihood(t({sigma2}, {df}))`。
2. **C2 贝叶斯线性回归的扩展。** 12.13 已知形式的异方差（`ch13q2_000.m`，h_i = h·(1 + α'z_i)⁻²，
   MH-within-Gibbs）；12.15 AR(p) 误差（`ch13q4_000.m`，含 Savage–Dickey；`sp.bayes_arima` 不带
   回归元）；12.16 MA(1) 误差（`linreg_ma1.m`）；12.17 系数的不等式约束（`manufact_gibbs.m`）；
   12.7 Poisson 变点（`count_changepoint.m`）。这里只对照了对应的 OLS 和 `sp.arima` 极大似然。
3. **C3 贝叶斯 VAR。**
   - `sp.bvar` 的 Minnesota 先验均值写死为随机游走（文档："own lag l of variable i in equation i:
     mean 1 if l = 1 else 0"）。书中 20.2（`bvar_minnesota.m`）用均值 0（变量是增长率），无法设置。
     建议加 `prior_mean=`（标量或按变量的向量），Stata `bayes, minnfixedcovprior(mean(...))` 有此选项。
   - 20.1 独立 Normal–Wishart 先验的 VAR Gibbs 和脉冲响应（`VAR.m`、`construct_IR.m`）；
     20.5 SSVS-VAR；20.6 MCMC 的 TVP-VAR（`sp.tvp_var` 是 Kalman / 遗忘因子）；20.7 VAR-SV。
4. **C4 非线性时间序列的贝叶斯版本。** 17.2–17.3 门限和延迟未知的 TAR（`TAR_thresh.m`、
   `TAR_hetero.m`，这里只对照了门限已知时的共轭后验和 `sp.threshold` 的最小二乘版本）；18.5
   Markov 转换的 Gibbs（`Markov_switch.m`）；18.2 带 AR(2) 周期的 UC 产出缺口；18.4 动态因子模型
   （`DF.m`，257 个序列）。
5. **C5 时变波动率。** 19.4–19.5 ARCH(4)、GARCH(1,1) 的 MH 后验（`ARCH.m`、`GARCH.m`）；19.2
   UC-SV 和 SV-in-mean（`UCSV_gam.m`、`SVM.m`）。`sp.stochvol` 可跑 19.1 的 SV 模型，但 Stata 无对照。
6. **C6 其它。** 14.14 贝叶斯随机前沿（`ch14q13.m`）；14.13 有序处理模型；15.9 偏正态回归
   （`skew_normal.m`）；16.9 Smith–Kohn 非参数变量选择；16.3 从 Gibbs 输出算边际似然的
   Gelfand–Dey 与 Chib 方法（解析边际似然 `log_marginal_likelihood()` 已有，且与 Stata Mata 的闭式
   解一致）。

## 不是 StatsPAI 的问题

- **Stata `arima` 默认收敛不够紧。** 12.15 带 AR(1) 误差的回归，Stata 默认设置停在 `_cons`
  .0222448，StatsPAI 是 .0222424（相对差 1.1e-4，⚠️）。Stata 加 `technique(nr) nrtolerance(1e-10)
  tolerance(1e-12) ltolerance(1e-14)` 后到达 .0222424，对数似然 196.29569066（默认停在
  196.29569065），与 StatsPAI 一致。
- **Stata `bayes: mixed` 的随机效应顺序。** `mixed w day || rat: day` 中 `{U0}` 是截距、`{U1}` 是
  斜率，`{U:Sigma,m}` 的先验尺度矩阵要按此顺序写。do 文件第一次写反了，后验均值完全不同
  （day 6.62），改正后与 StatsPAI 一致。
- **Stata 的 MCMC 设置**（记录备查）：`bayes, gibbs : regress` 要求系数共用一个 `mvnormal` 先验块，
  逐个 `normal()` 先验会报 "Gibbs sampling not supported"；`bayesmh` 在 `mvnormal` 似然下系数不能用
  Gibbs，SUR 改为 MH 并加长链到 50,000；`bayes: mixed` 的固定效应用 MH，混合较慢，链长 50,000。
- **Stata 其它命令细节**：`bmaregress` 的 BRIC 写 `gprior(bench)`（不是 `bric` / `benchmark`）；
  `threshold` 的门限值在 `e(thresholds)[1,2]`；在删行后重新编号的数据上 `L2.` 会再丢两期，所以
  `threshold` 要在删行之前用 `if !missing(L2.dy)` 跑；`arima` 报告 σ，σ² 的标准误用 delta 方法。
- **BMA 不做对照。** 16.6 的 BMA 两边都用 MC³ 抽 2⁴¹ 个模型，都不报告包含概率的蒙特卡洛标准误，
  没有诚实的容差；两边的 PIP 相差不超过约 0.01（gdpsh560 1.000 / .9998，equip_inv .964 / .961，
  subsahara .758 / .768），只打印。
- **数据问题**：12.6 需要的 `lightbulbdata.mat` 作者网站没有发布；书中多处数据由程序用时钟种子
  模拟（结果随运行而变）；20.1 的 `US_macrodata.csv` 末尾有 24 行空行，`VAR.m` 实际用第 5–195 期。
