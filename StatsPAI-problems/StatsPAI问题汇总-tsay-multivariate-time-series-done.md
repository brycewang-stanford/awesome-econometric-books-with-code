# StatsPAI 问题汇总 — Tsay《Multivariate Time Series Analysis with R and Financial Applications》（2014）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：
  - `VARResult.vcov`、`VARResult.portmanteau()` 和 `VECResult.params` 已在主分支（C4、C5、C6 标为"主分支已有"）。
  - `sp.factor(method="ml")` 的因子排序（A1）在主分支没有改。
  - 下面其余缺功能在主分支也没有。
- 范围：作者 R 会话 `rcommands_ch1.txt`–`rcommands_ch7.txt`（MTS 包）。
  - 脚本在 [`books/tsay-multivariate-time-series/`](../books/tsay-multivariate-time-series/)。
  - 逐例报告见 [`parity/PARITY.md`](../books/tsay-multivariate-time-series/parity/PARITY.md)（105 ✅ · 0 ⚠️ · 1 ❌）。唯一的 ❌ 就是 A1。
  - 第 4 章（Kronecker 指数、SCM）整章没有 StatsPAI 对应。
- 复现数据：`read(...)` 来自 `books/tsay-multivariate-time-series/mts_data.py`，从 Tsay 的芝加哥大学主页下载到 `~/.cache/mts-data`。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.factor(method="ml")` 按载荷平方和给因子排序（R `factanal` 的顺序），Stata `factor, ml` 按 Ψ^{-1/2}RΨ^{-1/2} 的特征值排序；十只股票的例子里第 2、3 列对调，而文档写的是 "reproduces Stata's `factor`" | 与 Stata 不一致（文档声称一致） | 6 |
| C1 | 没有 VMA / VARMA 估计（条件或精确似然）、没有 `Eccm`、没有季节 VARMA（`sVARMA`） | 缺功能 | 3, 6 |
| C2 | 没有 Kronecker 指数和标量分量模型（SCM）的设定与估计 | 缺功能 | 4 |
| C3 | 没有带零约束的 VAR / VARX / ECM / 带 VAR 误差的回归（MTS `refVAR`、`refVARX`、`refECMvar1`、`refREGts`；Stata `var, constraints()`） | 缺功能 | 2, 5, 6 |
| C4 | 1.47.0 的 `VARResult` 没有系数协方差矩阵，`sp.test` 拒绝 VAR 结果，MTS `VARchi` 那样的联合零假设检验做不了 | 缺功能（主分支已有 `vcov`） | 2 |
| C5 | 1.47.0 没有多元 Ljung–Box（MTS `mq`、`MTSdiag`）。主分支的 `VARResult.portmanteau()` 只用于 VAR 残差，不能对任意多元序列（如平方序列）做 | 缺功能（主分支部分已有） | 2, 3, 7 |
| C6 | 1.47.0 的 `VECResult` 没有 `params` / `std_errors`，只能从 `.coefs`、`.beta`、`.beta_se` 拼 | 不便（主分支已有） | 5 |
| C7 | 没有多元 ARCH 检验（MTS `MarchTest`：Q(m)、秩检验、Q_k(m) 及其稳健版本） | 缺功能 | 7 |
| C8 | 没有多元波动率模型：EWMA、BEKK、Cholesky 波动率、DCC（Tse–Tsui、Engle）、GO-GARCH、t-copula、共同波动率，也没有模型检验 `MCHdiag` | 缺功能 | 7 |
| C9 | `sp.bvar` 只有 Minnesota 先验，没有 MTS `BVAR` 的共轭正态先验（精度矩阵 C） | 缺功能 | 2 |
| C10 | 没有由 Φ、Σ 计算 VAR 理论自协方差 Γ_ℓ 的函数 | 缺功能 | 2 |
| C11 | 没有 VARX 阶数 (p, m) 的联合选择（`VARXorder`）、带 VAR 误差的回归（`REGts`）、VAR 缺失值估计（`Vmiss`、`Vpmiss`） | 缺功能 | 6 |
| C12 | 没有约束 / 分层因子模型（`hfactor`）和渐近主成分（`apca`，T×T 矩阵的特征分解） | 缺功能 | 6 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 13 条逐条处理完毕：4 条已修，3 条此前已修，6 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ts_state.py` 和 `tests/test_book_dec08_ts_var.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.factor` 新增可选的 `order="r"` / `"stata"`，docstring 不再声称 ML 因子按 Stata 的顺序。`order="stata"` 时载荷与 Stata `factor ..., ml factors(3)` 一致到 1e-7，e(Ev)（2.290271、1.849341、2.213383）一致到 1e-7，ll −36.23755955 一致到 1e-9。默认仍是 R `factanal` 的顺序，现有输出不变 |
| C1 | 未做 | 新功能（VMA / VARMA、`Eccm`、季节 VARMA），留待后续一轮 |
| C2 | 未做 | 新功能（Kronecker 指数与 SCM），留待后续一轮 |
| C3 | 此前已修 | 主分支 `sp.var(..., exog=, constraints=["[a]L2.b = 0"])` 可加零约束，`sp.vec` 有 `alpha_constraints=` / `beta_constraints=`。`refVAR` 式按 t 阈值自动精简和 `REGts` 仍没有，留待后续 |
| C4 | 此前已修 | 主分支 `VARResult.vcov` 可用，`sp.test(v, "[a]L1.b = 0")` 给出 chi2 1.856、p 0.173 |
| C5 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.mq`，可对任意多元序列做多元 Ljung–Box。`MTS::mq(resid, 6, adj=32)` 的 Q(6) 77.330701619，六行全部一致 |
| C6 | 此前已修 | 主分支 `VECResult` 有 `params`、`std_errors`、`tvalues`、`pvalues`、`vcov` |
| C7 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.march_test`，与 `MTS::MarchTest` 一致：5.87310619 / 5.87919502 / 87.75241013 / 81.99361985 |
| C8 | 未做 | 新功能（多元波动率模型），留待后续一轮 |
| C9 | 未做 | 新功能（`sp.bvar` 的共轭正态先验），留待后续一轮。本轮 `sp.bvar` 只加了 `prior_mean=` |
| C10 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.var_autocov`（伴随形式的 Lyapunov 方程，精确解）和 `VARResult.autocov`，与 `MTS::VARMAcov(trun=600)` 一致到 1e-12，Γ0[1,1] 1.35379368535829 |
| C11 | 未做 | 新功能（VARX 阶数联合选择、`REGts`、VAR 缺失值估计），留待后续一轮 |
| C12 | 未做 | 新功能（分层因子模型、渐近主成分），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 与 Stata 不一致

1. **A1 ML 因子分析的因子顺序与 Stata 不同。** 书中 6.6 节，十只股票的对数收益：
   ```python
   import numpy as np, statspai as sp
   from mts_data import read
   st = read("m-tenstocks"); rtn = np.log(st.iloc[:, 1:11] + 1)
   rtns = rtn / np.sqrt((rtn ** 2).sum() / (len(rtn) - 1))
   fa = sp.factor(rtns, method="ml", n_factors=3)
   fa.loadings.loc["TXN"]   # 0.713841  -0.132346  0.417283
   fa.uniqueness["TXN"]     # 0.298791
   ```
   Stata：
   ```stata
   factor TXN-GS, ml factors(3) tolerance(1e-10) ltolerance(1e-12)
   matrix list e(L)         // TXN: .713864  .417253  -.132342
   ```
   - 唯一性（uniqueness）与 Stata 一致到 1e-5（`ex6_6_factanal` ✅）。
   - 三列载荷数值上也相同，只是第 2、3 列的位置不同：
     - StatsPAI（`factor.py` 第 500–502 行）按列平方和 4.061、1.228、0.854 排序，这是 R 和书中的顺序；
     - Stata 按 L'Ψ^{-1}L 的对角元 17.20、3.52、2.64 排序。
   - `sp.factor` 的 docstring 写的是 "it reproduces Stata's `factor`"，但 ML 方法下不成立（`ex6_6_loadings` ❌）。
   - 建议二选一：
     - 加一个 `order="stata" | "r"` 选项；
     - 或者把 docstring 改成"按 R 的顺序"。

## C. 缺功能

1. **C1–C3（VARMA、SCM、约束模型）。** 第 3、4 章和第 6 章开头的大部分例子都依赖它们，port 只保留了：
   - 交叉相关矩阵；
   - VAR 阶数选择；
   - 无约束 VAR；
   - Johansen / VECM；
   - 主成分、因子分析、扩散指数预测。
   书中的 IRF / FEVD 用的是 `refVAR` 精炼后的模型，port 改用无约束 VAR(2)，并在脚本里写明。
2. **C4 VAR 的系数协方差。** 1.47.0 里 `sp.test(v, ...)` 对 `VARResult` 报"no covariance matrix"。主分支已加 `vcov`。
3. **C5 多元组合检验。**
   - 主分支的 `portmanteau(lags, adjusted)` 是 R `vars::serial.test(type="PT.asymptotic"/"PT.adjusted")`。
   - MTS `mq(x, lag, adj)` 还用于：
     - 原始序列（检验是否有序列相关）；
     - 平方序列（`MarchTest` 的 Q_k(m)）。
   - 建议提供一个独立函数，对任意多元序列计算，并能扣除拟合参数的自由度。
4. **C7 多元 ARCH 检验。** `MarchTest` 的第一项（e_t = a_t'Σ^{-1}a_t − k 的 Ljung–Box Q(m)）在 port 里由 NumPy + `sp.ljungbox` 手工完成：
   - IBM 与标普的 Q(10) = 38.06663；
   - 十分位收益 VAR(1) 残差的 Q(10) = 244.7878；
   - 两者都与书和 Stata `wntestq` 一致。
   其余三项（秩检验、Q_k(m) 及其 5% 截尾稳健版）没有做。
5. **C8 多元波动率。** 第 7 章只能做到 `dccPre` 的第一步：逐序列 GARCH(1,1)，与书和 Stata 一致到书中印出的位数。
6. **C9–C12。** 见上表，port 中都列为 Not covered。

## 不是 StatsPAI 的问题

以下差异来自 MTS 的约定或 Stata 的默认设置。port 已在脚本里说明或复现，记录备查。

- **`VARorder` 的信息准则。** MTS 在共同样本（T_c = n − 13）上求 ln|Σ̃_p|，惩罚项却用全长 n，也不含似然常数。
  - 由 `sp.varsoc` / `varsoc` 的对数似然可以精确换算：ln|Σ̃_p| = −2ℓ_p/T_c − k(1 + ln 2π)。
  - 书中各表因此逐位复现（`*_mts` 各例）。
  - `VARorderI` 的定义不同，未复现。
- **MTS `VAR` 的两个除数。** 系数标准误用 T − (kp + 1)，等于 `sp.var(se_df="r")` 和 Stata `var, dfk`；残差协方差用 T。
- **`ECMvar1` 的数据构造。** MTS 有三处特殊做法：
  - 一阶差分在第一行补 0（`dx = rbind(rep(0, k), dx)`）；
  - 样本从 t = p 开始，所以第一行用到这个 0；
  - 不含常数时把 w_t 去均值。
  port 在 Python 和 Stata 中按同样方式构造数据，系数与书一致：
  - α_aaa = −0.00098，α_baa = 0.06361；
  - 5.6 节的常数为 −0.03253、−1.53715、−0.02627、0.58187。
  标准误的除数不同：MTS 用 T，`sp.regress` / `regress` 用 T − k。
- **`VARpred` 的标准误不含参数不确定性。** Stata `fcast compute` 和 `forecast(param_uncertainty=True)` 都含。两种都在脚本中给出。
- **`princomp` 的协方差除以 n**，`sp.pca` 和 Stata `pca` 除以 n − 1。比例和特征向量相同，特征值差 n/(n − 1) 倍。
- **Stata `factor, ml` 的默认容差。** 默认设置停在离最大值约 1e-4 处：
  - 唯一性差 1e-4；
  - ML 差异函数 0.476097526108，StatsPAI 的解为 0.476097526064，StatsPAI 的更优。
  Stata 加 `tolerance(1e-10) ltolerance(1e-12)` 后与 StatsPAI 一致。
- **交叉相关的滞后方向。** `sp.xcorr(x, y)` 的 lag l 是 corr(x_t, y_{t−l})，Stata `xcorr x y` 的方向相反。StatsPAI 文档已说明；port 的 `pxcorr.ado` 翻转了滞后标签。
- **MTS `ECMvar1` 的协整向量。** 书中用非线性最小二乘得到 β = −0.8865275（SE 0.0055002），`sp.vec` / `vec` 的 Johansen ML 估计为 −0.886505（SE 0.005536）。两者是不同的估计量。
