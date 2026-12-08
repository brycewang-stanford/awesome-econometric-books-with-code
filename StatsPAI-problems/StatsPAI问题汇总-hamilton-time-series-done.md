# StatsPAI 问题汇总 — Hamilton《Time Series Analysis》（1994）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  另用 StatsPAI main（2026-12-08，commit `99e7c11bf`，以 `PYTHONPATH=src` 只读方式导入）重跑了 A1 和 B1，
  并查了 `CHANGELOG.md` 的 `[Unreleased]` 和 main 源码：A1 在 main 上仍在；B1 的“停在边界前、标准误 1e-12、
  无警告”在 main 已修，剩下的是不能放开平稳性约束；C5 在 main 已有。下文每条注明 main 上的状态。
- 范围：RcompHam94（Bell 与 Stigler 的 R 配套包）的 16 个 demo 脚本 `pN.R`（N 为书页码）。脚本在
  [`books/hamilton-time-series/`](../books/hamilton-time-series/)，逐例报告见
  [`parity/PARITY.md`](../books/hamilton-time-series/parity/PARITY.md)（93 项：88 ✅ · 3 ⚠️ · 2 ❌）。
- 复现数据：`read(...)` 来自 `books/hamilton-time-series/ham_data.py`（下载 RcompHam94 的 zip 到
  `~/.cache/ham-data`，读出 7 个 `.rda`，并写出 Stata 用的 CSV）。
- 例题编号带 demo 脚本的页码：`ex21_660_arch2` 是 `p660.R` 中的 ARCH(2)。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.statespace` 在原始尺度（增长率约 0.01、方差约 1e-5）上估计值与 Stata 一致，但标准误全部 NaN，并报 `Converged: False` 和 “Hessian 非正定（最小特征值 −7.81e3）”；数据乘 100 后一切正常（main 仍在） | 算错的标准误 / 误报不收敛 | 13 |
| B1 | `sp.garch` 强制 α₁ + α₂ ≤ 1：联邦基金利率 AR(1)–ARCH(2) 的最大值在 α₁ + α₂ = 1.49（对数似然 −206.51247），StatsPAI 停在边界（−207.35296）；1.47.0 还停在边界最优点之前、α 的标准误 1e-12、无警告（main 已修这一半，约束本身保留） | 约束导致的不同极大值 | 21 |
| C1 | `sp.garch` 的均值方程不能放回归元：书中模型是 y_t = β₀ + β₁ y_{t−1} + u_t 加 ARCH(2) 误差（Stata `arch y L.y, arch(1/2)`），StatsPAI 只能写成 AR(1) 扰动 `ar=1` | 缺功能 | 21 |
| C2 | 没有长记忆工具：GPH 对数周期图回归（R `fracdiff::fdGPH`）、ARFIMA | 缺功能 | 15 |
| C3 | `sp.periodogram` 只有修正 Daniell 平滑，没有滞后窗（Bartlett、Parzen）谱估计 [6.3.15] | 缺功能 | 6 |
| C4 | 没有单变量分布的最大似然拟合（如 t 分布的自由度，R `fitdistr`、Stata `mlexp`），只能借 `sp.gmm` 写得分方程 | 缺功能 / 不便 | 14 |
| C5 | 1.47.0 没有 ARMA 的理论自相关函数和 ψ 权重（R `ARMAacf`、`ARMAtoMA`），第 3 章因此未移植（main 已有 `sp.arma_acf`、`sp.arma_to_ma`） | 缺功能 | 3 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：4 条已修，3 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ts_state.py`、`tests/test_book_dec08_garch.py` 和 `tests/test_book_dec08_spectral.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.statespace` 的有限差分步长只在默认步长使目标变动超过 1 nat 或给出非有限值时才缩小，Hessian、OPG、梯度和收敛判断都用这组步长；其余情形逐位不变。coninc 模型现在 converged 为 True（缩放梯度 5.9e-7，原来 0.853），7 个 SE 与 Stata `sspace` 相对差 7.4e-4 以内（如 phic .104623 对 .104613）。剩下的差来自 Stata 自己的数值 Hessian |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增可选的 `constraints="positive_variance"`，不再要求 α₁ + α₂ < 1。AR(1)–ARCH(2) 达到 ll −202.421857526；Stata 默认停在局部极大 −206.5125，从我们的估计出发（`from(b1, copy)`）收敛到同一个 −202.421857526，SE 一致到 1e-4。默认不变 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增 `exog=`，均值方程可以放 y_{t−1} 这样的回归元（滞后项先生成一列）。书中 `arch y L.y, arch(1/2)`：ll −188.1161994693，与从我们的估计出发的 Stata 一致；Stata 默认停在 −192.26 |
| C2 | 此前已修 | 主分支有 `sp.gph`（`fracdiff::fdGPH`，SE 的除数差异已写进文档）和 `sp.arfima` |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.periodogram` 新增 `method="lagwindow"`，`window="bartlett"` / `"parzen"` / `"tukey"`，截断阶用 `window_lags=`。频率 0 处的密度乘 n 与 `sandwich::kernHAC(bw=13, prewhite=FALSE, adjust=FALSE)` 一致到 1e-12（Bartlett 973.98596511685446），另按 Hamilton [6.3.15] 直接计算核对 |
| C4 | 此前已修 | 主分支有 `sp.fit_distribution(x, "t")`，给出位置、尺度、自由度及其 OIM 标准误 |
| C5 | 此前已修 | 主分支有 `sp.arma_acf` 和 `sp.arma_to_ma` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.statespace` 小尺度参数的标准误为 NaN，并误报不收敛。** 书中 13.4 节（p. 376）消费与收入的
   共同因子模型，σ²_c = 1、无测量误差（与书中十参数模型的最大值相同）：
   ```python
   import numpy as np, statspai as sp
   from ham_data import read
   ci = read("coninc")
   ygr = np.diff(np.log(ci.GYD82.to_numpy())); cgr = np.diff(np.log(ci.GC82.to_numpy()))
   Y = np.column_stack([ygr - ygr.mean(), cgr - cgr.mean()])
   def build(th):
       phic, phi1, phi2, g1, g2, v1, v2 = th
       return {"F": np.diag([phic, phi1, phi2]), "Q": np.diag([1.0, v1, v2]),
               "G": np.array([[g1, 1.0, 0.0], [g2, 0.0, 1.0]]), "R": np.zeros((2, 2))}
   raw = sp.statespace(Y, build, [0.5, -0.2, -0.4, 0.005, 0.005, 9e-5, 2.6e-5],
                       param_names=["phic", "phi1", "phi2", "g1", "g2", "var_s1", "var_s2"])
   print(raw.summary())
   # Log likelihood 1127.396257；Converged: False，max scaled gradient 0.853
   # phic 0.526786, phi1 -0.252415, phi2 -0.447881, g1 0.00449537, g2 0.00471302,
   # var_s1 8.98792e-05, var_s2 2.60912e-05；se 全部 NaN
   # Note: The Hessian ... is not positive definite (smallest eigenvalue -7.81e+03)
   ```
   Stata：
   ```stata
   constraint 1 [ygr]e1 = 1
   constraint 2 [cgr]e2 = 1
   constraint 3 [/state]var(fc) = 1
   sspace (fc L.fc, state noconstant) (e1 L.e1, state noconstant) (e2 L.e2, state noconstant) ///
          (ygr fc e1, noconstant noerror) (cgr fc e2, noconstant noerror), ///
          covstate(diagonal) constraints(1 2 3)
   * log likelihood 1127.396257；phic .526786 (.104613)，phi1 -.252415 (.083434)，phi2 -.447881 (.115990)，
   * g1 .00449537 (.00076107)，g2 .00471302 (.00068612)，var(e1) 8.98792e-05 (1.14551e-05)，
   * var(e2) 2.60912e-05 (6.90834e-06)
   ```
   估计值和对数似然与 Stata 一致到 1e-6，说明已到最大值；问题只在数值导数。同一模型把数据乘 100 后
   （载荷 ×100、方差 ×1e4）`sp.statespace` 收敛、标准误换算回来与 Stata 一致到 3e-7（`ex13_376_mle` ✅）。
   推测原因：`timeseries/statespace.py` 的 Hessian 用中心差分，步长 `1e-4 * max(|theta_i|, 1)`；方差
   参数只有 1e-5，步长 1e-4 跨过 0，使 Q 出现负的方差，似然在差分点上无意义，于是 Hessian 非正定、
   标准误 NaN；“scaled gradient 0.853” 也是同一步长算出的梯度。与 Tsay A3（`sp.garch` 的 ω）同一根源，
   那里已改为按参数尺度定步长（见 `[Unreleased]` 中 “Standard errors of likelihood estimators with badly
   scaled regressors” 和 `sp.garch` 两条），`sp.statespace` 还没有改。main（`99e7c11bf`）重跑结果相同。
   建议：步长按参数的尺度（或曲率）设定，例如 `1e-4 * max(|theta_i|, typical_i)`，或在方差参数上用
   对数变换后求导再用 delta 法换回；收敛判断的梯度同样缩放。

## B. 静默行为 / 约定差异

1. **B1 `sp.garch` 的平稳性约束（ARCH(2)）。** 书中 21.1 节（p. 660–664）联邦基金利率，1955:1–2000:12：
   ```python
   from hamfit import window
   y = window(read("fedfunds"), 1955.0, 2000 + 11 / 12).FFED.to_numpy()
   g = sp.garch(y, p=0, q=2, ar=1, vce="oim")
   g.log_likelihood   # -207.35295857725185
   g.params           # mu 4.460364, ar[1] 0.949403, omega 0.030914, alpha[1] 0.741712, alpha[2] 0.258288
   g.std_errors       # alpha[1] 4.69e-12, alpha[2] 1.63e-12（1.47.0）
   ```
   Stata：
   ```stata
   arch y, ar(1) arch(1/2) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
   * log likelihood -206.51247；_cons 4.034495 (.584734)，L.ar .978729 (.004105)，
   * L.arch 1.019855 (.153498)，L2.arch .469996 (.116217)，ARCH:_cons .027125 (.003982)
   constraint 9 [ARCH]L.arch + [ARCH]L2.arch = 1
   arch y, ar(1) arch(1/2) constraints(9) technique(nr) ... vce(oim)
   * log likelihood -207.352935；L.arch .741539，L2.arch .258461（SE .0536）
   ```
   两部分：
   - 1.47.0 停在边界 α₁ + α₂ = 1 上，但没到边界上的最优点（−207.352959 vs −207.352935；α₂ 0.25829 vs
     0.25846），α 的标准误为 1e-12，没有任何警告。**main 已修**：用 main 重跑得到 −207.352935、α₂ 0.258461、
     标准误 0.053556（与 Stata 加约束一致），并发出 `RuntimeWarning`（“the likelihood keeps rising beyond the
     stationarity boundary …”）。
   - 平稳性约束本身仍在：无约束最大值 α₁ + α₂ = 1.49，比边界解高 0.84，Stata 和 R（RcompHam94 的
     `optim`）都不加这个约束；StatsPAI 没有放开约束的选项。与 Tsay A2、Enders B1 同一设计。
   建议：提供一个选项（如 `stationary=False`）只要求方差为正，以便复现 Stata / R 的无约束估计。

## C. 缺功能

1. **C1 `sp.garch` 均值方程不能放回归元。** `p660.R` 的模型是 y_t = β₀ + β₁ y_{t−1} + u_t，u_t 服从 ARCH(2)
   （Stata `arch y L.y, arch(1/2)`）。StatsPAI 只有 `ar=1`，即 y_t = μ + u_t、u_t = ρ u_{t−1} + ε_t（Stata
   `arch y, ar(1)`），这里只能对照后者；书中的回归形式无法拟合。main 的 `garch()` 签名仍无 `x` / `exog`。
   与 Enders C2 相同。

2. **C2 没有长记忆估计。** `p448.R`：
   ```r
   library(fracdiff)
   fdGPH(log(gnptbill[, "GNP"]))
   fdGPH(gnptbill[, "TBILL"])
   ```
   StatsPAI（1.47.0 与 main）没有 GPH（Geweke–Porter-Hudak 对数周期图回归）、Robinson 局部 Whittle 或
   ARFIMA。Stata 有 `arfima`（ML，不同估计量）；GPH 需 SSC `gphudak`。第 15 章因此未移植。

3. **C3 没有滞后窗谱估计。** `p167.R` 的图 6.5、6.6 用 Bartlett 窗 q = 12：
   ŝ(ω) = (1/2π)[γ̂₀ + 2 Σ_{j=1}^{q} (1 − j/(q+1)) γ̂ⱼ cos(ωj)]（[6.3.15]）。
   `sp.periodogram` 只能用修正 Daniell 核在频域平滑（`method="smoothed"`），没有在时域加权自协方差的
   滞后窗估计（Bartlett、Parzen、Tukey–Hanning）。main 的 `sp.lrvar(kernel="bartlett")` 只给频率 0 处的
   长期方差。这两个图在脚本里用 NumPy 计算，未对照。建议在 `sp.periodogram` 加 `method="lagwindow"`、
   `window=`、`bandwidth=`。

4. **C4 没有单变量分布的最大似然拟合。** `p410.R` 用 ML 估计 t 分布的自由度 ν（与 GMM 对比）。StatsPAI
   没有 `fitdistr` 式的函数；脚本用 `sp.gmm` 以得分方程恰好识别来求 ML，估计与 Stata `mlexp` 一致，
   标准误差 n/(n−1)（`ex14_410_ml` ⚠️，见下节）。建议提供 `sp.fit_distribution(x, "t")` 之类的接口，给出
   OIM 和稳健标准误。

5. **C5 1.47.0 没有 ARMA 理论自相关函数（main 已有）。** `p50.R` 画书中图 3.3–3.4 的理论自相关
   （[3.3.12]、[3.4.36]，并与 R `ARMAacf` 对照），`p4.R`、`p15.R` 画动态乘数（ψ 权重）。1.47.0 没有对应
   函数；main 的 `[Unreleased]` 已加 `sp.arma_acf`、`sp.arma_to_ma`、`sp.arma_roots`（与 R `ARMAacf`、
   `ARMAtoMA` 一致）。等发布后可补第 3 章。

## 不是 StatsPAI 的问题

- **Stata `mlexp, vce(robust)` 的小样本修正。** t 分布 ML 的稳健标准误 Stata 乘了 n/(n−1) = 500/499，
  `sp.gmm` 不乘，相对差 1e-3（`ex14_410_ml` ⚠️）。约定不同，不是错误。
- **Stata `gmm` 的默认收敛判据**在两步 GMM 的第二步前约 1e-4 处停下；对照时用 `conv_ptol(1e-12)
  conv_vtol(1e-14)`（`conv_nrtol` 在高斯–牛顿下不可用）。
- **Stata `arch` 的默认迭代**停在最大值前；用 `technique(nr) nrtolerance(1e-7)` 等紧容差（见 Tsay 报告）。
- **书中十参数因子模型不可识别。** `p376.R` 的 g_i 与 σ_c 只以乘积 g_i σ_c 出现，且最大值处测量误差
  方差 r_i = 0（Stata var(e) = 1.8e-17，并报 “not concave”）。所以对照的是 σ²_c = 1、无测量误差的等价模型；
  十参数模型只对照对数似然（两边一致到 3.5e-10）。
- **RcompHam94 的数值。** `p660.R` 的 ARCH 和 GMM 用 `optim`（Nelder–Mead）从粗糙初值出发，停在最大值
  之前；`p410.R` 的 `rt(500, 10)` 没有设种子，书中数字无法复现，这里用 NumPy 固定种子的抽样，并存成
  CSV 供 Stata 读取；`p410.R` 的 J 统计量用目标函数处的 S 计算。这些都只作参考，不作对照。
- **`sp.johansen` / `sp.vec` 的 `lags` 是滞后差分的个数**（Stata `lags(p)` 减 1、`ca.jo(K = lags + 1)`），
  与 `sp.var` 的 `lags`（水平滞后）含义不同。文档已写明，这里用 `lags=11` 对应 Stata `lags(12)`。
- **Stata `vec` 不能施加完全已知的 β**（要求至少一个自由参数），PPP 的 β = (1, −1, −1)′ 检验在 Stata 一侧
  用 `var D.p D.ner D.pstar, lags(1/11) exog(L.ec)` 的似然计算 LR，结果与 `sp.johansen_lrtest(beta_known=)`
  一致。
- **本仓库 `tools/compare.py`**：标准误为 NaN 时 `max()` 忽略 NaN，比较结果仍显示 ✅。本书的 A1 因此没有
  把 NaN 标准误的原始尺度拟合列为对照项。建议 compare.py 把 NaN 视为 ❌（这是仓库工具的问题，已另行
  提出）。
