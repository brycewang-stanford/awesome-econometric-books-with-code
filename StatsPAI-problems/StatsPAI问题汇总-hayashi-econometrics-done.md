# StatsPAI 问题汇总 — Hayashi《Econometrics》（2000）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新发行版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`5f4db8efc`），并把主分支装进临时虚拟环境重跑：
  C1 在主分支上已修好（两处 ❌ 在主分支上与 Stata 一致到 4e-8），其余各条主分支上仍在。
- 范围：hayashir（Lachlan Deer 的 R 包）第 1–4、6 章的 vignette，加上第 1–6、9、10 章实证习题能用原书数据
  做的部分（第 5、9、10 章 hayashir 没有代码，设定是我们自己写的）。脚本在
  [`books/hayashi-econometrics/`](../books/hayashi-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/hayashi-econometrics/parity/PARITY.md)（108 ✅ · 0 ⚠️ · 2 ❌）。
- 复现数据：`read(...)` 来自 `books/hayashi-econometrics/hy_data.py`（hayashir 的 CSV，固定在提交 `753b146`），
  Stata 读同一批 CSV。
- 结论：**没有发现算错的数值或标准误**。110 个比较结果里 108 个与 Stata 一致到 1e-4（104 个到 1e-8 以内），
  两个 ❌ 都是 1.47.0 的 `sp.gmm` 不存协方差矩阵、算不出来（C1，主分支已修）。其余是缺功能。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | `sp.gmm` 的结果不存系数协方差矩阵，`vcov()` 报错，`sp.lincom` / `sp.test` 都不能用（主分支已修，待发布） | 缺功能（已修待发布） | 4 |
| C2 | `sp.sureg` 不能施加线性约束（跨方程约束），书中表 4.4 的对称性约束 SUR 只能借 `sp.gmm` 手写矩条件 | 缺功能 | 4 |
| C3 | 没有线性多方程 GMM 估计量（每个方程可以有自己的工具变量、两步有效权重、J 检验），只能用 `sp.gmm` 手写堆叠矩条件 | 缺功能 | 4 |
| C4 | `sp.regress(robust="hac")` 没有截断核（truncated / Hansen–Hodrick）；1.47.0 只有 Bartlett，主分支加了 Parzen、QS，仍没有截断核 | 缺功能 | 6 |
| C5 | IV-GMM 之后没有 C 统计量（difference-in-Sargan，`ivreg2 ..., orthog()`），无法检验某个回归元是否前定 | 缺功能 | 3 |
| C6 | 没有协整回归估计量（DOLS / FMOLS / CCR，Stata `cointreg`、R `cointReg`），Stock–Watson 的 DOLS 只能手写超前滞后项交给 `sp.regress` | 缺功能 | 10 |
| C7 | `sp.unitroot` 的 ADF 选滞后阶只有 AIC / BIC，没有 Hayashi（Ng–Perron）的序贯 t 规则；ADF 结果的 `z_rho` 是 `None`，没有 ρ 统计量 | 不便 | 9 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 9 条逐条处理完毕：2 条已修，3 条此前已修，1 条不是问题，1 条不改，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_nls_misc.py` 和 `tests/test_book_dec08_ts_var.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 此前已修 | 主分支 `sp.gmm` 的结果存协方差矩阵，`vcov()`、`sp.lincom` 可用 |
| C2 | 此前已修 | 主分支 `sp.sureg(constraints=["[labor_share]lpk_pf = [capital_share]lpl_pf"])` 可加跨方程约束，lincom gamma33 .15938749（SE .02318041），与 Stata `sureg, constraints(1)` 一致。`sp.three_sls` 还没有 `constraints=` |
| C3 | 未做 | 新功能（每个方程有自己工具变量的线性多方程有效 GMM），留待后续一轮 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.regress` 新增 `hac_kernel="truncated"`（别名 `"hansen-hodrick"`），`hac_lags=L` 对 1..L 阶给权重 1；矩阵不定但对角为正时发警告。与 R `sandwich::kernHAC(kernel="Truncated", bw=4, prewhite=FALSE, adjust=FALSE)` 的 SE（0.519615690845364、0.212108294256431）一致到 1e-10，`adjust=TRUE` 对应 `hac_small=True`；Hayashi 的 S = G0 + Σ(Gj + Gj′) 也一致 |
| C5 | 此前已修 | 主分支有 `sp.c_statistic(fit_2sls, orthog="s")`（`ivreg2 ..., orthog()` 的 C 统计量），稳健时为有效 GMM 下 Hansen J 之差。还不接受 `method="gmm"` 的拟合结果 |
| C6 | 未做 | 新功能（DOLS / FMOLS / CCR 协整回归），留待后续一轮 |
| C7 | 已修（StatsPAI 495cad4e2，未发布） | ADF 接受 `lags="seqt"`，即 Hayashi 的序贯 t 规则（在 `max_lags` 的共同样本上按 \|t\| ≥ 1.645 定阶）；ADF 的 `z_rho` = n·ρ/(1−Σζ)，不再是 None。种子序列上与 Stata 循环一致：p = 11，z_rho −1.65069835047502，t −.740106603554095；书中 Lothian–Taylor 数据得 −2.6462787899939 |
| 不便（`gmm` 警告） | 不改 | 警告在一般情形下是对的，不按权重形式降级。跨方程约束的 SUR 现在可以直接用 `sp.sureg(constraints=)`，不必再借 `sp.gmm` 手写，这个警告也就碰不到了 |
| 不便（`residuals`） | 不是问题 | 有意的设计。误把 `result.residuals` 当数据用时立即报 `TypeError`，提示写成 `result.residuals()` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## C. 缺功能

1. **C1 `sp.gmm` 结果没有协方差矩阵（主分支已修）。** 第 4 章表 4.4 之后要算
   γ̂₃₃ = γ̂₁₁ + 2γ̂₁₂ + γ̂₂₂ 的标准误，第 4 章习题要检验两年的教育回报是否相等：
   ```python
   import numpy as np, statspai as sp
   rng = np.random.default_rng(0); n = 200
   x = rng.normal(size=n); z = np.c_[np.ones(n), x, x**2]; y = 1 + x + rng.normal(size=n)
   r = sp.gmm(lambda t, d: (y - t[0] - t[1] * x)[:, None] * z, np.zeros(2), param_names=["a", "b"])
   r.vcov()                    # MethodIncompatibility: This result stores no covariance matrix ...
   sp.lincom(r, "a + b")       # 同样报错
   ```
   Stata：`lincom [labor_share]lpl_pf + 2*[labor_share]lpk_pf + [capital_share]lpk_pf` 给出
   0.15938749（标准误 0.02318041）；`test [lw]education = [lw80]education_80` 给出 χ² = 25.515638。
   StatsPAI 1.47.0：估计值可以由参数直接算出（0.15938749），标准误和 Wald 统计量算不出来。
   CHANGELOG `[Unreleased]` 记有 "`sp.gmm` stores its covariance"；用主分支重跑，标准误 0.02318041、
   Wald 25.515637，与 Stata 一致。发布后这两个 ❌ 会变 ✅（脚本里已经写好了 `sp.lincom` / `sp.test`，
   1.47.0 下走 `except MethodIncompatibility` 分支）。

2. **C2 `sp.sureg` 不能加约束。** Hayashi 4.7 节（Christensen–Greene 超越对数成本函数）的劳动、资本份额方程
   要施加对称性约束 γ₁₂ = γ₂₁：
   ```python
   sp.sureg({"labor_share": ("labor_share", ["lpl_pf", "lpk_pf", "lq"]),
             "capital_share": ("capital_share", ["lpl_pf", "lpk_pf", "lq"])}, data=d)
   # 没有 constraints= / restrict= 参数
   ```
   Stata：`constraint 1 [labor_share]lpk_pf = [capital_share]lpl_pf`，
   `sureg (...) (...), constraints(1)`；R：`systemfit(..., restrict.matrix = ...)`。
   本书的替代做法：把约束写进参数向量，用 `sp.gmm`、权重 (Σ̂ ⊗ S_xx)⁻¹、`method="onestep"`、
   `se="unadjusted"` 得到约束 SUR；Σ̂ 取自约束 OLS（同一 GMM 问题、权重 (I ⊗ S_xx)⁻¹）的残差——
   这正是 Stata `sureg, constraints()` 的做法（试过用无约束 OLS 残差的 Σ̂，与 Stata 差 3e-4）。
   结果与 Stata 一致（系数 7e-8，标准误 1e-9）。但这要用户自己懂 SUR 是 GMM 的特例，还会触发
   "W != S^-1" 的警告（见下面的"不便"）。建议 `sp.sureg(constraints=["[labor_share]lpk_pf = [capital_share]lpl_pf"])`，
   `sp.three_sls` 同理。

3. **C3 没有线性多方程 GMM。** 第 4 章习题把 Griliches 工资方程的首次访谈和 1980 年两年做成一个系统。
   3SLS 有 `sp.three_sls`（与 `reg3` 一致到 2e-11），但 Hayashi 第 4 章的核心估计量——
   多方程有效 GMM（异方差稳健的 Ŝ，两步，J 检验，可以每个方程用不同的工具变量）——没有现成函数，
   只能写
   ```python
   def wage_moments(theta, data=None):
       e1 = y1 - X1 @ theta[:k1]; e2 = y2 - X2 @ theta[k1:]
       return np.column_stack([e1[:, None] * Z, e2[:, None] * Z])
   sp.gmm(wage_moments, np.zeros(2 * k1), W=np.kron(np.eye(2), Szz_inv),
          method="twostep", sandwich_weight="estimation")
   ```
   结果与 Stata `gmm (...) (...), instruments() winitial(unadjusted, independent) twostep` 一致
   （系数 4e-6——最大的相对差在一个接近 0 的系数上——标准误 4e-8，J = 97.647 到 3e-9）。建议 `sp.three_sls(method="gmm")` 或单独的
   `sp.system_gmm`，并允许每个方程的工具变量不同。

4. **C4 HAC 没有截断核。** 第 6 章远期汇率：周数据、30 天预测期，原假设下预测误差是 MA(4)，
   Hayashi 用截断核、4 阶的 Ŝ = Γ̂₀ + Σⱼ₌₁⁴(Γ̂ⱼ + Γ̂ⱼ′)（Hansen–Hodrick）。
   `sp.regress(robust="hac")` 1.47.0 只有 Bartlett（Newey–West），主分支的 `hac_kernel` 只有
   `bartlett` / `parzen` / `qs`。本书的替代做法：`sp.lrvar(x_t e_t, kernel="truncated", bandwidth=4,
   demean=False)` 再手工夹心，与 Stata Mata 的同一公式一致到 1e-13。建议 `hac_kernel="truncated"`
   （注意它不保证半正定，应在结果里提示）。

5. **C5 没有 C 统计量。** 第 3 章习题检验受教育年限是否前定：Hayashi 的 C = J − J₁，两个 J 用同一个
   Ŝ（Stata `ivreg2 ..., gmm2s orthog(education)`）。StatsPAI 没有对应功能。本书用两次 `sp.iv(method="gmm")`
   各自的 Hansen J 相减（与 Stata 两次 `ivregress gmm` + `estat overid` 相减一致），这与 Hayashi 的定义
   渐近等价但有限样本不同。建议 `sp.estat(fit, "overid", orthog=["education"])` 或 `sp.iv(..., orthog=)`。

6. **C6 没有 DOLS / FMOLS。** 第 10 章货币需求：Stock–Watson（1993）的动态 OLS 是 Hayashi 10.5 节的估计量。
   StatsPAI 没有 `sp.dols` / `sp.fmols` / `sp.cointreg`（主分支也没有）。本书把 Δy、ΔR 的前后各 2 期
   写成列，交给 `sp.regress(robust="hac", hac_lags=2, hac_small=True)`，与 Stata `newey` 一致；
   但 Hayashi 的 DOLS 标准误是用残差的长期方差修正 OLS 标准误，这一步没有现成函数。
   建议 `sp.cointreg(y, x, method="dols", leads=, lags=, lrvar_kernel=)`，对照 Stata `cointreg`（SSC）
   或 R `cointReg::cointRegD`。

7. **C7 ADF 的滞后阶规则和 ρ 统计量。** Hayashi 9.4 节推荐从 p_max = ⌊12(T/100)^{1/4}⌋ 开始的序贯 t 规则
   （最后一阶 |t| < 1.645 就去掉）。`sp.unitroot(lags=)` 只有整数、`"aic"`、`"bic"`（主分支加了
   `"auto"`、`"hobijn"`，DF-GLS 的 `lag_table` 有 `last_lag_pvalue`，ADF 没有）。本书用 `sp.regress`
   在共同样本上循环实现。另外 ADF 结果的 `z_rho` 是 `None`，没有 Hayashi 的
   ρ^μ = T(ρ̂ − 1)/(1 − ζ̂₁ − … − ζ̂ₚ)；1.47.0 的结果也不带 ζ̂（主分支有 `regression`），本书用 `sp.regress`
   重跑 ADF 回归来算（与 Stata 一致）。

## 不便（不影响数值）

- `sp.gmm(se="unadjusted")` 在权重不是 Ŝ⁻¹ 时警告 "the weighting matrix is not efficient"。
  对 SUR / 3SLS 这类在条件同方差下有效的权重 (Σ̂ ⊗ S)⁻¹，(D′WD)⁻¹/n 正是教科书的方差，警告是误报。
  可以考虑在用户给的 W 是 Kronecker 形式、或用户显式说明 `se="unadjusted"` 时降级为提示。
- `result.residuals` 和 `result.fitted_values` 是方法（要加括号），不是属性；statsmodels 和
  linearmodels 用户第一次写 `fit.residuals ** 2` 会得到 TypeError。

## 不是 StatsPAI 的问题

- hayashir 第 6 章 vignette 的 `vcovHAC(mkt_eff, lag = 4, prewhite = FALSE)`：`lag` 不是 `vcovHAC` 的参数，
  被静默忽略，实际用的是 QS 核、Andrews 带宽，不是 vignette 说的"4 阶"。本书没有比较这一版本。
- hayashir 第 2 章 vignette 用 (P_t/P_{t-1} − 1) × 1200 近似通胀；Hayashi 用 [(P_t/P_{t-1})^{12} − 1] × 100，
  只有后者给出书中的 0.82 / 2.847 和 1.015 (0.112)。两种都比较了，都与 Stata 一致。
- hayashir 第 5 章的页面说该章没有实证部分；作者 zip 的 `ch5/README.ASC` 说明第 5 章有实证习题
  （`FIXED.ASC` 是为固定效应估计整理的数据）。
- 仓库工具 `tools/compare.py` 把名为 `rho` 的项当作辅助参数（`AUX`）跳过，导出名为 `rho` 的数字时会报
  "3 StatsPAI terms vs 4 Stata terms"。本书改名为 `b_zlag` 绕过。
