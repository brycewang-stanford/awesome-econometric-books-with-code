# StatsPAI 问题汇总 — Bauwens, Lubrano & Richard《Bayesian Inference in Dynamic Econometric Models》（OUP, 1999）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI 主分支（`fc0722aeb`）`CHANGELOG.md` 的 `[Unreleased]` 和源码：`sp.garch` 的参数仍是
  `y, p, q, mean, presample, vce, ar, dist, model, threshold, in_mean, in_mean_lags, data`，
  `sp.vec` / `sp.johansen` 仍没有外生变量或季节虚拟变量，下面各条都还在。
- 范围：作者公开的 GAUSS 程序（第 7、9 章）和第 8 章数据。脚本在
  [`books/bauwens-bayesian-dynamic/`](../books/bauwens-bayesian-dynamic/)，逐例报告见
  [`parity/PARITY.md`](../books/bauwens-bayesian-dynamic/parity/PARITY.md)（27 ✅ · 0 ⚠️ · 0 ❌）。
- 复现数据：`read(...)` 来自 `books/bauwens-bayesian-dynamic/bld_data.py`（从 Bauwens 主页下载 zip，
  缓存到 `~/.cache/bld-data`）。下面的代码都在该目录下运行。
- 结论：**本书没有发现 StatsPAI 算错的数值。** 本书的核心是贝叶斯后验（异方差回归、ARCH、协整），
  StatsPAI 都没有对应函数，移植时手写 NumPy，与 Stata Mata 的同一计算一致到 1e-8 以上；StatsPAI
  能覆盖的部分（`sp.regress` 的 WLS/OLS、`sp.test` 的 F 检验、`sp.garch` 的无约束 ARCH(3)、`sp.vec`
  的 Johansen 估计、`sp.sumstats`）全部与 Stata 一致。所以下面只有 C 类（缺功能）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | `sp.garch` 的均值方程不能放回归元（书中 7.48、7.64 是 Δy 对 y_{t−1}、Δy_{t−1} 回归、误差为 ARCH/GARCH；Stata `arch dy L.rate L.dy, arch(1/3)` 可以） | 缺功能 | 7.3.6, 7.5 |
| C2 | `sp.garch` 不能对各阶 ARCH 系数加线性约束（书中固定权重 ARCH(3)：α_j = α·w_j；Stata `arch ..., constraints()` 可以），也没有“以前 p 个观测为条件”的似然（`presample` 只有 `"stata"`、`"rugarch"`） | 缺功能 | 7.3 |
| C3 | `sp.vec` / `sp.johansen` 没有外生变量和季节虚拟变量（Stata `vec ..., sindicators(q1 q2 q3)`），书中进口模型的 Johansen 估计只能去掉季节项 | 缺功能 | 9.3.5.2 |
| C4 | 没有方差函数已知形式、参数未知的异方差回归（σ²_t = σ²·z_t^γ，γ 待估）；`sp.regress(weights=)` 只能固定 γ，`sp.bayes_regress` 没有 `weights=`、方差函数或系数截断先验（β > 0） | 缺功能 | 7.2.4 |
| C5 | 没有贝叶斯 ARCH / 协整后验，也没有通用的数值工具：极大似然接口（Stata `ml model` / Mata `optimize()`）、低维后验求积（梯形、Simpson）、griddy-Gibbs 抽样 | 缺功能 | 7, 9 |
| C6 | `sp.garch(dist="t")` 只有标准化 t（尺度 (ν−2)h，要求 ν > 2）；书中 7.64 的 t 分布尺度为 ν·h，ν 的估计为 1.78 < 2（Stata `arch, distribution(t)` 同样只有标准化 t，属扩展需求，优先级低） | 缺功能（低优先级） | 7.5 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 6 条逐条处理完毕：2 条已修，1 条部分修复，1 条不改，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_garch.py`、`tests/test_book_dec08_ts_var.py` 和 `tests/test_book_dec08_nls_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.garch` 新增 `exog=`，均值方程可以放回归元，`mean=False` 对应 Stata `noconstant`。模拟数据上本书形式的 Stata `arch y x1 x2, noconstant arch(1/3)` 对数似然 −1089.89038798，估计差 5e-4 以内，SE 差 2e-3 以内；我们的 ll 最多高 2e-6，是 Stata 提前停止。滞后回归元要先生成一列 |
| C2 | 未做 | 新功能，留待后续一轮。ARCH 各阶系数的线性约束和以前 p 个观测为条件的似然都还没有；`fixed=` 只能把参数固定为给定值 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.vec`、`sp.johansen` 和 `sp.johansen_lrtest` 新增 `exog=` 和 `season=`。对 Stata `vec ..., sindicators(d1 d2)`：ll −1535.21982354508，`_b[D_y3:d1]` .6339216858（se 1.1427967591）；`vecrank, sindicators()` 的迹统计量 121.7774382470 / 58.4103737314 / 15.5733500325 / 2.5046228010 一致；urca `ca.jo(season=4, ecdet="const")` 在 denmark 上 max-eig 30.08745143783 一致 |
| C4 | 部分修复（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.hetregress` / `sp.hetprobit` 的公式写 `0 +` 或 `- 1` 时不再悄悄加常数项，另有 `noconstant=`。书中数据 γ 0.8837221420，等于 Stata `hetregress ..., noconstant het(ln_dtot)` 的 0.88372214（原来 0.883872 是带常数项的值）。`sp.bayes_regress` 的 `weights=` 和系数截断先验没有做，属新功能，留待后续 |
| C5 | 未做 | 通用极大似然部分主分支已有 `sp.mle`（上一轮加入，尚未发布）。贝叶斯 ARCH / 协整后验、低维求积和 griddy-Gibbs 是新功能，留待后续一轮 |
| C6 | 不改 | Stata `arch, distribution(t)` 同样只有标准化 t。尺度为 ν·h、允许 ν < 2 的 t 属扩展需求，报告也列为低优先级，这一轮不做 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## C. 缺功能

1. **C1 `sp.garch` 的均值方程不能放回归元。** 书中式 7.48（`GGARCH.prg`）：
   Δy_t = ρ y_{t−1} + δ Δy_{t−1} + u_t，u_t 为 ARCH(3)。`sp.garch` 的均值方程只有常数、`ar=`（因变量
   自身的滞后）和 `in_mean=`，不接受 y_{t−1}（水平值）这种外生回归元：
   ```python
   import inspect, statspai as sp
   list(inspect.signature(sp.garch).parameters)
   # ['y', 'p', 'q', 'mean', 'presample', 'vce', 'ar', 'dist', 'model', 'threshold',
   #  'in_mean', 'in_mean_lags', 'data']   —— 没有 x= / exog= / formula
   ```
   Stata 可以直接写：
   ```stata
   import delimited using excusdgm.csv, clear
   quietly summarize d_rate
   generate double dy = d_rate/r(sd)
   generate double lev = rate/r(sd)
   tsset _n
   arch dy L.lev L.dy, noconstant arch(1/3)
   ```
   移植时只能把书中的似然手写出来，用 `scipy.optimize` 求极大，与 Mata `optimize()` 对照
   （`ex7_5_mle`、`ex7_6_mle`，✅；估计值 0.4023、0.6792、−0.001271、0.3029 与书中一致）。
   建议：`sp.garch` 增加 `exog=`（或公式接口），对应 Stata `arch depvar indepvars`。

2. **C2 `sp.garch` 不能约束各阶 ARCH 系数，也没有条件似然。** 书中式 7.43（`ARCH.prg`）的方差为
   h_t = ω + 2α Σ_j w_j y²_{t−j}，w_j = 2(p+1−j)/(p(p+1))（p = 3 时为 1/2、1/3、1/6），只有两个自由参数，
   似然以前 3 个观测为条件。`sp.garch(y, p=0, q=3, mean=False)` 只能估无约束的 ARCH(3)（`ex7_3_free`，
   与 Stata `arch y, noconstant arch(1/3)` 一致，✅），且预样本按 Stata 或 rugarch 的约定填充，
   没有“丢掉前 p 个观测”的选项。Stata 至少可以加约束：
   ```stata
   constraint 1 [ARCH]L2.arch = (2/3)*[ARCH]L1.arch
   constraint 2 [ARCH]L3.arch = (1/3)*[ARCH]L1.arch
   arch y, noconstant arch(1/3) constraints(1 2)
   ```
   移植中的固定权重 ARCH(3) 极大似然（`ex7_3_mle`：ω = 0.37719、α = 0.40560）是手写的。
   建议：`sp.garch` 增加 `constraints=`（线性约束）和 `presample="condition"`（以前 max(p, q) 个观测为条件）。

3. **C3 `sp.vec` 没有外生变量和季节虚拟变量。** 书中进口需求模型（§9.3.5.2）的短期部分含常数和三个季度
   虚拟变量。`sp.vec(data, variables, *, lags, rank, trend, alpha)` 没有对应参数：
   ```python
   from bld_data import read
   import numpy as np, statspai as sp
   im = read("imports")
   # ... 构造 m, y, f, x, d（见 ch09_cointegration.py）
   sp.vec(lvi, ["m", "y", "f", "x", "d"], lags=3, rank=2, trend="c")   # 只能不带 q1–q3
   ```
   Stata：
   ```stata
   vec m y f x d, rank(2) lags(4) trend(constant) sindicators(q1 q2 q3)
   ```
   不带季节项时两边一致（`ex9_2_joh`，✅），但那不是书中的模型。建议：`sp.vec` / `sp.johansen` 增加
   `exog=`（无约束外生变量）和 `seasonal=`（或 `sindicators=`）。

4. **C4 没有参数化方差函数的异方差回归。** 书中 §7.2.4（`CDAH.G`）：电力需求对 19 个指示变量回归，
   误差方差 ∝ DTOT^γ，γ 未知，平坦先验；γ 的边际后验在 66 点上用梯形法积分（E(γ|y) = 0.9070，sd 0.1054），
   β 的后验再截断在 β₂…β₁₁ > 0 上。StatsPAI 只能做固定 γ 的 WLS（`ex7_1_wls`，γ = 1，与
   `regress y x1-x19 [aw=1/dtot], noconstant` 一致，✅）；`sp.bayes_regress` 没有 `weights=`、方差函数
   或系数的截断先验。频率学派的对应物——乘性异方差回归，Stata `hetregress y x1-x19, noconstant
   het(ln_dtot)`，即 σ²_t = σ²·exp(γ·ln DTOT) = σ²·DTOT^γ，正是书中模型——StatsPAI 也没有。建议：`sp.hetregress`（乘性异方差，对应 Stata
   `hetregress y x, het(z)`），以及 `sp.bayes_regress` 的 `weights=` 和系数截断先验。

5. **C5 没有贝叶斯 ARCH / 协整后验，也没有通用数值工具。** 本书第 7、9 章的后验（式 7.43、7.48、7.49；
   Bauwens–Lubrano 协整后验核 |β'W₀β|^{l₀}/|β'W₁β|^{l₁}）以及它们的计算方法（梯形、Simpson 求积，
   griddy-Gibbs）在 StatsPAI 中都没有；后验众数需要一个通用的极大化接口（Stata `ml model` 或 Mata
   `optimize()`）。移植全部是手写 NumPy + `scipy.optimize`。建议优先做通用件：`sp.ml`（给定逐观测对数
   似然的极大化，OIM/OPG/稳健方差）、一维/二维求积和 griddy-Gibbs 帮助函数；贝叶斯 VECM 可放在
   `sp.bvar` 一侧。

6. **C6 （低优先级）非标准化 t 的 GARCH。** 书中式 7.64（`GGARCHS.prg`）的 t 分布尺度为 ν·h_t，
   ν 的极大似然估计 1.779（< 2，方差不存在）。`sp.garch(dist="t")` 与 Stata `arch, distribution(t)`
   都是标准化 t（尺度 (ν−2)h_t，ν > 2），所以两边都不能拟合书中模型；移植的 `ex7_6_mle` 是手写似然
   （scipy 对 Mata，✅；与书中 0.0002363、0.2674、0.4908、1.779 一致）。

## 不是 StatsPAI 的问题

记录备查，移植中已按书中程序复现或在 README 中说明：

- **书中程序的 bug（进口模型抽样）。** `Ch9Imports/CVAR.PRG` 的 `POST` 把 `beta[5,2]` 赋值两次、从不给
  `beta[3,2]` 赋值，所以书中 Gibbs 结果里 γ_f 只是它的先验（均值 0.00023、sd 0.1026，条件均值 −3.5e−18）；
  求众数用的 `LPOST` 是对的。移植按 `LPOST` 的核抽样。
- **GAUSS 的 `log` 是常用对数。** 进口程序用 `log`（以 10 为底），印出的 W₀、W₁ 只有用 log10 才能复现；
  θ、α 与后验不受底数影响。
- **标签错误。** `CDAH.G` 印的“correlation between gamma and beta”其实是与第 19 列（β₁₉）的相关。
- **ARCHTEST.g** 的 P_t 用 X'X 而非 (X'X)⁻¹；`ARCH.prg` 印的“kurtosis”是 3·E(y⁴)/E(y²)²；`maxlik`
  印的平均对数似然除以全样本 377，而不是似然中的 374 / 376 项。
- **FIG5C8.DAT** 的 GNP 列错位一个季度（标为 1961.1 的值是 1960Q2→1961Q2 的 100·Δ₄ log），IPI 列对齐。
- **进口模型众数的标准误** 比书中大至多 4%：书中来自 GAUSS `maxlik` 自己的数值 Hessian；Python 与
  Mata 的中心差分 Hessian 互相一致。（Python 一侧步长需取 1e-3·max(|θ|, 1e-3)，1e-4 时接近 0 的 θ₂、θ₄
  的二阶差分不稳定——这是移植脚本的数值细节，与 StatsPAI 无关。）
