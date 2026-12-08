# StatsPAI 问题汇总 — Blair, Coppock & Humphreys《Research Design in the Social Sciences》（2023）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：`sp.prtest(correct=)`（R `prop.test` 的连续性校正）
  已在其中，所以不计入下表。也查了 StatsPAI 主分支源码（`fc0722aeb`）：`sp.lm_lin` 仍没有 `weights`，
  `sp.regress(dfadjust=True)` 仍拒绝 `weights=`，`sp.randomize` 仍不能按块设概率或人数。
  `MEGLMResult` 缺 `std_errors` 的问题在主分支已经有了（`std_errors` 属性），不计入。
- 范围：书中 72 个 design declaration（DeclareDesign）中 StatsPAI 和 Stata 都能算的部分，加上
  Clingingsmith 等（2009）、Foos 等（2021）、Bonilla & Tillery（2020）三份真实数据的分析。脚本在
  [`books/blair-coppock-humphreys-research-design/`](../books/blair-coppock-humphreys-research-design/)，
  逐例报告见 [`parity/PARITY.md`](../books/blair-coppock-humphreys-research-design/parity/PARITY.md)（157 ✅ · 0 ⚠️ · 0 ❌）。
- 做法：每个 design 用 NumPy 模拟一次（种子由名字决定），写成 CSV；StatsPAI 和 Stata 对同一批数据逐份估计，
  再算 bias、RMSE、power、coverage 等诊断量。所以诊断量一致意味着几百次估计的点估计、标准误、p 值和区间都一致。
- 复现数据：模拟数据由各章脚本写到 `~/.cache/rdss-data/sim/`（`rdss_sim.py`），真实数据由 `rdss_data.py`
  从 CRAN rdss 1.0.16 下载。

本书在 StatsPAI 上的数值**全部与 Stata 一致**（见上面的计数），下面没有“算错的数值”。问题都是缺功能：
书里的 R 代码能直接写，StatsPAI 要绕路或做不了。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | `sp.regress(vce="cr2", cluster=, dfadjust=True)` 不接受 `weights=`（`MethodIncompatibility`）；Stata 18 `regress [aw=w], vce(hc2 cl, dfadjust)` 和 estimatr `lm_robust(weights=, clusters=)` 都能算 Bell–McCaffrey 自由度 | 缺功能 | 9 |
| C2 | `sp.lm_lin` 没有 `weights` 参数（estimatr `lm_lin(weights=)`），加权的 Lin 估计量只能用 `sp.regress` 手写中心化交互项 | 缺功能 | 18 |
| C3 | `sp.randomize` 不能按块设不同的处理概率或处理人数（randomizr `block_ra(block_prob=, block_m=, prob_unit=)`），也没有块内整群分配（`block_and_cluster_ra`）和抽样函数（`complete_rs`、`strata_rs`、`cluster_rs`、`strata_and_cluster_rs`） | 缺功能 | 9, 15, 18 |
| C4 | 没有一般的自定义似然最大化（R `bbmle::mle2`、Stata `mlexp` / `ml model`），书中 19.2 的结构模型无法移植 | 缺功能 | 19 |
| C5 | 没有设计声明 / 诊断的工具（DeclareDesign 的 `declare_*`、`diagnose_design`、`redesign`）；本书的诊断量要自己写循环（`rdfit.py`） | 缺功能（建议） | 全书 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 5 条逐条处理完毕：2 条已修，1 条部分修复，1 条此前已修，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_nls_misc.py` 和 `tests/test_book_dec08_discovery.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 部分修复（StatsPAI 495cad4e2，未发布） | 有聚类时已修：`vce="cr2", cluster=, dfadjust=True` 接受 `weights=`，与 Stata 18 `regress y z x [aw=w], vce(hc2 cl, dfadjust)` 一致到 1e-10（se_z .262466357159109，BM 自由度 7.07219677812201，p .005643208337194）。不聚类的 `robust="hc2", dfadjust=True` 带权重仍拒绝：SE 与 Stata 相同，但 Stata 加权 HC2 的自由度（z 为 46.535）的口径没能复现（我们得 42.27），宁可拒绝也不给不同的数。estimatr 的加权 CR2 与 Stata 不同，以 Stata 为准。负责人决定（2026-12-08）：不聚类的加权 HC2 dfadjust 继续拒绝，Stata 的自由度口径无法复现时不给数 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.lm_lin` 新增 `weights=`，协变量按加权均值中心化，与 estimatr 相同；`blocks=` 路径也接受权重。HC2 下 1.00939171451760（SE .227025542775983，p 4.0952796e-5），与 Stata `regress ... [aw=w], vce(hc2)` 和 R `estimatr::lm_lin(weights=)` 一致 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.randomize` 新增 `block_prob=`（含每臂一行的 `block_prob_each` 形式）、`block_m=` 和 `prob_unit=`；新增 `sp.random_sample`，覆盖 `simple_rs`、`complete_rs`、`strata_rs`、`cluster_rs`、`strata_and_cluster_rs`。计数与 randomizr 2.0.1 一致。块内整群分配（`strata=` + `cluster=`）1.47.0 已有。默认抽样不变 |
| C4 | 此前已修 | 主分支已有 `sp.mle(loglik, start, data, vce=...)`（上一轮加入，尚未发布），可以移植 19.2 的结构模型。还没有参数上下界 |
| C5 | 未做 | 新功能（DeclareDesign 式的声明与诊断框架），工作量大，留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

无。所有能在两边计算的估计量（HC2 / CR1 / CR2 的 OLS、Neyman 差值、分块差值、整群差值、2SLS、Lin 估计、
logit / probit 平均边际效应、`melogit`、`rdrobust`、`did_multiplegt`、REML / 固定效应 meta 分析、比例检验），
单次估计和 100–500 次模拟上的诊断量都与 Stata 一致（相对差 ≤ 1e-4，即 PARITY.md 的 ✅）。

## B. 约定差异

无需列出。需要说明的一点：estimatr 的 `lm_robust(clusters=)` 默认是 CR2 加 Bell–McCaffrey 自由度，
`sp.regress(vce="cr2", cluster=)` 默认用 G − 1 自由度（与 Stata `vce(hc2 cl)` 不加 `dfadjust` 时相同），
要 `dfadjust=True` 才与 estimatr 一致；`sp.difference_in_means(cluster=)` 则默认就是 Bell–McCaffrey。
这是文档里写明的选项，不算问题。

## C. 缺功能

1. **C1 加权回归不能用 Bell–McCaffrey 自由度。** 书中 9.7 节（Foos 等 2021，按街道整群、按选区分块的实验）：
   ```python
   import pandas as pd, statspai as sp
   from rdss_data import read
   foos = read("foos_etal")
   sp.regress("marked_register_2014 ~ treat + C(ward)", data=foos, weights="weights",
              cluster="street", vce="CR2", dfadjust=True)
   # MethodIncompatibility: regress: weights= is not implemented with dfadjust=True.
   r = sp.regress("marked_register_2014 ~ treat + C(ward)", data=foos, weights="weights",
                  cluster="street", vce="CR2")
   # treat 0.0283333, s.e. 0.0183859（与 Stata 一致），p 0.12383，95% CI [−0.0077739, 0.0644405]（G − 1 = 612 自由度）
   ```
   Stata：
   ```stata
   regress marked_register_2014 treat i.wd [aw = weights], vce(hc2 st, dfadjust)
   * treat .0283333  s.e. .0183859  p 0.125  95% CI [−.0079034, .06457]
   ```
   点估计和标准误一致，只差自由度。本例 613 个街道，差别在 p 值的第三位；整群少的时候差别会大很多，
   而书中 18.5 节（10 个群）正是这种情形（无权重时 `dfadjust=True` 可用，已与 Stata 一致）。
   估计原因：`ols.py` 中 `_refuse_weights(weights, "dfadjust=True")`，加权的 Bell–McCaffrey 自由度未实现。

2. **C2 `sp.lm_lin` 没有权重。** 书中 18.4 节（分块概率 0.2 / 0.5，逆概率加权的 Lin 估计）：
   ```python
   import rdss_sim as rs, statspai as sp
   s = rs.simulate("d18_4", rs.draw_18_4, 500); d = s[s.sim == 1].copy()
   sp.lm_lin(d, "Y", "Z", ["X"], weights="ipw")
   # TypeError: lm_lin() got an unexpected keyword argument 'weights'
   d["Xc"] = d.X - d.X.mean()
   sp.regress("Y ~ Z * Xc", data=d, weights="ipw", vce="hc2").params["Z"]   # 0.169042，s.e. 0.026325
   ```
   Stata：`regress y z xc zxc [aw = ipw], vce(hc2)` 给出同样的 0.169042 和 0.026325。
   绕法可行，但要自己中心化协变量、自己写交互项；协变量多或是因子时容易出错。

3. **C3 随机化与抽样函数不全。** 书中大量设计用到：
   - 9.6、18.4：`block_ra(blocks = X, block_prob = c(0.1, 0.8))`（各块不同处理概率）；
   - 9.7：`block_and_cluster_ra(blocks = ward, clusters = street, block_m = c(71, 47, ...))`（块内按群、各块不同处理群数）；
   - 18.12：`block_ra(blocks = group, prob_unit = ...)`（单位层面的概率随所在群的饱和度变化）；
   - 12.1、15.3：`cluster_rs`、`strata_rs`、`strata_and_cluster_rs`（两阶段抽样）。

   `sp.randomize(data, n_arms, prob, strata, cluster, method)` 只有每个处理组一个概率，块内概率相同，
   也没有抽样函数。本书只好在 `rdss_sim.py` 里用 NumPy 重写这些函数。Stata 同样没有内置（有 `randtreat`
   等社区命令），所以这里只是功能建议，不影响对照。

4. **C4 没有自定义似然的最大化。** 19.2 节用 `bbmle::mle2(minuslogl = likelihood(n), start =, lower =, upper =)`
   估计一个有三个参数（k、d、a）的结构模型。Stata 有 `mlexp` 和 `ml model`；StatsPAI 没有可以传入
   任意负对数似然、带上下界、并给出基于 Hessian 的标准误的接口。

5. **C5 没有设计声明 / 诊断工具。** DeclareDesign 的核心是把模型、目标量、数据策略和估计量声明成一个对象，
   再 `diagnose_design()`（默认诊断量 bias、RMSE、power、coverage、mean_se、mean_estimate）和
   `redesign()`（在参数网格上重复）。StatsPAI 有 `sp.power`、`sp.randomize`，但没有这种“模拟—估计—诊断”的框架；
   本书在 `rdfit.py` 里用约 30 行写了 `diagnose()`。如果 StatsPAI 想覆盖设计阶段，这是自然的一步。

## 不是 StatsPAI 的问题

- **Stata `margins, dydx(z)` 在系数恰为 0 时不给标准误。** 书中 11.5 节，N = 10 的 logit：两组成功比例相同时
  `_b[z] = 0`，Stata 提示 “prediction constant over observations” 并把效应标为 “(omitted)”，标准误缺失；
  用 `nlcom` 写出同一个平均边际效应，标准误是 0.3098387，与 `sp.margins` 一致。本书在 Stata 端改用
  `amez.ado`（`nlcom` 的 delta 法）。
- **Stata `melogit, intmethod(laplace)` 的 Newton–Raphson 在 100 份模拟数据中有 13 份不收敛（r(430)）。**
  改用 `technique(bfgs)` 后全部收敛，对数似然与 `sp.melogit(nAGQ=1)` 相同（例如第 22 份 −1273.747771）。
- **Stata 18 在“每个单位一个虚拟变量、按单位聚类”时算不出 CR2。** 18.10 节（阶梯式设计的双向固定效应）：
  `regress y z i.periods i.units, vce(hc2 units, dfadjust)` 报 “variance matrix is nonsymmetric or highly singular”，
  所有标准误缺失；StatsPAI（与 estimatr 一样）给出结果。本例只对照系数及其 bias / RMSE / 均值。
  StatsPAI 的 CR2 在这种情形下是否与 estimatr `lm_robust(fixed_effects = ~ units, clusters = units)` 完全一致，
  没有 R 可以核对，未下结论。
- **R `prop.test` 默认有连续性校正**，Stata `prtest` 和 StatsPAI 1.47.0 的 `sp.prtest` 都没有，本书 11.1 节
  对照的是不加校正的检验；`sp.prtest(correct=True)` 已在 `[Unreleased]` 中。
- **书中代码的错误（17.1 节）。** 声明里比较的是 `"Never-Responder"` / `"Always-Responder"`，而类型取值是
  `"Never-responder"` / `"Always-responder"`（r 小写），所以印出的代码里每个人对两种名字都回复，结果退化。
  本书移植的是原意（30% 总回复、5% 只回复白人名字、65% 都不回复）。
- **未定义的参数。** 15.3、17.4、18.11 等节的部分参数只在 `redesign()` 的网格里出现，声明本身没有给值；
  本书取了网格中的一个值（见 README）。
- 与书中印出的诊断量差别是模拟误差：R 的随机数无法在 Python 中复现。
