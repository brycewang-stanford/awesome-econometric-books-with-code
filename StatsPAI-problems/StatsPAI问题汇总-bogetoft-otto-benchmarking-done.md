# StatsPAI 问题汇总 — Bogetoft 与 Otto《Benchmarking with DEA, SFA, and R》（Springer, 2011）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：下列各条都没有
  出现在 `[Unreleased]` 中。A1 在主分支上用 `PYTHONPATH=…/StatsPAI/src` 重跑，标准误与 1.47.0 完全相同；
  主分支 `frontier/sfa.py` 的 `efficiency()` 仍只有 `"bc"` 和 `"jlms"`（C2），全库仍没有 DEA / StoNED（C1）。
- 范围：作者的 R 包 Benchmarking 0.33 的帮助页示例（`original/man/*.Rd`）。书中没有独立的脚本。
  **只移植了随机前沿（SFA，第 7–8 章）部分**：StatsPAI 没有 DEA，书的大部分（DEA）只能列为"未覆盖"，
  见 C1。脚本在 [`books/bogetoft-otto-benchmarking/`](../books/bogetoft-otto-benchmarking/)，逐例报告见
  [`parity/PARITY.md`](../books/bogetoft-otto-benchmarking/parity/PARITY.md)（11 例：10 ✅ · 0 ⚠️ · 1 ❌）。
- 复现数据：`read(...)` 来自 `books/bogetoft-otto-benchmarking/dea_data.py`（GitHub 上 CRAN 镜像的
  Benchmarking 0.33 `data/`，缓存在 `~/.cache/dea-data`）。`sfa.Rd` 的模拟数据用 NumPy 抽一次
  （种子 20110101，`dea_data.sfa_sim()`），Stata 读同一份 CSV。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.frontier` 的 OIM 标准误在 milkProd 对数 Cobb–Douglas 前沿上比 Stata 大最多 1.1%（lenergy .035916 vs .035522）；估计值与对数似然一致。原因：`richardson_hessian` 用固定绝对步长 1e-3，对该似然过大 | 算错的标准误 | 7 |
| B1 | 成本前沿后 `efficiency("bc")` 返回 E[exp(−u)\|ε]（≤ 1），Stata `predict, te` 返回 E[exp(u)\|ε]（≥ 1）；文档只写"technical efficiency"，没有说明成本前沿下的定义 | 约定差异，未说明 | 7 |
| C1 | 没有数据包络分析（DEA）：径向效率（CRS/VRS/DRS/IRS/FDH/FDH+）、松弛、同伴与 λ、超效率、对偶与权重限制 DEA、方向距离函数、MEA、加法模型、成本/收入/利润效率、Simar–Wilson bootstrap、合并分析、DEA Malmquist 指数 | 缺功能 | 2–6, 9–11 |
| C2 | `sp.frontier` 没有条件众数效率 exp(−M[u\|ε])（Jondrow 等 1982；Benchmarking `teMode.sfa`，Stata `predict, m`） | 缺功能 | 7 |
| C3 | 没有 StoNED / CNLS（凸非参数最小二乘 + 矩法或伪似然） | 缺功能 | 8 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 5 条逐条处理完毕：3 条已修，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_frontier_panel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.frontier` / `sp.xtfrontier` 的 Hessian 改为按曲率缩放的 Richardson 差分，Newton 收尾改用 4 点梯度（原来停在离最优点相对 1.4e-5 处）。milk 数据 SE lenergy .0355223430、lvet .0223005230、lcows .0568380141、_cons .3140467970，ll 67.8255656301，与 Stata `frontier` 一致到约 1e-9。点估计最多变动约 1e-5（相对） |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `efficiency()` 的 docstring 写明了成本前沿的口径。新增 `method="bc_stata"`，等于 Stata `predict, te`（成本前沿时 ≥ 1），pigdata 成本前沿前几行 1.06453595413619、1.11644886607567 与 Stata 一致。默认 `"bc"` 不变 |
| C1 | 未做 | 新功能（DEA 全家），工作量大，留待后续一轮。目前只有基于 SFA 的 `sp.malmquist` |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `efficiency()` / `inefficiency()` 新增 `method="mode"`，即 M[u\|e] = max(0, μ*)，与 Stata `predict, m` 一致（pigdata 0、.0837599041667349，milk 和面板 ti 也对过） |
| C3 | 未做 | 新功能（StoNED / CNLS），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的标准误

1. **A1 `sp.frontier` 的数值 Hessian 步长过大。** 第 7.2 节（`milkProd`）：
   ```python
   import numpy as np, statspai as sp
   from dea_data import read
   d = read("milkProd")
   for v in ["milk", "energy", "vet", "cows"]:
       d["l" + v] = np.log(d[v].astype(float))
   r = sp.frontier(d, "lmilk", ["lenergy", "lvet", "lcows"], vce="oim")
   r.std_errors   # _cons .314954, lenergy .035916, lvet .022338, lcows .056997
   ```
   Stata：
   ```stata
   frontier lmilk lenergy lvet lcows, distribution(hnormal)
   * _cons .314047, lenergy .035522, lvet .022301, lcows .056838
   ```
   估计值相差不到 1.4e-5，对数似然都是 67.8255656。用同一似然在 StatsPAI 自己的估计值处、以步长 1e-4
   做普通中心差分，得到的标准误是 .313917 / .035521 / .022294 / .056834，与 Stata 一致；步长 1e-3 时
   为 .311693 / .036580 / .021853 / .057954，已经偏离 1–3%。`sfa.py` 第 1365 行
   `H = _fc.richardson_hessian(neg_loglik, theta_hat)` 用 `_core.py` 中默认的 `step=1e-3`（绝对步长），
   Richardson 外推又用到 2e-3；对这一似然（回归元 ln energy ≈ 11，曲率随参数变化快），这两个步长都超出了
   二次近似的范围。模拟数据（7.1，水平值回归）和 pigdata 成本前沿（7.3）上标准误与 Stata 一致到 3e-5。
   **建议**：步长按参数尺度选取（如 `h_i = eps^{1/4} · max(|θ_i|, 1)`），或在 Hessian 不稳定时比较两种步长并
   给出警告；半正态模型也可以用解析 Hessian。

## B. 约定差异

1. **B1 成本前沿的效率定义。** 第 7.3 节（`pigdata`，帮助页没有的成本前沿例子）：
   ```python
   r = sp.frontier(pig, "lc", ["ly2", "ly4", "lw1", "lw2", "lw3", "lw4", "lw5"], cost=True)
   r.efficiency("bc")[:3]   # 0.94154, 0.89971, 0.94078
   ```
   Stata `frontier ..., cost` 之后 `predict te, te` 给 1.06451, 1.11640, 1.06542：Stata 的定义是
   E[exp(−s·u)\|ε]，成本前沿 s = −1，即 E[exp(u)\|ε] ≥ 1（成本无效率倍数）。两者都没有错，但
   `FrontierResult.efficiency` 的文档只写 "Battese-Coelli (1988) E[exp(-u)|eps]"，没有说明成本前沿下
   返回的是 ≤ 1 的成本效率、与 Stata 的 `te` 互为不同定义。本书 do 文件用 Stata 的估计值按 Battese–Coelli
   公式算出 E[exp(−u)\|ε] 再比较，248 个值一致到 3.3e-7。**建议**：文档写明；或增加 `method="bc_inverse"`
   之类的选项给出 Stata 的定义。

## C. 缺功能

1. **C1 没有 DEA。** 书的大部分（Benchmarking 的 `dea`、`sdea`、`dea.dual`、`dea.direct`、`mea`、
   `addModel`、`slack`、`peers`、`excess`、`eladder`、`cost.opt`、`dea.boot`、`dea.merge`、`make.merge`、
   `malmq`、`malmquist`）都是逐个单位求解的线性规划。StatsPAI 1.47.0 与主分支都没有对应函数，本书这些例子
   全部列为"未覆盖"（清单见书的 README）。Stata 18 也没有官方命令（用户写的 `dea`、`teradial` /
   `tenonradial`，或 Mata `LinearProgram()` 可以求解）。`sp.malmquist` 按其文档是逐期 SFA 的 Malmquist
   指数，不能代替 Benchmarking 基于 DEA 距离函数的 `malmq` / `malmquist`。

2. **C2 没有条件众数效率。** Benchmarking `teMode.sfa(o)`、Stata `predict m, m` 都给 M[u\|ε]
   = max(0, μ\*)。`efficiency()` / `inefficiency()` 只接受 `"bc"` 和 `"jlms"`。本书在
   `bofit.mode_efficiency` 中用 NumPy 由 StatsPAI 的估计值计算（与 Stata 一致到 7e-6），并在 PARITY 注明。

3. **C3 没有 StoNED。** `stoned.Rd` 的例子（凸非参数最小二乘 CNLS，再用矩法或伪似然分解残差）无对应函数。

## 不是 StatsPAI 的问题

- `sfa.Rd` 的模拟数据用 R 的 `rnorm` 抽样，Python 无法复现，所以帮助页打印的数字不可能对上；本书用 NumPy
  抽一次并与 Stata 共用。帮助页的单边项 `pmax(0, rnorm(n))` 是在 0 处有质点的半正态，而不是所拟合的半正态
  模型，这是原书示例本身的设定。
- Benchmarking 的 `sfa` 用 `ucminf` 在 (β, λ) 上最大化、用数值 Hessian 求标准误，参数化与 Stata
  （ln σ_v²、ln σ_u²）和 StatsPAI（ln σ_u、ln σ_v）都不同；本书只比较 StatsPAI 与 Stata，σ 的对数与
  标准误换算为 Stata 的 ln σ² 后比较。
