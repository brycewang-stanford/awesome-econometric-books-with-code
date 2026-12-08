# StatsPAI 问题汇总 — Rosenbaum《Design of Observational Studies》（第 2 版，2020）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP，敏感性界另与作者的
  R 包（DOS2 0.5.2、sensitivitymult、sensitivitymv、senstrat）核对。已查 StatsPAI `CHANGELOG.md` 的
  `[Unreleased]` 和主分支源码（`fc0722aeb`，用 `src/` 直接导入重跑了 A1）：下面各条都没有修。
- 范围：DOS2 帮助页 `\examples` 里的书中例子（第 2、3、5、9、11、14、17、19、20 章）。脚本在
  [`books/rosenbaum-design-observational-studies/`](../books/rosenbaum-design-observational-studies/)，逐例报告见
  [`parity/PARITY.md`](../books/rosenbaum-design-observational-studies/parity/PARITY.md)（52 ✅ · 0 ⚠️ · 0 ❌，52 项）。
- 复现数据：`read(...)` 来自 `books/rosenbaum-design-observational-studies/dos_data.py`（从 CRAN 的 GitHub
  镜像下载 DOS2 0.5.2 的 `data/*.rda` 到 `~/.cache/dos-data`）。下面的代码都在书的文件夹里运行。
- 能比的都一致：Wilcoxon 符号秩敏感性界、Hodges–Lehmann 估计和区间（`rbounds`）、U 统计量
  `sp.weighted_rank`（= `senU(exact=FALSE)`）、可分界 `rosenbaum_stratified(bound="separable")`
  （= `separable1v`）、Γ=1 的分层置换检验、`sp.amplify`、`sp.truncated_product`。问题集中在
  缺功能（精确界、M 统计量、交叉检验、距离矩阵工具）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.rosenbaum_bounds(..., alternative="two-sided", estimates=True)` 在任何平移都拒绝不了时（区间应为整条实轴），静默返回搜索区间的端点作为置信限（−5.84, 10.68），不报无穷也不警告 | 算错的数值（静默） | 5（表 5.5） |
| C1 | 没有精确的 Wilcoxon 敏感性界（`senWilcoxExact`）及其反解出的单侧区间（3.9 节、表 3.3） | 缺功能 | 3 |
| C2 | `sp.weighted_rank` 的 U 统计量只有大样本分数（= `senU(exact=FALSE)`），没有精确分数；R 在 n ≤ 50 时默认用精确分数，书中 schoket、lead 的数值因此对不上 | 缺功能 | 17、19.2 |
| C3 | 没有 Huber M 统计量的敏感性分析（`sensitivitymult::senm` / `senmCI`、`sensitivitymv::senmv`，含 `inner`、`trim`） | 缺功能 | 19、20 |
| C4 | 没有交叉检验（`crosscut` / `crosscutplot`，Rosenbaum 2017 的第二证据因子） | 缺功能 | 19 |
| C5 | 没有多结局的一致性符号秩检验（`cohere`，含 Scheffé 校正）和 `planScheffe` | 缺功能 | 5（表 5.3） |
| C6 | DOS2 的距离矩阵工具（`mahal`、`smahal`、`addcaliper`、`addalmostexact`、`fine`）没有公开函数；`smahal` 只能调内部的 `statspai.matching.two_criteria.rank_mahalanobis`；`sp.optimal_match` / `sp.full_match` 不接受用户给的距离矩阵 | 缺功能 | 9、11、14 |
| D1 | `sp.rosenbaum_stratified(score="aligned_rank")` 只按层**均值**对齐；`senstrat::hodgeslehmann` 默认按**中位数**（还可选 Huber、HL）对齐，不能选 | 不便 | 20 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 8 条逐条处理完毕：4 条已修，1 条部分修复，3 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_rank.py` 和 `tests/test_book_dec08_matching_b.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。搜索区间两端都检查离差，目标值在区间内没有被穿过时返回 −inf / inf 并发 `UserWarning`（"no finite end"）。pinto 12 对、Γ=3.3 双侧：原来 (−5.84, 10.68)，现在 (−inf, inf)，对应 Stata `rbounds` 的 −99 / 99；Γ=2 的有限区间 (0.325, 4.05) 不变。`sp.weighted_rank(estimates=True)` 的同样问题一并修了 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.rosenbaum_bounds(exact=True)` 用卷积算带符号秩统计量的精确界分布，配合 `estimates=True` 反解区间。werfel 39 对：Γ=1 时 3.1236959330271988e-07，与 R `wilcox.test(exact=TRUE)` 一致到 1e-15；Γ=2 0.000637627439555，Γ=3 0.0110874203663；表 3.3 的位移 0.0935 / 0.0936 处为 0.048590036967826 / 0.050554659057165，与 R 相同 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.weighted_rank(exact=True)` 用精确 U 统计量分数，等于 `DOS2::senU` 的默认精确分数：lead 33 对 (8,5,8) Γ5.8 为 0.049182123159205（R 0.04918212315920556）。默认仍为 `exact=False`，等于 `senU(exact=FALSE)`。负责人决定（2026-12-08）：默认 `exact=False` 不翻转，R 口径用 `exact=True` |
| C3 | 未做 | 新功能（Huber M 统计量的敏感性分析 `senm` / `senmCI` / `senmv`），留待后续一轮。位置参数的 Huber M 估计本轮已加（`sp.huber_location`） |
| C4 | 未做 | 新功能（交叉检验），留待后续一轮 |
| C5 | 未做 | 新功能（多结局一致性检验和 `planScheffe`），留待后续一轮 |
| C6 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增公开的 `sp.match_distance`，覆盖 `mahal`（`rank=False`）、`smahal`（默认）、`addcaliper`、`addalmostexact`（`near_exact`）；`sp.full_match` 和 `sp.optimal_match` 接受用户给的距离矩阵。与 DOS2 0.5.2 逐行一致到 1e-13。DOS2 的 `fine` 没有单独做，细平衡可以用 `sp.two_criteria_match(balance=[near_exact])` 实现。负责人决定（2026-12-08）：`fine` 不实现，细平衡用 `two_criteria_match(balance=[...])` |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.rosenbaum_stratified(..., align=)` 可选 `mean` / `median` / `huber` / `hl`，默认 `mean` 不变。四种对齐秩与 `senstrat::hodgeslehmann` 逐个相同，`senstrat(method="RK")` 在 Γ=1.5 的 p 值也一致（median 0.00852838772166）。书中 antineoplastic 例子 `align="median"`、Γ=20 得 0.0177326，书为 0.017733。负责人决定（2026-12-08）：默认 `align="mean"` 不翻转，`senstrat` 口径用 `align="median"` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 区间没有有限端点时 `sp.rosenbaum_bounds` 返回搜索区间的端点。** 表 5.5，长期暴露的 12 对，Γ = 3.3：
   ```python
   import numpy as np, statspai as sp
   from dos_data import read
   from dosfit import pair_diff
   p = read("pinto")
   t = (p["group"].astype(str) == "painter").astype(int)
   d = pair_diff(p.assign(t=t), "mn", "t")
   x = d[p.loc[t == 1, "longEx"].to_numpy(dtype=bool)]
   r = sp.rosenbaum_bounds(x, np.zeros(len(x)), alternative="two-sided",
                           gamma_grid=[3.3], estimates=True)
   print(r.detail[["Gamma", "p_upper", "ci_lower", "ci_upper"]])   # 0.096016  -5.84  10.68
   ```
   Stata：
   ```stata
   rbounds d, gamma(1 3.3)      // Gamma 3.3: CI+ = -99, CI- = 99（rbounds 用 ±99 表示没有有限端点）
   ```
   12 对全为正时，Γ = 3.3 的单侧界也有 0.046 > 0.025，所以任何平移都拒绝不了，双侧 95% 区间是整条实轴；
   R `senWilcox(x, gamma=3.3, conf.int=TRUE, alternative="twosided")` 直接报错（`uniroot` 端点同号）。
   StatsPAI 返回的 −5.84 = min − (max − min) − 1、10.68 = max + (max − min) + 1，正是根搜索区间的两端，
   看起来像一个有限区间。建议：端点处仍不拒绝时返回 `-inf` / `inf` 并警告。脚本里这两个数没有比较。

## C. 缺功能

1. **C1 精确的 Wilcoxon 敏感性界。** 3.9 节（werfel，39 对）：
   ```r
   DOS2::senWilcoxExact(d, gamma = 2)      # 0.000637627；Γ = 1 时 3.1237e-7
   # 表 3.3：Γ = 3 时平移 0.0935 / 0.0936 的精确界 0.048590 / 0.050555，单侧 95% 区间 [0.0935, ∞)
   ```
   `sp.rosenbaum_bounds` 只有大样本正态近似。Stata 也没有，所以这一项只在脚本注释里记了 R 的数值。

2. **C2 U 统计量的精确分数。** 17 章与 19.2 节：
   ```python
   y = np.column_stack([d, np.zeros(len(d))])
   sp.weighted_rank(y, gamma=[1, 1.8], phi=(2, 2, 2)).detail["pvalue"]   # 0.0092748, 0.12441
   ```
   R `senU(d, gamma, m=2, m1=2, m2=2)` 在 n ≤ 50 时默认 `exact=TRUE`：0.0075766、0.10446（书中数值）。
   `sp.weighted_rank` 与 `senU(..., exact=FALSE)` 一致到 1e-15（大研究 hcyst、periodontal 因此与书一致），
   但小研究 schoket（25 对）、lead（33 对）对不上书：lead (8, 5, 8) Γ = 5.8 书 0.049182 / StatsPAI 0.055267，
   (5, 4, 5) Γ = 5 书 0.040964 / 0.042637，(2, 2, 2) Γ = 5 书 0.069369 / 0.073991。精确分数是
   Σₗ C(i−1, l−1) C(n−i, m−l) / C(n, m)（i 为 |d| 的秩），`weighted_rank(scores=...)` 只能替换区组内秩，
   不能替换这个分数。建议加 `exact=` 选项（n ≤ 50 时默认 True，与 R 一致）。

3. **C3 M 统计量。** hcyst（19 章）、periodontal、tannery（20 章末尾）、frontseat：
   ```r
   sensitivitymult::senm(log(homocysteine), z, mset, gamma = 1.75)$pval             # 对子 0.22262；三元组 0.037064
   sensitivitymult::senm(log(homocysteine), z, mset, inner = .5, gamma = 1.75)$pval  # 0.013664
   sensitivitymult::senm(pcteither, z, mset, gamma = 2.77, inner = .5, trim = 2)$pval # 0.0012333
   sensitivitymv::senmv(-injurydif, gamma = 5, trim = 1, lambda = .99)               # frontseat
   ```
   StatsPAI 没有 Huber ψ 的 M 检验及其敏感性界（含内修剪 `inner`、`trim`、`lambda`），也没有 `senmCI`。

4. **C4 交叉检验。** `crosscut(x, y, gamma=1.25)`（hcyst：x 为香烟暴露差，y 为结局差）和
   `crosscutplot`：StatsPAI 没有对应函数。

5. **C5 一致性检验。** 表 5.3（angristlavy 数学与阅读）：`cohere(y, z, mset, w = c(1, 1), Scheffe = TRUE)`
   和 `planScheffe(2)`（R 1.894915、7.077349）；StatsPAI 没有多结局一致性符号秩检验。脚本只用 SciPy 算了
   `planScheffe` 的临界值作记录。

6. **C6 距离矩阵工具和用距离矩阵做最优匹配。** 9、11、14 章：
   ```python
   from statspai.matching.two_criteria import rank_mahalanobis   # 内部函数，= DOS2::smahal
   ```
   `mahal`（Moore–Penrose 逆）、`addcaliper`（`penalty * (|p_t − p_c| − caliper·sd(p))`）、`addalmostexact`、
   `fine` 都要在 `dosfit.py` 里自己写；之后 `optmatch::pairmatch` / `fullmatch` 这一步也做不了，因为
   `sp.optimal_match(data, treatment, outcome, covariates, metric, caliper)` 只接受协变量。

## D. 不便

1. **D1 对齐秩只能按均值对齐。** 20 章 antineoplastic：
   ```python
   a = read("antineoplastic"); a["block"] = a["str"].cat.codes
   c = a["tailmoment"] - a.groupby("block")["tailmoment"].transform("median")
   a["y"] = c.rank()                     # = senstrat::hodgeslehmann(tailmoment, z1, str)
   sp.rosenbaum_stratified(a.assign(z=a.z1), "y", "z", "block", gamma=20, score="raw")   # 0.017733
   ```
   `score="aligned_rank"` 减的是层均值，结果不同；要复现书中数值只能自己算秩再用 `score="raw"`。
   建议加 `align={"mean", "median", "huber", "hl"}`。

## 不是 StatsPAI 的问题

- **Stata `rbounds` 用 float 存 |d| 来算统计量。** `rbrktst` 里 `gen avar = abs(var)` 没有 `double`，
  periodontal 的 441 个差值里有两组只在第 8 位以后不同的值被并成了结；Γ = 2.76 的 sig+ 因此是 0.049280，
  R 与 StatsPAI 都是 0.049259。脚本改用双精度的 `stata/psenw.ado` 作 Stata 参照，`rbounds` 那一行只比估计值
  和区间。
- **Hodges–Lehmann 估计的约定。** R `wilcox.test` 的 HL 估计是 Walsh 平均的中位数经过 `uniroot` 得到的近似
  （lead：10.49999 对 10.25；werfel：0.51291 对 0.5125），`rbounds` 与 StatsPAI 用同一种定义，二者一致。
- **零差值。** R `wilcox.test` 直接去掉零；`senWilcox`、`rbounds` 与 StatsPAI（`zero_method="pratt"`）先排秩再
  给零权重（NSW：185 对含 14 个零，HL 1372.78；去掉零后 1639.52）。
- **`rbounds` 的小毛病。** 总是加上 Γ = 1 那一行；1e-12 以下的界用 `1 − normal(z)` 算，全部丢失有效数字；
  没有有限端点时写 ±99；点估计为 0 时停在自身的求根容差（−2.7e-7）。脚本都已绕开。
- **`senstrat` 的矩用 BiasedUrn（精度 1e-7）。** Γ = 20、2.75 时 R 0.0177326、0.0454355，StatsPAI 精确计算
  0.017733、0.045436，差别在 BiasedUrn 的精度以内。
