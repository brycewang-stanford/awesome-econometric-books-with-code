# StatsPAI 问题汇总 — Rosenbaum《An Introduction to the Theory of Observational Studies》（2025）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  - B1 未变：主分支 `diagnostics/weighted_rank.py` 的 `_conditional` 仍以“是否处于最大值”（0/1）计分。
  - C1 未变：`statspai.matching.two_criteria` 中 `_term_cost` 仍是私有函数，`sp` 顶层没有导出距离矩阵。
  - 其余各条在 `[Unreleased]` 中都没有出现。
- 范围：作者三个 R 包的帮助页示例（iTOS 1.0.3、weightedRank 0.7.2、tightenBlock 0.1.8），即书中
  4.3 节（表 4.3）、5.4 节、表 8.1、第 12 章、表 13.2–13.3，以及 `evalBal`、`noether`、`tighten`、
  `gwgtRankC` 的示例。脚本在
  [`books/rosenbaum-observational-studies-theory/`](../books/rosenbaum-observational-studies-theory/)，
  逐例报告见 [`parity/PARITY.md`](../books/rosenbaum-observational-studies-theory/parity/PARITY.md)
  （47 例：43 ✅ · 0 ⚠️ · 4 ❌）。
- Stata 没有这些敏感性分析的命令。对照是作者 R 函数的 Mata 移植
  （`stata/itos_setup.do`），已逐个对过 R 的输出（表 8.1、`wgtRankC`、`ef2C`、`noether` 等都一致到 1e-10）。
- 复现数据：`read(...)` 来自 `books/rosenbaum-observational-studies-theory/itos_data.py`，从 CRAN 的
  GitHub 镜像下载三个包的 `.rda`，缓存在 `~/.cache/itos-data`（或 `$ITOS_CACHE`）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.weighted_rank(..., conditional=True)` 与书中例子所用的 `wgtRankC` 在“区组的最大或最小值有并列”时不同（aHDLe，u878，Γ = 6.65：p = 0.05115 对 0.04999）。StatsPAI 与作者的另一个函数 `gwgtRankC` 完全一致；作者的这两个函数对并列计分不同，书中用的是前者。文档没有说明 | 约定差异（与书中函数不同） | 8 |
| C1 | 两准则匹配的距离矩阵（秩 Mahalanobis、near-exact、caliper、integer、quantile）没有公开函数；只能调用模块内的 `rank_mahalanobis` 和私有的 `_term_cost` | 缺功能 | 5 |
| C2 | 没有位置参数的 Huber M 估计（R `MASS::huber`） | 缺功能 | 12 |
| C3 | 没有 informed sensitivity analysis（R 包 informedSen，第 12 章的汞例子） | 缺功能 | 12 |
| D1 | `sp.signrank` 跟 Stata `signrank` 一样不做连续性校正，而 R `wilcox.test` 默认做；没有选项切换 | 不便 | 13 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 5 条逐条处理完毕：4 条已修，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_rank.py` 和 `tests/test_book_dec08_matching_b.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `conditional_scores="rank"`，即 `wgtRankC`（要求每区组一名处理者）；默认 `"indicator"`（即 `gwgtRankC`）不变，文档写明两者在极值并列时的差别。aHDLe u878 Γ6.65 得 p = 0.0499858858560108，R `wgtRankC` 为 0.0499858858560149；新增诊断 `n_decisive_tied_extremes`（这里 43，与 wgtRankC 相同） |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.match_distance`，公开两准则匹配的距离矩阵（秩 Mahalanobis、near-exact、caliper、integer 等），与 DOS2 0.5.2 逐行一致到 1e-13 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.huber_location`（即 `MASS::huber`），与 R 一致到 1e-15，例如 chem 数据 mu 3.20672412964352、s 0.526323 |
| C3 | 未做 | 新功能（informed sensitivity analysis），留待后续一轮 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.signrank` 新增 `correction=True`，即 R `wilcox.test(paired=TRUE, exact=FALSE, correct=TRUE)`，p 0.019582263511763 与 R 相同；默认不校正，等于 Stata `signrank` 的 0.0179911062383 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 静默行为 / 约定差异

1. **B1 条件检验（`wgtRankC`）在极值并列时的计分。** 书中第 8 章 / weightedRank `wgtRankC` 帮助页：
   ```python
   import numpy as np, statspai as sp
   from itos_data import read
   ye = read("aHDLe")["hdl"].to_numpy(float).reshape(722, 4)[:, [0, 2, 1, 3]]
   r = sp.weighted_rank(ye, gamma=6.65, phi="u878", conditional=True)
   r.pvalue, r.deviate   # 0.051148, 1.633825；diagnostics: n_decisive 450, n_blocks_tied_extremes 57
   ```
   R（作者的包）与 Stata（Mata 移植，`itos_wgtrankc`）：
   ```r
   wgtRankC(ye, gamma=6.65, phi="u878")$pval                # 0.0499858858560149（离差 1.644990，并列 43）
   gwgtRankC(ye, 1, gamma=6.65, m=8, m1=7, m2=8)$pval        # 0.0511478289134（= StatsPAI，并列 57）
   ```
   | 权重 / Γ | StatsPAI p | `wgtRankC`（R / Stata）p |
   |---|---|---|
   | u878 / 6.65 | 0.051148 | 0.049986 |
   | u868 / 6.24 | 0.052945 | 0.048627 |
   | quade / 5.28 | 0.061386 | 0.049351 |
   | wilc / 4.9 | 0.588629 | 0.499008 |

   - 原因：作者的 `wgtRankC`（每区组一名处理者）把处于最大值或最小值的个体交给 `senstrat`，分数是
     **区组内平均秩 × 区组权重**。极值有并列时（HDL 是整数，常见），最大值与最小值的平均秩之差小于
     J − 1（例如两人并列最大：3.5 − 1 = 2.5，而不是 3），这样的区组在统计量里的分量变小。
     作者的 `gwgtRankC`（多名处理者的一般版本）和 StatsPAI 的 `_conditional` 都用“是否处于最大值”
     （1/0）× 权重，并列区组与非并列区组分量一样大。并列区组的计数口径也不同（`wgtRankC` 只数进入
     检验的区组：43；`gwgtRankC` 与 StatsPAI 数所有极差 > 0 的区组：57）。
   - 验证：用 StatsPAI 同样的 Γ 概率结构，只把分数从 0/1 换成平均秩，得到 p = 0.0499858858560，
     与 `wgtRankC` 相同；只保留“最大、最小各恰好一人”的 665 个区组时，两种计分只差常数倍，StatsPAI 与
     `wgtRankC` 都是 u878 p = 0.05477028、Wilcoxon p = 0.9021018（本书 `ex8_5_notie` ✅）。
     Peri24and15 每区组两名处理者时 StatsPAI 与 `gwgtRankC` 一致到 1e-12。
   - 这不是计算错误，而是 StatsPAI 选了作者两种实现中的一种，而书中的例子用的是另一种。建议：
     在文档中写明 `conditional=True` 对应 `gwgtRankC`，在极值并列时与 `wgtRankC` 不同；或提供
     `scores="ranks"` 一类的选项以复现 `wgtRankC`。
   - 本书 `ex8_5_c665`、`ex8_5_c624`、`ex8_5_c528`、`ex8_5_c49` 对照的是书中的 `wgtRankC`，记为 ❌。

## C. 缺功能

1. **C1 距离矩阵不公开。** 书中第 5 章逐个展示 `addMahal`、`addNearExact`、`addcaliper`（含 `twostep`
   与非对称 caliper）、`addinteger`、`addquantile` 生成的矩阵。`sp.two_criteria_match` 内部有完全相同的
   构造（本书 5 例全部 ✅，与 Mata 一致到 0），但只接受 dict 形式的项，不返回矩阵。本书只好
   `from statspai.matching.two_criteria import rank_mahalanobis, _term_cost`。建议导出一个
   `sp.match_distance(data, treat, terms)` 之类的函数，返回处理 × 对照的矩阵（行列名为单位 ID）。
2. **C2 Huber M 估计。** `aHDLt` 帮助页在箱线图上方标出各组 HDL 与 BMI 的 `MASS::huber(y)$mu`。
   StatsPAI 没有位置参数的 M 估计（`sp.rreg` 一类是回归）。
3. **C3 informedSen。** 第 12 章用未受影响的结果（汞）做 informed sensitivity analysis（R 包
   informedSen）。StatsPAI 没有对应函数；本书只复现了汞缺失情况的表。

## D. 不便

1. **D1 符号秩检验的连续性校正。** `sp.signrank` 与 Stata `signrank` 一致（本书 `ex13_5_wx` ✅），
   但 R `wilcox.test` 默认带连续性校正（如 aBP 舒张压 B−N：R p = 4.66e-08）。从 R 迁移的用户需要一个
   `correction=True` 选项。HL 估计与区间要另用 `sp.rosenbaum_bounds(..., gamma_grid=[1], estimates=True)`，
   收缩压和合并结果与 R 一致到 1e-4；`sp.signrank` 本身不给，也没有指向它的提示。

## 不是 StatsPAI 的问题

- **NumPy 布尔数组相加是逻辑或。** 书中 `brown <- function(v) ((v>=.333)+(v>=.667))/2` 直接译成
  `((p >= .333) + (p >= .667)) / 2` 时，两个布尔数组相加得到布尔数组，最大值是 0.5 而不是 1，
  p 值从 R 的 0.0417 变成 0.1967。要先转成浮点：`((p >= .333).astype(float) + (p >= .667)) / 2`。
  `sp.weighted_rank(phi=callable)` 按给定函数计算，没有错。
- **4.3 节的匹配不唯一。** R `makematch` 与 `sp.two_criteria_match` 的总成本都是 0，但选了不同的
  对照（206 个中只有 7 个相同）。表 4.3 在 StatsPAI 的匹配上计算，两边一致。
- **R 的匹配成本被截成整数。** `makematch` 经 `rcbalance::callrelax` 把成本以 `as.integer()` 交给
  求解器。重建 `bingeM` 的 B–N 部分时，按精确成本 StatsPAI 的匹配为 268.08，发表的匹配为 299.11；
  把成本截成整数后两者都是 153（最优解不唯一）。所以控制组不同（143/206 相同）不是 StatsPAI 的问题。
  `tighten`（tightenBlock）同理：保留的 812 个对照中 740 个相同，BMI 分组的平衡表完全相同。
- **Hodges–Lehmann 估计的定义。** aBP 舒张压 B−P、N−P 的差值有并列和零，R `wilcox.test(conf.int=TRUE)`
  此时用 `uniroot` 解正态近似方程，得 5.333 / −0.667；`sp.rosenbaum_bounds(..., estimates=True)` 给
  Walsh 平均的中位数 5.208 / −0.5（NumPy 直接计算相同）。两者是不同定义，不是错误。
- **统计量的尺度。** R 的 `wgtRank`、`dwgtRank`、`ef2C` 报告区组平均（统计量与期望除以 I，
  方差除以 I²），StatsPAI 报告总和。p 值与离差不受影响。
- **随机数。** `noether` 与 `evalBal` 的示例用 R 的随机数；这里用 NumPy 抽，Stata 读同一份数据。
  `evalBal` 的模拟随机试验次数只打印，不比较。
