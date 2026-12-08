# StatsPAI 问题汇总 — Imai《Quantitative Social Science: An Introduction》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：书第 1–7 章 R 代码（`kosukeimai/qss` @ `3d6144d`）中所有产生数字的部分。脚本在
  `books/imai-quantitative-social-science/`。
- 结果：**182 ✅ · 1 ⚠️ · 0 ❌**。唯一的 ⚠️（`sec7_2_power_prop`）见下文 A1。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下列各条都不在其中。

按严重程度排序。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：7 条已修，1 条不改；C 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_stats.py` 和 `tests/test_book_dec05_ols.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 不改 | 新增可选的 `rounding="groups"`，按组向上取整再求和，与 Stata `power twoproportions` 一致：(N, N1, N2) = (1164, 582, 582)，`nratio(2)` 时 (378, 126, 252)。`params` 新增 `n_exact`（1162.1637，即 Stata 的 nfractional）、`n1`、`n2`。默认 `"total"` 仍返回 1163，默认保持 `"total"`（与 R `power.prop.test` 取整一致），Stata 口径用 `rounding="groups"` |
| B1 | 已修 | `sp.closeness_centrality` 新增 `mode="out"` / `"in"` / `"all"`，与 igraph 的 Wasserman–Faust 接近中心度一致到 1e-11，含加权图 |
| B2 | 已修 | `sp.prtest` 新增 `correct=True`，与 R `prop.test(37, 80, p=.4)` 一致：chi2 1.0546875、p .304429978122832。默认不变 |
| B3 | 已修 | 新增 `sp.fisher_test` 和 `sp.tab(..., exact=True)`，与 Stata `tabi, exact` 一致到 1e-10：2×2 表 p .0005367241191434，3×4 表 .0362547933573625；2×2 的优势比与置信区间与 R `fisher.test` 一致。`sp.fisher_exact` 的文档指向它 |
| B4 | 已修 | 新增 `sp.kmeans`（Lloyd 算法，按 Stata 的并列规则），与 R `kmeans(algorithm="Lloyd")` 分组相同，tot.withinss 110.617838938957；`start=` 取 firstk、lastk、everykth、segments 时与 Stata `cluster kmeans` 逐组一致。另有 `sp.hclust` |
| B5 | 已修 | `output="numeric"` 时分组键保留原类型，展示用的 `output="dataframe"` 仍是文本 |
| B6 | 已修 | 单向表的 Percent 和 Cum. 是数值，Total 行只在 `margins=True` 时出现 |
| B7 | 已修 | 接口不变。把没调用的 `residuals` / `fitted_values` 当数据用（`np.asarray`、迭代、赋给列等）时立即报 `TypeError`，提示写成 `result.residuals()` |
| C | 无需改动 | 记录备查 |

## A. 与 Stata 不一致的数值

### A1. `sp.power_two_proportions(power_target=)` 把**总**样本量整体向上取整，得到奇数总量 · 严重：中

- **最小复现**：
  ```python
  import statspai as sp
  r = sp.power_two_proportions(p1=0.05, p2=0.1, power_target=0.9)
  r.n        # 1163
  r.params   # 没有 n_exact / n1 / n2
  ```
- **Stata**：
  ```stata
  power twoproportions 0.05 0.1, power(0.9)              // N = 1164（N1 = N2 = 582）
  power twoproportions 0.05 0.1, power(0.9) nfractional  // N = 1162.1637
  ```
- **两边数字**：StatsPAI 1163；Stata 1164（默认）/ 1162.1637（`nfractional`）。相对差 8.6e-4。R 的 `power.prop.test` 给每组 577.95（公式只算一侧尾部，另当别论）。
- **疑似原因**：求解出总量 1162.16 后直接 `ceil(总量)`；docstring 写的是"各组不取整，如 Stata 的 `nfractional`"，
  但返回值既不是分数解，也不是 Stata 默认的"各组向上取整"。1163 在 ratio=1 时无法平分成两组整数。
  `sp.power_ttest` 已经是"各组向上取整 + `params['n_exact']` 保留分数解"，两个函数行为不一致。
- **建议**：与 `power_ttest` 统一：各组 `ceil(n1)`、`ceil(n2)` 相加作为 `n`（=1164），`params` 中给出 `n_exact`、`n1`、`n2`，`power` 报告该整数样本下实际达到的功效。

## B. 缺失的功能 / 接口问题

### B1. `sp.closeness_centrality` 在有向图上沿哪个方向计算没有说明，也没有 `mode=` 参数 · 严重：低

- **最小复现**：
  ```python
  import numpy as np, statspai as sp
  A = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]], float)   # 0→1→2
  sp.closeness_centrality(sp.network_graph(A, directed=True))
  # [0.667, 0.5, 0.0]：按"出边路径"计算（节点 2 不能到达任何节点，得 0）
  ```
- **对照**：R igraph `closeness(g, mode = "in" / "out")`；networkx 的 `closeness_centrality` 对有向图默认用**入边**距离。
  书第 5.2.3 节同时用了 `mode = "in"` 和 `mode = "out"`；本书脚本对转置邻接矩阵调用一次得到 in-closeness，Stata（Mata BFS）两者都一致（✅）。
- **问题**：`sp.degree_centrality` 有 `mode=`，`closeness_centrality` 没有；docstring 只写了公式，没写方向。
  与 networkx 习惯相反，用户很容易拿到反方向的结果而不自知。
- **另**：只提供 Wasserman–Faust 修正版；igraph（以及书）报告的是 1 / 可达节点距离和。两者可以互换（书中值 = StatsPAI 值 × (n−1)/r²），
  但没有参数直接得到 igraph 的定义（孤立点 igraph 给 NaN，StatsPAI 给 0）。
- **建议**：加 `mode={'out','in','all'}`，docstring 写明默认方向；可选 `wf_improved=False` 给出未修正的 r/T 或 1/T。

### B2. `sp.prtest` 没有连续性校正选项 · 严重：低

- **对照**：R `prop.test()` 默认 `correct = TRUE`（Yates 校正，统计量与 Wilson 区间都校正）；书第 7.2.3、7.2.4 节用的就是默认值。
  例：`prop.test(550, 1018, p = 0.5)` → X² = 6.44499，p = 0.011127，95% CI [0.509074, 0.571168]。
- **StatsPAI**：`sp.prtest(n=1018, proportion=550/1018, p=0.5)` 只有未校正的 z（z² = 6.605108）。本书脚本按 R 的公式手算校正版，Stata 同样手算（Stata `prtest` 也没有校正）。
- **建议**：`sp.prtest(..., correct=True)`（单样本与两样本），返回校正后的 χ² 与 Wilson-cc 区间；方便 R 用户迁移。

### B3. Fisher 精确检验（2×2 表）不好找：`sp.fisher_exact` 是随机化推断 · 严重：低

- R `fisher.test(x)` / Stata `tabi 4 0 \ 0 4, exact` 对应的 p 值，StatsPAI 中只能通过
  `sp.tab(df, r, c, output="dataframe").attrs["test"]["fisher_pvalue"]`（以及 `fisher_pvalue_1sided`）拿到，并且必须先把表展开成个体数据。
- 同名的 `sp.fisher_exact(data, y, treatment)` 是处理效应的随机化（permutation）检验，按名字查找的用户会用错。
- 本书结果一致（`sec7_2_fisher` ✅）。**建议**：提供 `sp.fisher_test(table)`（接受 2×2 计数，含 `alternative=`、条件 MLE 比值比），并在 `sp.fisher_exact` 的 docstring 里指向它。

### B4. 没有 k-means · 严重：低

- 书第 3.7 节 `kmeans()`；本书改用 scikit-learn `KMeans(init=前 k 个观测, n_init=1, algorithm="lloyd")`，对照 Stata `cluster kmeans, start(firstk)`，4 组结果全部一致。
- **建议**：若要覆盖入门教材，可提供 `sp.kmeans`（含 `start=` 选项与 Stata 的 `firstk`/`random` 等对应）。

### B5. `sp.sumstats(by=)` 对数值分组变量用 `"1.0"` 这样的字符串作列标签 · 严重：低

- **最小复现**：
  ```python
  import pandas as pd, statspai as sp
  d = pd.DataFrame({"g": [1.0, 1.0, 2.0, 2.0], "y": [1, 2, 3, 5]})
  s = sp.sumstats(d, vars=["y"], by="g", stats=["mean"], output="numeric")
  s.columns.tolist()          # [('1.0', 'Mean'), ('2.0', 'Mean')]
  s.loc["y", (1.0, "Mean")]   # KeyError
  ```
- `output="numeric"` 本意是给程序用，列标签却是格式化后的字符串，用原始取值索引会 KeyError（整数分组同理：列标签是 `'1'`，不是 `1`）。
- **建议**：`output="numeric"` 时保留分组变量的原始取值作为列索引。

### B6. `sp.tab` 单向表 `output="dataframe"` 的 `Percent` 是字符串且带 `Total` 行 · 严重：低

- `sp.tab(df, "race", output="dataframe", test=False, margins=False)` 返回 `Freq`、`Percent`、`Cum.` 三列，`Percent` 为 `"68.2%"` 式字符串，并且 `margins=False` 时仍有 `Total` 行。
  双向表 `normalize="all"` 时则是数值。取比例要自己去掉 `Total` 行再除以总数（本书 `qssfit.props` 就是这样做的）。
- **建议**：`output="dataframe"` 一律返回数值；`margins=False` 时不加 `Total` 行。

### B7. `result.residuals` / `result.fitted_values` 是方法而不是属性 · 严重：很低

- `np.asarray(fit.residuals)` 得到的是一个 0 维 object 数组（绑定方法），不报错，后续计算才出错。statsmodels 用户习惯属性 `resid` / `fittedvalues`。
- **建议**：改成属性（或 `property` 同时可调用），或至少在 `np.asarray` 一个方法时报错提示。

## C. 不是 StatsPAI 的问题

- **书中 igraph 的无向介数（`betweenness(twitter.adj, directed = FALSE)`）**：igraph 把互相关注保留为两条平行边，最短路径数翻倍；
  StatsPAI（和本书的 Mata 参考实现）先把网络化为简单无向图，与 igraph `as_undirected(mode = "collapse")` 一致（第一位参议员 9.060 对书中 8.783）。定义不同，两边都对。
- **R 的 `power.prop.test` / `power.t.test` 只算一侧尾部（`strict = FALSE`）**：StatsPAI 与 Stata 都算两侧，数字差在 1e-4 以下；样本量 R 报每组，StatsPAI / Stata 报总量。
- **模拟结果与书中印刷值不同**：R 的随机数无法在 Python / Stata 复现；本书各模拟在 Python 中固定种子抽一次、Stata 读同一批抽样，故两边完全一致，但与书中数字只是抽样意义上接近。
- **第 5 章文本挖掘（词干、tf-idf、对文章的 k-means）和第 5.3 节地图**：需要 Snowball 词干器和随机初值，或只画图不产出数字，未移植；与 StatsPAI 无关。
