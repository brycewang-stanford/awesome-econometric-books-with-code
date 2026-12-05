# StatsPAI 问题汇总 — CORE Econ《Doing Economics: Empirical Projects》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：12 个实证项目的 Python 演练（`aeturrell/core_python` @ `2cd1989`）中所有产生数字的步骤。脚本在
  `books/core-doing-economics/`。
- 结果：**104 ✅ · 0 ⚠️ · 1 ❌**。唯一的 ❌（`sec5_1_gini_sp`）是定义不同，见 A1；StatsPAI 没有算错的数字。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下列各条都不在其中（1.47.0 之前的条目里明确写着
  `sp.inequality_index("gini")` "keeps its documented bias-corrected default"）。

按严重程度排序。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 4 条逐条处理完毕：3 条已修，1 条此前已修；C 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_stats.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.inequality_index(index="gini")` 新增 `gini="population"`（plug-in）与 `"corrected"`（默认，不变），docstring 写明 n/(n−1) 的关系。0.411764705882353 与 0.457516339869281，都与 R `ineq::Gini` 一致 |
| B1 | 已修 | 新增 `sp.cronbach_alpha`，与 Stata `alpha, asis item` 一致：alpha .6185873946500549，平均协方差 .3104597701149425，标准化版本 .604281781557087117；结果含 item-rest 相关和删除该项后的 alpha |
| B2 | 已修 | `sp.ttest(other=...)` 按原样查找列名，不再转成字符串，整数列名可以直接用 |
| B3 | 此前已修 | `sp.sumstats` 已接受任意百分位，如 `stats=["p30", "p70"]` |
| C | 无需改动 | 记录备查 |

## A. 与 Stata / 书不一致的数值

### A1. `sp.inequality_index(index="gini")` 只给偏差校正版 Gini，没有 plug-in 选项；docstring 也没写 · 严重：中低

- **最小复现**：
  ```python
  import numpy as np, statspai as sp
  x = np.array([1., 2, 3, 10, 20])
  sp.inequality_index(x, index="gini")   # 0.638889
  # plug-in（书、ineqdeco）：sum_ij |xi - xj| / (2 n^2 mean) = 0.511111
  ```
- **Stata**：`ineqdeco x`（或 `fastgini`、`inequal7`）报告 plug-in Gini = 0.511111。本书 do 文件按同一公式直接计算。
- **两边数字**：Doing Economics 第 5 章，中国 1980 年十等分收入：StatsPAI 0.32318，书 / Stata 0.29086，比值正好 10/9
  （= n/(n−1)）。第 12 章香港 100 户为 100/99。
- **疑似原因**：函数内部用 n(n−1) 分母（无偏 / 偏差校正版）。CHANGELOG 说这是"documented"的默认，但
  `sp.inequality_index` 的 docstring 只列了 `index` 名称，没有说 Gini 是哪一版，也没有参数可以切换。
  书、Stata 的 `ineqdeco`、R `ineq::Gini`（默认 `corr = FALSE`）、`dineq` 用的都是 plug-in。
  同一个包里 `sp.source_decompose(gini="population")` 已经有 plug-in 选项，`inequality_index` 却没有，前后不一致。
- **建议**：加 `gini="population" | "sample"`（或 `corr=False`），docstring 写明默认值与 n/(n−1) 关系；
  若考虑与 Stata / R 默认对齐，默认应为 plug-in。

## B. 缺失的功能 / 接口问题

### B1. 没有 Cronbach's alpha · 严重：低

- 书第 11.1 节用 `pingouin.cronbach_alpha`；Stata 是 `alpha varlist, asis`。StatsPAI 中搜不到 `cronbach` / `alpha`
  （`dir(sp)` 只有 `winsor` 一类相近的工具）。
- 本书脚本按公式 k/(k−1)·(1 − Σ项目方差 / 总分方差) 手算，与 Stata 三个量表都一致（✅）。
- **建议**：`sp.cronbach_alpha(data, items, standardized=False, nan_policy="pairwise"|"listwise")`，
  同时返回 item-rest 相关和"删掉该项后的 alpha"（Stata `alpha, item`）。

### B2. `sp.ttest(other=...)` 把列名强制转成字符串，整数列名（如透视后的年份）找不到 · 严重：低

- **最小复现**：
  ```python
  import pandas as pd, statspai as sp
  d = pd.DataFrame({2007: [1., 2, 3], 2014: [2., 3, 5]})
  sp.ttest(d, 2007, other=2014, paired=False)
  # ColumnNotFound: ttest: column '2014' is not in data.
  #   -> recovery: other='2014' not found; did you mean '2014'?
  ```
- **疑似原因**：`ttest.py` 中 `_column(data, str(other), ...)`；`pivot(columns="Year")` 产生的整数列名被转成 `'2014'`，
  于是找不到；错误提示"did you mean '2014'"让人更困惑。书第 10.2 节正是对透视后的 2007/2014 列做 t 检验，
  本书脚本只好先改列名。
- **建议**：先按原值查找，找不到再按 `str()` 匹配；提示信息里区分 `2014`（int）与 `'2014'`（str）。

### B3. `sp.sumstats` 只支持固定的百分位（p1, p5, p10, p25, p50, p75, p90, p95, p99） · 严重：低

- 书第 1.2 节要 30% 与 70% 分位数；`stats=["p30"]` 报 `unknown statistic(s) ['p30']`。Stata 有
  `_pctile x, p(30 70)` / `centile x, centile(30 70)`，pandas 有 `quantile([0.3, 0.7])`。
- 本书脚本用自写的线性插值 `q7`（= NumPy 默认），Stata 用 `pq7.ado`，两边一致（✅）。
- **建议**：`stats` 接受任意 `pNN`（或 `percentiles=[0.3, 0.7]` 参数），并沿用 `percentile_method`。

## C. 不是 StatsPAI 的问题（记录备查）

1. **pingouin 的 t 检验自动切换 Welch**：`pg.ttest(x, y)` 在两组样本量不同时用 Welch，相同时用 Student。
   本书脚本用 `sp.ttest(unequal=...)` 复刻这一选择，Stata 用 `ttest, unequal`（Satterthwaite 自由度，与 pingouin 相同；
   Stata 的 `welch` 选项用的是 Welch 1947 的自由度公式，不能用）。
2. **5% 置信区间**：书第 11.2 节写 `pg.ttest(..., confidence=0.05)`，得到的是 5%（而非 95%）区间，大概率是笔误，
   但本书照原样复现（`sp.ttest(alpha=0.95)` 支持）。Stata `ttest` 的 `level()` 最小为 10，do 文件用标准误与 t 分位数手算。
3. **Stata `import delimited` 默认读成 float**：第 5 章性别差异数据最初相差 3e-4，加 `asdouble` 后一致。所有 CSV 读入都已加 `asdouble`。
4. **Stata 标量与变量名缩写冲突**：第 9 章 `scalar dis = r(N)` 后在表达式中 `dis` 被解析成变量 `discouraged` 的缩写，
   导出了错误数字；改为 `sc_` 前缀后一致。这是 do 文件编写错误，不涉及 StatsPAI。
5. **NASA 数据每月更新**：书直接读 GISTEMP 线上文件；为了可复现，这里固定为 Wayback Machine 2024-03-03 的副本。
6. **书网页版与 notebook 仓库数据不一致**：网站上的 Python 代码引用了仓库里没有的文件（`HDI_data.xlsx`、
   `gini-coefficient-of-lifespan-inequality-in-females.csv` 等）；本书以 `core_python` 仓库 notebook 为准，数据与之匹配。
7. **书中的 `pd.cut(bins=[1921, 1950, 1980, 2010])` 是右闭区间**，第一个时期实际从 1922 年开始；两边都按书的定义做。
8. **第 9 章**：书的贷款期限均值用 `.dt.days` 截断为整天，并保留"贷款来源缺失"组；这里不截断、去掉缺失组（脚本中有说明）。
