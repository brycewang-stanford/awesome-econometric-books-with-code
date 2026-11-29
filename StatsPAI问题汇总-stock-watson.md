# StatsPAI 问题汇总 — Stock & Watson《Introduction to Econometrics》第 4 版

- 测试版本：StatsPAI **1.46.6**（仓库 `.venv`），对照 Stata 18 MP。
- 范围：作者的复现程序覆盖的第 2–7、9–13、15 章（第 15 章原程序是 RATS，已翻译为 Stata 参照）。
- 结果：**287 项全部一致**（相对误差 ≤ 1e-4，绝大多数 ≤ 1e-6）。脚本在
  `books/stock-watson-introduction-to-econometrics/`。

## A. 算错的数值

本书范围内**没有发现** StatsPAI 算错的数值。

## B. 运行报错 / 静默行为

无。

## C. 缺功能（本书中用别的写法绕过）

1. **`sp.sumstats` 只支持固定的分位数**（p1、p5、p10、p25、p50、p75、p90、p95、p99）。
   传 `stats=["p55"]` 会报 `MethodIncompatibility: unknown statistic(s) ['p55']`。
   第 4 章表 4.1 需要 Stata `pctile ..., nq(20)`（每 5% 一个分位数），只能自己写
   Stata 的 `_pctile` 规则（`swfit.stata_pctile`）。建议：支持任意 `pXX`，或提供 `sp.pctile`。
   注意实现时要用整数运算：`np.percentile(..., method="averaged_inverted_cdf")` 在
   420×55% 处因浮点误差（231.00000000000003）给出与 Stata 不同的值。

2. **`sp.panel(method="fe")` 不报告常数项**（Stata `xtreg, fe` 报告 `_cons`，即平均固定效应）。
   与之前几本书记录的是同一个问题。

3. **`sp.panel` 没有 `areg` 式的“总体”调整 R²**：表 10.1 的调整 R² 用
   `sp.regress(... + C(state)).r2_adj` 计算。可考虑在 FE 结果里附带 `areg` 的 `r2_a`。

## D. 其他说明（不是 StatsPAI 的问题）

- `sp.structural_break(method="sup-f", break_vars=["const", ...], vce="hc1")` 与书中 QLR
  统计量完全一致（6.47456），断点日期也一致，用起来很方便。
- RATS 的稳健标准误是 HC0；`sp.regress(robust="hc0")` 直接对应。
- 作者页面（princeton.edu）拒绝自动下载，数据改用 Internet Archive 的同一份 zip。
- `openpyxl` 无法读两个宏观数据工作簿（`synchVertical` 属性），`sw_data.read_xlsx`
  用标准库解析。
