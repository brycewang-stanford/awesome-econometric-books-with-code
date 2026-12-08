# StatsPAI 问题汇总 — Stock & Watson《Introduction to Econometrics》第 4 版

- 测试版本：发现于 StatsPAI 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测（仓库 `.venv`），对照 Stata 18 MP。
- 范围：作者的复现程序覆盖的第 2–7、9–13、15 章（第 15 章原程序是 RATS，已翻译为 Stata 参照）。
- 结果：**287 项全部一致**（相对误差 ≤ 1e-4，绝大多数 ≤ 1e-6）。脚本在
  `books/stock-watson-introduction-to-econometrics/`。

## 1.47.0 复测结果

仍存在 3、已修 0、部分修复 0、撤销 0、未复测 0。三条都是缺功能，没有算错的数值；第 1 条正文里「只能自己写」的说法有误，见下。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C2 | `sp.panel(method="fe")` 不报告常数项 | 仍存在 | `params` 只有 `beertax`；`constant=True` 报只适用于 `fd` |
| C1 | `sp.sumstats` 只支持固定分位数 | 仍存在 | `stats=["p55"]` 报 `unknown statistic(s) ['p55']`；`sp.stata("_pctile ...")` 可算 |
| C3 | `sp.panel` 没有 `areg` 式调整 R² | 仍存在 | FE 结果里没有；`sp.feols(...).r2_adj` 有（0.889129） |

## 处理结果（StatsPAI main，2026-12-02）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 已修 | `sp.sumstats(stats=["p55", "p2.5"], percentile_method="stata")` 接受任意分位数；420 × 55% 这种整数位置按 Stata 规则取两个值的平均。`sp.stata("_pctile x, p(5(5)95)")` 接受 numlist |
| C2 | 已修 | `sp.panel(method="fe").model_info["constant"]`：估计值和标准误，与 `xtreg, fe` 一致到 1e-11。`params` 仍只有斜率 |
| C3 | 已修 | `model_info["r2_lsdv"]`、`["r2_adj_lsdv"]`，即 `areg` 的 `e(r2)`、`e(r2_a)` |

## A. 算错的数值

本书范围内**没有发现** StatsPAI 算错的数值。

## B. 运行报错 / 静默行为

无。

## C. 缺功能（本书中用别的写法绕过）

1. **C1 〔1.47.0：仍存在〕 `sp.sumstats` 只支持固定的分位数**（p1、p5、p10、p25、p50、p75、p90、p95、p99）。
   传 `stats=["p55"]` 会报 `MethodIncompatibility: unknown statistic(s) ['p55']`。
   第 4 章表 4.1 需要 Stata `pctile ..., nq(20)`（每 5% 一个分位数），只能自己写
   Stata 的 `_pctile` 规则（`swfit.stata_pctile`）。建议：支持任意 `pXX`，或提供 `sp.pctile`。
   注意实现时要用整数运算：`np.percentile(..., method="averaged_inverted_cdf")` 在
   420×55% 处因浮点误差（231.00000000000003）给出与 Stata 不同的值。

   1.47.0 实测：`sp.sumstats` 未变，也没有 `sp.pctile`。但「只能自己写」有误，
   `sp.stata` 在 1.46.6 就能按 Stata 规则计算，19 个分位数与 `swfit.stata_pctile` 完全相同：
   `sp.stata("_pctile testscr, p(55)", data=ca)`（656.675018），或
   `_, out = sp.stata("pctile pct = testscr, nq(20)", data=ca, return_data=True)`。
   另：`_pctile` 的 `p()` 不接受 numlist 写法 `p(5(5)95)`。

2. **C2 〔1.47.0：仍存在〕 `sp.panel(method="fe")` 不报告常数项**（Stata `xtreg, fe` 报告 `_cons`，即平均固定效应）。
   与之前几本书记录的是同一个问题。

   1.47.0 实测：`params` 仍只有斜率。1.47.0 新增的 `constant=` 只对 `method="fd"` 有效。
   `sp.stata("xtreg ..., fe")` 和 `sp.stata("areg ...")` 的结果里也没有 `_cons`。

3. **C3 〔1.47.0：仍存在〕 `sp.panel` 没有 `areg` 式的“总体”调整 R²**：表 10.1 的调整 R² 用
   `sp.regress(... + C(state)).r2_adj` 计算。可考虑在 FE 结果里附带 `areg` 的 `r2_a`。

   1.47.0 实测：`sp.panel` 的 FE 结果仍没有。不用虚拟变量回归的替代写法：
   `sp.feols("vfrall ~ beertax | state", data=d).r2_adj`（0.889129，与虚拟变量回归相同），
   `sp.stata("areg ...")` 的 `r2_adj` 也是同一个值。

## D. 其他说明（不是 StatsPAI 的问题）

- `sp.structural_break(method="sup-f", break_vars=["const", ...], vce="hc1")` 与书中 QLR
  统计量完全一致（6.47456），断点日期也一致，用起来很方便。
- RATS 的稳健标准误是 HC0；`sp.regress(robust="hc0")` 直接对应。
- 作者页面（princeton.edu）拒绝自动下载，数据改用 Internet Archive 的同一份 zip。
- `openpyxl` 无法读两个宏观数据工作簿（`synchVertical` 属性），`sw_data.read_xlsx`
  用标准库解析。
