# StatsPAI 问题汇总 — Cunningham《Causal Inference: The Remix》（2026）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，也是 PyPI 上的最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI 主分支 `CHANGELOG.md`（`origin/main` 为 `7e675ffbd`，"chore: release 1.48.0"）：
  - `sp.ksmirnov(..., exact=True)`（Stata `ksmirnov, exact`）已在 1.48.0 中加入，但 PyPI 上还是 1.47.0，所以本书第 3 章仍只比较渐近 p 值，**不再列为问题**；
  - `sp.jive` / `sp.liml` 自动删除共线列（1.47.0 已修）：本书的 judge 数据直接传全部 `t1`–`t6`、`judge_pre_1`–`judge_pre_8`，`jail3` = 0.1624352（SE 0.0701409），与 Stata `jive` 一致，**不再需要手工删列**；
  - `sp.synth(mspe_period=)`（Stata `mspeperiod()`）已可用，本书第 11 章改用它，不再用 `treatment_time=1994` 的绕法。
  下面各条在 CHANGELOG 中都没有出现。
- 范围：在线版第 3–11 章印出的全部 Stata 代码（R 代码只在有补充时参考：`att_gt`、`augsynth`）。脚本在
  [`books/causal-inference-remix/`](../books/causal-inference-remix/)，逐例报告见
  [`parity/PARITY.md`](../books/causal-inference-remix/parity/PARITY.md)（**207 ✅ · 0 ⚠️ · 0 ❌ · 5 🎲**）。
  第 1 版（*The Mixtape*）的问题见 [`StatsPAI问题汇总-causal-inference-mixtape-done.md`](StatsPAI问题汇总-causal-inference-mixtape-done.md)，这里不重复。
- 复现数据：`read(...)` 来自 `books/causal-inference-remix/rmx_data.py`（从 `scunning1975/mixtape`
  固定 commit 下载到 `~/.cache/remix-data`）。

本书没有发现 StatsPAI 算错数值或标准误的情况：所有能与 Stata 对照的结果都一致到 1e-4 以内。
下面只有两条约定 / 易误用的问题，以及缺少的功能。

## 处理结果（StatsPAI main，2026-12-08）

本报告 2 条问题逐条处理完毕，都已修；缺少的功能本轮不做。测试在 `tests/test_book_dec08b_reports.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI fec0af85f，未发布） | `mspe_period=slice(1985, 1993)` 现在是闭区间，和 `special_predictors` 里的 `slice` 同义（Stata `mspeperiod(1985(1)1993)`）。两元素元组仍按两个时期读（改成区间会悄悄改变已有调用的结果），但两端之间还有数据中的时期时发 `UserWarning`，指出只用了两期并给出 `slice` 写法。docstring 已写明。得克萨斯例子用 `slice(1985, 1993)` 得到 6: .408、17: .360、22: .122、12: .109，与 Stata 一致 |
| B2 | 已修（StatsPAI fec0af85f，未发布） | 默认 p 值保持 `b / m`（与 Stata `permute` 相同）。结果新增 `p_value_plus_one` / `p_one_sided_plus_one` = `(b + 1) / (m + 1)`（Phipson 和 Smyth 2010，已按两个渠道核验并加入 paper.bib）和 `enumerated`；全部枚举时两者相等。Thornton 例子 `n_perm=1000` 时 `p_one_sided_plus_one` 为 1/1001 |
| 缺少的功能 | 未做 | 偏差校正合成控制、`twostepweakiv` 的 K / LC 检验、`aggte(type='dynamic')` 的 Pre_avg：本轮不开发，保留记录 |

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.synth(mspe_period=(1985, 1993))` 被当作"只有 1985 和 1993 两年"，不是区间；照 Stata `mspeperiod(1985(1)1993)` 的写法传入会静默得到另一组权重（得克萨斯：州 6 的权重 0.514，正确为 0.408） | 易误用，无提示 | 11 |
| B2 | `sp.fisher_exact` 抽样置换的 p 值是 b/m，可以等于 0（Thornton 例：0；书中算法与 Stata 结果为 0.001） | 约定差异，未说明 | 3 |

## B. 约定差异 / 易误用

### B1. `mspe_period` 的二元组被读成两个年份

复现：

```python
import statspai as sp
from rmx_data import read          # books/causal-inference-remix
tx = read("texas.dta")
pre = slice(1985, 1992)
P = [("bmprison", 1990, "mean"), ("bmprison", 1992, "mean"), ("bmprison", 1991, "mean"),
     ("bmprison", 1988, "mean"), ("alcohol", 1990, "mean"), ("aidscapita", 1990, "mean"),
     ("aidscapita", 1991, "mean"), ("income", pre, "mean"), ("ur", pre, "mean"),
     ("poverty", pre, "mean"), ("black", 1990, "mean"), ("black", 1991, "mean"),
     ("black", 1992, "mean"), ("perc1519", 1990, "mean")]
kw = dict(outcome="bmprison", unit="statefip", time="year", treated_unit=48, treatment_time=1993,
          special_predictors=P, v_method="regression", placebo=False)
sp.synth(tx, mspe_period=(1985, 1993), **kw)              # 6: .514, 17: .224, 22: .167, 26: .095
sp.synth(tx, mspe_period=list(range(1985, 1994)), **kw)   # 6: .408, 17: .360, 22: .122, 12: .110
```

Stata：`synth ..., trunit(48) trperiod(1993) mspeperiod(1985(1)1993)` 给出 6: .408、17: .360、
22: .122、12: .109，与第二种写法一致。

第一种写法唯一的提示是 `AssumptionWarning`（mspe_period 含处理当年及之后的时期），这条警告在正确写法下
同样出现（书中的 `mspeperiod` 包含 1993），不能提醒用户"只用了两年"。docstring 写的是
`mspe_period=[...]`（时期列表），但 `slice` 在 `special_predictors` 里表示区间、Stata 的写法也是区间，
传二元组很自然。建议：二元组且两端不相邻时发警告，或在 docstring 中明确"不是区间"。

### B2. 抽样置换 p 值可以为 0

复现（第 3.7 节 Thornton 2008）：

```python
hiv = read("thornton_hiv.dta").dropna(subset=["got", "any"])
r = sp.fisher_exact(hiv, y="got", treatment="any", statistic="ate", n_perm=1000, seed=20080101)
r.p_one_sided     # 0.0
```

书中的循环（999 次随机重新分配加上观测值本身，按名次计 p 值）得到 0.001；Stata 的 `permute` 报告 c/n，
也可以为 0。所以这是约定差异，不是错误；但抽样置换检验 p = 0 在统计上不成立（Phipson 和 Smyth 2010
建议 (b+1)/(m+1)）。docstring 只写了"permuted statistics at least as extreme as observed 的比例"。
建议在 docstring 或结果中说明，并给出 (b+1)/(m+1) 的版本作为参考（不改默认）。

## 不是 StatsPAI 的问题

- **`twostepweakiv` 的 AR 置信集只精确到网格**：它在 100 个点的网格上反转 Anderson–Rubin 检验，报告集合内最外侧的网格点
  （Card：[.144085, .247562]，步长 0.0052；StatsPAI `sp.anderson_rubin_test` 得到 [0.14355, 0.25106]）。
  四个端点都在一个网格步长以内，按 🎲 比较。
- **`allsynth` 自身前后不一致**：权重四舍五入到三位小数后和为 0.999（加州）时，`e(W_weights)` 与 `keep()` 文件按和
  归一化，`e(Y_synthetic)` 却用未归一化的权重（差距大约 0.12 包）。比较用的是 `keep()` 文件（书中作图用的就是它）。
- **书中代码的陷阱（第 3.6 节 Giffen）**：`hh_staple_calorie_share_1>.8` 在 Stata 中把缺失值也算作大于 0.8（第 3 列 261 户，
  不是 259 户）；该变量以 float 储存，与 double 的 0.8 比较。pandas 若直接用 float32 与 0.8 比较会漏掉两户，脚本先转成 double。
- **第 3.7 节 `ri.do`**：`gsort -ate` 后按名次算 p 值，有 6 个分配与观测值相同，名次取决于并列的排序；两边都报告"不小于观测值的比例" 30/70。
- **`csdid2` 的 `estat ..., wboot`**：野自助法标准误是随机的；比较用解析标准误（StatsPAI 与 Stata 的相对差最大 2.2e-6）。

## 缺少的功能（暂不开发，仅记录）

- 偏差校正合成控制（Abadie 和 L'Hour 2021；Stata `allsynth, bcorrect(merge ridge)`）：第 11.3 节只比较了经典拟合。
- `twostepweakiv` 的 Andrews（2018）两步检验（K、LC，带尺寸控制的弱工具稳健推断）：第 7.6、7.7 节只比较了 AR 置信集。
- `sp.aggte(type="dynamic")` 没有处理前事件时间的平均（`csdid2` / `csdid` 的 `estat event` 中的 `Pre_avg` 及其标准误）：第 10.9 节。
