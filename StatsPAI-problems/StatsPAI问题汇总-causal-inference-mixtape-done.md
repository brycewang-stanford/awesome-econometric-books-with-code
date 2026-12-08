# StatsPAI 与 Stata 差异及问题汇总 — Cunningham《Causal Inference: The Mixtape》（2021）

本文件汇总在用 StatsPAI 复现教材例题、并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序：先列结果与 Stata 不一致的，再列默认值差异和 API 不一致。最后一节是数据来源造成的差异，与 StatsPAI 无关。

- **StatsPAI 版本**：发现于 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N 和检验统计量。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28

每条问题下的复现代码都已在本机独立重跑确认。

> 本文件于 2026-12-08 从原 `StatsPAI问题汇总-Wooldridge-Mixtape-done.md` 拆出。条目沿用原编号，所以编号不连续；Wooldridge 的条目见 [StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md](StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md)。两本书都遇到的 B7、C2 两份都保留。

## 处理结果（StatsPAI main，2026-12-02）

"还要改的" 7 条在 StatsPAI main 上逐条处理完毕，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C16 | 已修 | `sp.feols` 删掉后面的共线列并告警，`model_info["omitted"] == ["x2"]`；x = 1.0164081685691（SE 0.1127263960878），与 `reghdfe` 一致。`sp.fast.feols` 仍然拒绝（有意的设计） |
| C13 | 已修 | `sp.panel(..., method="hdfe", robust=True)` 等于 `vce="robust"`（HC1，对应 `areg, robust`）；与 `vce=` 同时传会报错。`method="fe"` 的 `robust="robust"` 仍按个体聚类，区别写进了 docstring 和 `docs/guides/stata_defaults.md` |
| C15 | 已修 | `sp.ksmirnov(..., exact=True)`：20 对 20、D = 0.45 得 0.0335416594061465，Stata `r(p_exact)` = 0.0335416594061412 |
| C14 | 已修 | 新增 `b["by_type"]`（与 `b["summary"]` 是同一张表）；`b.summary()` 仍是整份结果的文字版 |
| C2 | 已修（2026-11-29，commit 26c2d19cb，与 C1、C3 一起） | IV 系数顺序为 Intercept、内生、外生 |
| B6 | 不改 | 见原条目 |
| B8 | 无需再改 | 现象二是 Stata 的行为，现象三已撤销 |

**后续（2026-12-08）**：C2 已随 1.48.0 发布。本报告无未决项。

## 总体结果

| 教材 | 范围 | 与 Stata 一致 | 不一致 |
|---|---|---|---|
| Cunningham《Causal Inference: The Mixtape》（2021） | 第 2–10 章，书中 `Do/` 文件夹的全部 do 文件（模拟部分 Stata 与 NumPy 随机数不同，只做演示） | **312 / 312**（有 6 处要在 StatsPAI 端绕开，见 A3、A4、B4–B7） | 0 |

---

## 1.47.0 复测结果

共 13 条：**仍存在 6**（其中 B6 决定不改），**已修 5**，**部分修复 1**，**撤销 1**（B8 另有一个子项撤销）。剩下的问题都不是数值错误，是报错、接口不一致和缺功能。"已修"的条目都确认过：同一段复现在 1.46.6 上能复现。

### 还要改的

| 编号 | 问题 | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C16 | `sp.feols` 遇到共线回归元直接报错 | 仍存在（新增） | `NumericalInstability`；`reghdfe` 删列后给结果 |
| C13 | `sp.panel(method="hdfe", robust=)` | 仍存在 | `TypeError: feols() got an unexpected keyword argument 'robust'`；位置 `panel/__init__.py:291-306` |
| C14 | Bacon 的 `.summary` 与 `["summary"]` | 仍存在 | 一个是方法，一个是 DataFrame；位置 `did/bacon.py:37` |
| C15 | `sp.ksmirnov` 无精确 p 值 | 仍存在 | p = 0.0348445650069707；Stata `r(p_exact)` = 0.0335416594061412 |
| C2 | IV 系数顺序不按公式 | 仍存在（暂缓） | `['Intercept', 'exper', 'expersq', 'educ']` |
| B6 | 去掉哪个虚拟变量与 Stata 不同 | 仍存在（决定不改） | 删后面的列 |
| B8 | `sp.synth` | 部分修复 / 撤销 | 现象一已修（`mspe_period=`）；现象二是 Stata 的行为；现象三撤销，见下 |

### 已修

| 编号 | 1.47.0 实测 |
|---|---|
| A3 | jail3 = 0.1624352（SE 0.0701409）；1.46.6 为 0.15989 |
| A4 | 日期列直接报 `MethodIncompatibility` |
| B4 | `sp.test(..., omitted="skip")` 可用 |
| B5 | 零权重行删去后照常估计 |
| B7 | `sp.ivreg(..., small=False)` 可用 |

### 撤销（原结论有误）

- **B9**：比对时公式里列的顺序和 Stata 不同，见 B9 条目。
- **B8 现象三**：`sp.synth(..., placebo=True)` 的 placebo 供体池**保留**了德州。50 个 placebo 单位中有 15 个给德州正权重，与单独拟合逐位一致，1.46.6 上也是如此。

## A. 结果与 Stata 不一致（优先修复）

### A3. `sp.jive` 不检查共线性，静默给出错误估计 · 严重：高 〔1.47.0：已修〕

- **现象**：Mixtape 例 7.2（`judge_fe.dta`，法官固定效应）。控制变量里有和为 1 的虚拟变量 `t1`–`t6`，同时带常数项。Stata `jive guilt (jail3 = $judge_pre) $control2, robust` 自动去掉 `t6` 和 `judge_pre_8`，得到 jail3 = **0.1624352**（SE 0.0701409）。`sp.jive` 拿到同样的完整变量列表，返回 jail3 = **0.159891**，常数项为 −1、`t1` 为 1.5 这样的无意义数值，**没有任何警告**。
- **原因（推测）**：求 X̂'X 的逆之前没有做秩检查，奇异矩阵被伪逆或数值误差“算”了出来。
- **验证**：手动去掉 `t6` 和 `judge_pre_8` 后与 Stata 完全一致，说明 `variant="jive1"` 本身就是 Stata 的 UJIVE1，问题只在共线性处理。
- **复现**：

```python
from mixtape_data import read_data          # books/causal-inference-mixtape/
judge = read_data("judge_fe.dta")
judge_pre = [f"judge_pre_{i}" for i in range(1, 9)]
x_min = ["day", "day2", "day3", "bailDate", "t1", "t2", "t3", "t4", "t5", "t6"]
sp.jive(judge, y="guilt", x_endog=["jail3"], x_exog=x_min, z=judge_pre, robust="hc1").params["jail3"]
# 0.1599 —— Stata: 0.1624
```

- **建议**：与 `sp.regress` 的 `collinear="omit"` 一致，先剔除共线列（Stata 的规则是去掉最后一列）并报告；至少要抛出警告。

### A4. datetime 列被静默展开成逐日虚拟变量 · 严重：高（性能和结果都受影响） 〔1.47.0：已修〕

- **现象**：`sp.regress("guilt ~ jail3 + bailDate", d)` 里的 `bailDate` 是 `datetime64`，这是 pandas 读 Stata `%td` 日期的默认类型。StatsPAI 把它当成分类变量，**每个日期生成一个虚拟变量**。在 33.2 万行的 `judge_fe` 上占用 11 GB 内存、运行很多分钟；Stata 则把它当作天数，只是一个连续变量。
- **危害**：模型设定被静默改变，从一个线性时间趋势变成了日期固定效应，而且数据稍大就耗尽内存。
- **建议**：遇到 datetime 列时抛错或警告，提示用户转成数值（或者像 Stata 一样默认转成天数）。

---

## B. 默认值与 Stata 不同（数字会差，但有选项可对齐）

### B4. `sp.test` 拒绝对被删除（共线）项的约束；Stata `test` 静默跳过 〔1.47.0：已修〕

- **现象**：Mixtape 例 7.2 的第一阶段。Stata `test $judge_pre` 自动跳过被删除的 `judge_pre_8`，StatsPAI 抛 `MethodIncompatibility: 'judge_pre_8' ... omitted`。
- **建议**：像 Stata 一样跳过并注明，或者加一个 `skip_omitted=True` 选项。直接报错虽然更“诚实”，但每次都要手写过滤。

### B5. 分析权重为 0 时报错；Stata `[aweight=]` 静默删去这些行 〔1.47.0：已修〕

- **现象**：Mixtape 例 9.4（`abortion.dta`）里有 1 行 `totpop = 0`。`sp.regress(..., weights="totpop")` 报 “weights must be strictly positive”；Stata 删去该行，N = 736。
- **建议**：删去零权重行并在 `data_info` 里报告删了几行（负权重才报错）。

### B6. 完全共线时去掉的虚拟变量与 Stata 不同 〔1.47.0：仍存在（决定不改）〕

- **现象**：Stata `regress` 去掉 `t1`（第一阶段去掉 `judge_pre_2`），StatsPAI 去掉最后一个共线列。关心的系数不受影响，但回归表与 Stata 对不上。
- **建议**：提供 `collinear="omit_first"` 选项，或者改成与 Stata 相同的规则。

### B7. `sp.iv` 和 `sp.ivreg` 的小样本默认与 `ivregress` 不同 〔1.47.0：已修〕

- **现象**：StatsPAI 默认 `small=True`（t 分布和自由度修正），Stata `ivregress 2sls` 默认是大样本（z 分布，不修正）。对应 Stata 默认时要写 `sp.iv(..., small=False)`；Wooldridge 的 do 文件则在 Stata 端加 `small` 来对齐。
- **建议**：在迁移文档里明确写出来。

### B8. `sp.synth` 缺少 `mspeperiod()`；placebo 的供体池与书中做法不同 〔1.47.0：现象一已修，现象三撤销〕

- **现象一**：书中 `synth ..., mspeperiod(1985(1)1993)` 的拟合窗口包括 1993 年，基于回归的 V 也用这个窗口。StatsPAI 只能用 `treatment_time=1994` 加显式的 predictor 窗口来近似，之后与 Stata 一致到四舍五入。
- **现象二**：Stata 用保留三位小数的权重合成序列，`e(RMSPE)` 却用未舍入的权重计算，需要注意。
- **现象三**：内置的 `placebo=True` 在 placebo 的供体池里去掉了真实处理单位（德州），书中的循环则保留它，结果因此不同。
- **建议**：增加 `mspe_period=` 参数；给 `placebo` 加 `keep_treated_in_donors=` 选项，并在文档里写明默认做法。

### B9. （已撤销，2026-11-29）事件研究删列与 Stata 不同 〔1.47.0：撤销〕

**不是 StatsPAI 的问题，是比对时写错了。** 原复现把 `C(year)` 放在公式末尾，而 Stata 的 `i.year` 在最前。`sp.panel` 按公式顺序删列：写成 `y ~ C(year) + 前导滞后项` 后，删掉的同样是最后 6 个滞后项，`lead24` = 267.125368，与 Stata 一致。

---

## C. API 不一致与使用摩擦（不影响数字，影响可用性）

- **C2.** 〔1.47.0：仍存在〕**`sp.ivreg` 总把内生变量放在最后，不按公式顺序**（Wooldridge 第 15–16 章和 Mixtape 第 7 章都遇到）。`"lwage ~ (educ ~ fatheduc + motheduc) + exper + expersq"` 的系数顺序是 `Intercept, exper, expersq, educ`，Stata `ivregress` 则把内生变量放在最前。建议保持公式顺序。
- **C13.** 〔1.47.0：仍存在〕**`sp.panel(..., method="hdfe", robust=...)` 抛 `TypeError: feols() got an unexpected keyword argument 'robust'`**。`method="fe"` 接受 `robust=`，换成 `hdfe` 就报内部函数的参数错误。建议在 `sp.panel` 层统一翻译成 `vcov=`。顺带说明：Stata `areg ..., robust`（HC1）对应 `sp.feols(..., vcov="hetero")`，而 `sp.panel(..., robust="robust")` 按个体聚类（对应 `xtreg, fe vce(robust)`），两者 SE 不同（0.6660 对 0.6701），迁移表应写清楚。
- **C14.** 〔1.47.0：仍存在〕**`BaconDecompositionResult.summary` 是方法，`["summary"]` 却是汇总表**。结果对象既是 dict 又有 `summary()` 方法，`b.summary` 与 `b["summary"]` 是两个不同的东西，容易用错。建议把汇总表改名为 `["table"]`，或者让 `summary()` 返回这张表。
- **C15.** 〔1.47.0：仍存在〕**`sp.ksmirnov` 没有精确 p 值**。渐近 p 值与 Stata `ksmirnov` 完全一致（D = 0.45，p = 0.0348）；Stata 还提供 `exact` 选项，小样本（如书中 20 对 20）时更合适。docstring 已说明未实现，建议补上。
- **C16.** 〔1.47.0：仍存在〕**`sp.feols` 遇到共线回归元直接报错**（2026-11-29 新增）。有没有固定效应都抛 `NumericalInstability`；`reghdfe` 删掉后面的列并注明，`sp.regress`、`sp.panel` 也是删列。实际场景：Mixtape 的 Baker 事件研究写成 `sp.feols("y ~ <相对时间虚拟变量> | id + year")` 直接报错。

    ```python
    import numpy as np, pandas as pd, statspai as sp
    rng = np.random.default_rng(0)
    d = pd.DataFrame({"id": np.repeat(np.arange(20), 5), "x": rng.normal(size=100)})
    d["x2"] = 2 * d.x
    d["y"] = d.x + rng.normal(size=100)
    sp.feols("y ~ x + x2 | id", data=d)
    # NumericalInstability: feols: regressors ['x', 'x2'] are perfectly collinear ...
    # Stata: reghdfe y x x2, a(id) -> x = 1.0164081685691002 (SE 0.11272639608779988)，x2 omitted
    ```

    建议：按公式顺序删掉后面的列，告警并记入 `model_info["omitted"]`；如果报错是有意的设计，加 `collinear="omit"` 选项。位置：`fast/_validation.py:80`，调用点 `fast/feols.py:685`。

---

## E. 数据差异（非 StatsPAI 问题，供参考）

- **Mixtape 书中代码自身的陷阱**（不是 StatsPAI 的问题）：
  - Hansen 数据中 `bac1 >= 0.08` 是 float 变量和 double 常数比较，恰好等于 0.080 的 909 名司机被编码为未超标。
  - `ri.do` 的 p 值依赖 `gsort` 对并列值的排序：注释里写 0.6，Stata 18 实际给出 0.371。
  - `cluster1.do`–`cluster4.do`：`restore` 之后计算置信区间的 `replace` 没有加 ``in `i'``，每一轮都用当前一轮的标准误改写所有行，最后 1,000 个区间用的都是最后一轮的标准误。
  - `rdd_simulate4.do`：`reg y D##c.(x x2 x3)` 中 `D` 的系数是 x = 0 处的差距，而不是断点 140 处的跳跃（本例得 −6067，SE 18715）；把 x 在断点处中心化后才是跳跃（约 −15，SE 212）。
  - `baker.do` 的事件研究不可识别：没有从未处理组，删哪几列只是归一化的选择。
  - `rdd_overtime.do` 读取作者本机的 Excel 文件，书中未提供，无法复现。

---

## 附：已确认与 Stata 完全一致的功能（Mixtape 全书）

- **设计估计**：`sp.rdrobust`，`sp.rddensity`，`sp.iv` 和 `sp.ivreg`（包括法官固定效应 2SLS），`sp.jive`（剔除共线列之后），`sp.panel`
- **匹配与加权**：IPW 和 teffects 类估计（ipw，psmatch 的 nn(5) 与 nn(3)），CEM
- **DiD 与合成控制**：事件研究，Bacon 分解，DDD，`sp.synth`（权重、RMSPE、gaps 与 placebo p 值）
- **随机化推断**：精确随机化推断，`sp.ksmirnov`（渐近 p 值）
- **模拟中顺带核对**（同一份模拟数据交给 Stata）：`sp.feols(..., vcov="hetero")` 与 `areg, robust` 的系数和 SE 一致，`sp.bacon_decomposition` 的加权和等于 TWFE 系数

逐项数字见 [`books/causal-inference-mixtape/parity/PARITY.md`](../books/causal-inference-mixtape/parity/PARITY.md)。

---

## 处理状态（StatsPAI 端，2026-11-28）

以下是修复时的记录；当前状态以开头的“1.47.0 复测结果”为准。

修复在 StatsPAI 分支 `wt/textbook-parity`，随下一个版本发布。每条都在 `tests/test_textbook_parity_nov28.py` 里对 Stata 18 MP 在原始 .dta 上的输出做了断言。

| 条目 | 状态 | 说明 |
|---|---|---|
| A3 jive 共线 | 已修 | `sp.jive`、`sp.liml` 按 Stata 顺序剔除 t6、judge_pre_8 并告警，jail3 = 0.1624352，SE 0.0701409 |
| A4 datetime | 已修 | 所有公式入口遇到日期列作回归元直接报错，并给出转成天数的写法；`C(date)` 仍可用 |
| B4 test 被删项 | 已修 | `sp.test(..., omitted="skip")`；`sp.stata("test ...")` 默认用它 |
| B5 零权重 | 已修 | 回归类命令删去零权重行并提示，N = 736；rdrobust 按 R 保留 |
| B6 去掉哪个虚拟变量 | 不改 | 关心的系数不受影响，已写入文档 |
| B7 ivregress small | 已修 + 文档 | `sp.ivreg` 也接受 `small=False` |
| B8 synth | 已修 | 新增 `mspe_period=`。现象三与代码不符：内置 placebo 的供体池保留了处理单位（见 `model_info["placebo_weights"]`） |
| C2 IV 系数顺序 | 暂缓 | 会改变表格和 golden 文件，需走弃用流程，留到单独一轮 |
