# StatsPAI 与 Stata 差异及问题汇总

本文件汇总在用 StatsPAI 复现教材例题、并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序：先列结果与 Stata 不一致的，再列默认值差异、API 不一致和警告误报。最后一节是数据来源造成的差异，与 StatsPAI 无关。

- **StatsPAI 版本**：发现于 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N 和检验统计量。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28

每条问题下的复现代码都已在本机独立重跑确认。

## 处理结果（StatsPAI main，2026-12-02）

"还要改的" 13 条在 StatsPAI main 上逐条处理完毕，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C16 | 已修 | `sp.feols` 删掉后面的共线列并告警，`model_info["omitted"] == ["x2"]`；x = 1.0164081685691（SE 0.1127263960878），与 `reghdfe` 一致。`sp.fast.feols` 仍然拒绝（有意的设计） |
| C13 | 已修 | `sp.panel(..., method="hdfe", robust=True)` 等于 `vce="robust"`（HC1，对应 `areg, robust`）；与 `vce=` 同时传会报错。`method="fe"` 的 `robust="robust"` 仍按个体聚类，区别写进了 docstring 和 `docs/guides/stata_defaults.md` |
| C15 | 已修 | `sp.ksmirnov(..., exact=True)`：20 对 20、D = 0.45 得 0.0335416594061465，Stata `r(p_exact)` = 0.0335416594061412 |
| C14 | 已修 | 新增 `b["by_type"]`（与 `b["summary"]` 是同一张表）；`b.summary()` 仍是整份结果的文字版 |
| C1、C2、C3 | 已修（2026-11-29，commit 26c2d19cb） | 单方程常数项统一为 `Intercept`（旧名带 `DeprecationWarning` 保留到 1.49）；IV 系数顺序为 Intercept、内生、外生；`sp.panel` 用 patsy 的项名 |
| C12 | 不改默认，补文档 | `residuals()` 默认仍返回数组：改成 Series 会让 `r1.residuals() - r2.residuals()` 这类运算按索引对齐，静默改变现有代码的结果。写回数据用 `r.residuals(as_series=True)`；与 Stata `predict` 的样本差别已写入迁移表 |
| C11 | 不改 | 同上理由：`residuals` / `fitted_values` 保持方法，`predict()` 保持数组，`sp.test` 的 `df` 保持 `(q, df_r)` |
| C8 | 暂缓 | 多方程模型的系数标签（heckman、zip、biprobit 等）要一起走弃用流程，单独一轮处理 |
| C9 | 不改 | 单位根和协整检验是检验结果（`statistic`、`pvalue`、临界值），没有系数向量，加一个 `params` 只会是空的 |
| B6 | 不改 | 见原条目 |
| B8 | 无需再改 | 现象二是 Stata 的行为，现象三已撤销 |

**后续（2026-12-08）**：C1–C3 已随 1.48.0 发布。C8 在 StatsPAI main 上完成（0b2d0a03c..0ac46a413，随 1.49 发布）：
- heckman / heckprobit / betareg / frontier 家族的常数项统一为 `Intercept`，选择方程为 `select:Intercept`；
- zip / zinb / hurdle / biprobit / etregress / ivprobit / ivtobit 统一为 `方程:变量` 写法（如 `inflate:z`、`count:x`、`eq1:x`）；
- heckman 两步法的 `lambda (IMR)` 改为 Stata 的 `mills:lambda`；
- 旧名带 `DeprecationWarning` 保留到 1.50，Stata 写法 `[select]_cons` 在 `sp.test` 中照常可用。

heckman MLE 的 `params` 保留 `rho`、`sigma`、`lambda` 三行（与 Stata 输出表一致）。时间序列和多层模型保留 `_cons`：前者的约束语法用 `[y1]_cons`，后者的 `_cons` 也是随机截距的名字。C9 维持不改。本报告无未决项。

## 总体结果

| 教材 | 范围 | 与 Stata 一致 | 不一致 |
|---|---|---|---|
| Wooldridge《Introductory Econometrics》第 7 版 | 第 2–18 章的全部数据例题（已与三份独立的例题清单核对） | **369 / 369**（1.47.0；1.46.6 时为 368） | 0 |
| Cunningham《Causal Inference: The Mixtape》（2021） | 第 2–10 章，书中 `Do/` 文件夹的全部 do 文件（模拟部分 Stata 与 NumPy 随机数不同，只做演示） | **312 / 312**（有 6 处要在 StatsPAI 端绕开，见 A3、A4、B4–B7） | 0 |

---

## 1.47.0 复测结果

共 33 条：**仍存在 11**（其中 B6 决定不改），**已修 18**，**部分修复 2**，**撤销 2**（B8 另有一个子项撤销）。剩下的问题都不是数值错误，是报错、接口不一致和缺功能。"已修"的条目都确认过：同一段复现在 1.46.6 上能复现（B3 是文档改动）。

### 还要改的

| 编号 | 问题 | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C16 | `sp.feols` 遇到共线回归元直接报错 | 仍存在（新增） | `NumericalInstability`；`reghdfe` 删列后给结果 |
| C13 | `sp.panel(method="hdfe", robust=)` | 仍存在 | `TypeError: feols() got an unexpected keyword argument 'robust'`；位置 `panel/__init__.py:291-306` |
| C12 | `residuals()` 默认无索引 | 仍存在 | 35 个残差对 37 行，赋值报 `ValueError`；位置 `core/results.py:1624` |
| C14 | Bacon 的 `.summary` 与 `["summary"]` | 仍存在 | 一个是方法，一个是 DataFrame；位置 `did/bacon.py:37` |
| C15 | `sp.ksmirnov` 无精确 p 值 | 仍存在 | p = 0.0348445650069707；Stata `r(p_exact)` = 0.0335416594061412 |
| C1 | 常数项命名不统一 | 仍存在（暂缓） | `Intercept` / `_cons` / `const` |
| C2 | IV 系数顺序不按公式 | 仍存在（暂缓） | `['Intercept', 'exper', 'expersq', 'educ']` |
| C3 | `sp.panel` 改名 `I(...)` 为 `I[...]` | 仍存在（暂缓） | 只剩改名；"重排顺序"的说法撤销（1.46.6 上顺序也与公式一致） |
| C8 | heckman MLE 的 `params` 结构 | 仍存在（暂缓） | 混有 `select:*`、`athrho`、`lambda`；两步法叫 `lambda (IMR)` |
| C9 | `UnitRootResult`、`CointegrationResult` 无 `params` | 仍存在（暂缓） | 两者 `hasattr(r, "params")` 均为 False |
| B6 | 去掉哪个虚拟变量与 Stata 不同 | 仍存在（决定不改） | 删后面的列 |
| C11 | 小摩擦 | 部分修复 | `df_resid` 已有（86）；`residuals` 仍是方法，`predict()` 仍返回 ndarray，`test` 的 `df` 仍是元组 |
| B8 | `sp.synth` | 部分修复 / 撤销 | 现象一已修（`mspe_period=`）；现象二是 Stata 的行为；现象三撤销，见下 |

### 已修

| 编号 | 1.47.0 实测 |
|---|---|
| A1 | `fe.hausman_test(efficient=re)` = 26.3609；不传时仍是 37.01，但结果里写明 RE 设定 |
| A2 | 两步法 `n_obs` = 753 |
| A3 | jail3 = 0.1624352（SE 0.0701409）；1.46.6 为 0.15989 |
| A4 | 日期列直接报 `MethodIncompatibility` |
| B1 | `robust="newey"` 得 0.045719 |
| B2 | F(2, 85) = 9.6388 |
| B3 | `docs/guides/stata_defaults.md` 已写明 |
| B4 | `sp.test(..., omitted="skip")` 可用 |
| B5 | 零权重行删去后照常估计 |
| B7 | `sp.ivreg(..., small=False)` 可用 |
| C4、C5、C6 | `panel(robust=True)`、`fd, constant=True`、`model_info["theta"]` 可用 |
| C7、C10 | `SURResult.params` 有了；`partyWH:inf` 可用 |
| D1、D2 | 不再报警 |
| D3 | 三个回归的删行提示从 3 条变为 1 条 |

### 撤销（原结论有误）

- **B9**：比对时公式里列的顺序和 Stata 不同，见 B9 条目。
- **B8 现象三**：`sp.synth(..., placebo=True)` 的 placebo 供体池**保留**了德州。50 个 placebo 单位中有 15 个给德州正权重，与单独拟合逐位一致，1.46.6 上也是如此。
- **D4**：`sp.regtable(consistency_check=False)` 在 1.46.6 上就已经有了。

## A. 结果与 Stata 不一致（优先修复）

### A1. `PanelResults.hausman_test()` 与 Stata `hausman fe re` 不一致，而且 docstring 声称两者等价 · 严重：高 〔1.47.0：已修〕

- **现象**：对 Wooldridge 例 14.4（wagepan）的 FE 结果调用 `fe.hausman_test()`，得到 **37.01**。Stata `hausman fe re` 得 **26.36**。独立函数 `sp.hausman(fe, re)` 得 **26.3609**，与 Stata 一致。
- **原因**：`hausman_test()` 在内部重新估计 RE 模型，但只放进 FE 能识别的回归元，去掉了不随时间变化的 `educ`、`black`、`hisp`、`exper`。检验的是另一个 RE 模型，用户却以为在比较自己拟合的 RE。
- **危害**：静默给出另一个数字；docstring 又写着等价于 Stata，用户无从察觉。
- **复现**：

```python
import statspai as sp, wooldridge as woo
wp = woo.data("wagepan")
fe = sp.panel(wp, "lwage ~ expersq + married + union + d81 + d82 + d83 + d84 + d85 + d86 + d87",
              entity="nr", time="year", method="fe")
re = sp.panel(wp, "lwage ~ educ + black + hisp + exper + expersq + married + union"
                  " + d81 + d82 + d83 + d84 + d85 + d86 + d87",
              entity="nr", time="year", method="re")
fe.hausman_test()["statistic"]   # 37.0099
sp.hausman(fe, re)["statistic"]  # 26.3609 = Stata
```

- **建议**：`hausman_test()` 接受一个已拟合的 RE 结果作为参数；不传时在结果里明确写出所用的 RE 设定。同时改正 docstring 中“等价于 Stata `hausman fe re`”的说法。

### A2. `sp.heckman` 两步法的 `n_obs` 与 Stata 及自身的 MLE 不一致 · 严重：中 〔1.47.0：已修〕

- **现象**：Wooldridge 例 17.5（mroz）。两步法 `n_obs = 428`（被选择样本），`method="mle"` 却是 `753`；Stata 两种方法的 `e(N)` 都是 753，另有 `e(N_selected) = 428`。系数和标准误与 Stata 一致，相对误差不超过 2e-7。
- **危害**：同一个函数换个 `method`，N 的含义就变了，回归表上的 N 与 Stata 对不上。这是 Wooldridge 全部 369 项比对中唯一的 ❌。
- **复现**：

```python
m = woo.data("mroz")
kw = dict(y="lwage", x=["educ", "exper", "expersq"], select="inlf",
          z=["educ", "exper", "expersq", "nwifeinc", "age", "kidslt6", "kidsge6"])
sp.heckman(m, **kw).n_obs                 # 428
sp.heckman(m, method="mle", **kw).n_obs   # 753
```

- **建议**：两种方法统一按 Stata 处理：`n_obs` 是总样本，另设 `n_selected` / `n_censored`。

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

### B1. Newey–West 标准误：默认不做小样本修正，与 Stata `newey` 不同 〔1.47.0：已修〕

- **现象**：例 12.7（prminwge）中，`sp.regress(..., robust="hac", hac_lags=2)` 给出 se(lmincov) = **0.0426**，Stata `newey, lag(2)` 是 **0.0457**。加上 `hac_small=True` 后为 0.0457，与 Stata 一致。
- **复现**：

```python
pr = woo.data("prminwge")
f = "lprepop ~ lmincov + lprgnp + lusgnp + t"
sp.regress(f, pr, robust="hac", hac_lags=2).std_errors["lmincov"]                  # 0.0426
sp.regress(f, pr, robust="hac", hac_lags=2, hac_small=True).std_errors["lmincov"]  # 0.0457
```

- **建议**：在 docstring 和 Stata 迁移文档里写明 `newey` 对应 `hac_small=True`；或者参照 `robust="hc1"` 的命名，提供一个 `vce="newey"` 预设。

### B2. `sp.estat(r, "white", version="fstat")` 静默忽略 `version` 〔1.47.0：已修〕

- **现象**：`version="fstat"` 返回的仍是 chi2(2) = 16.2684，与不传时完全相同，既不报错也不警告。
- **复现**：

```python
h = woo.data("hprice1"); r = sp.regress("price ~ lotsize + sqrft + bdrms", h)
sp.estat(r, "white", variables="fitted", version="fstat")   # 仍是 chi2(2) 16.27
```

- **建议**：实现 F 版本，或者对不支持的 `version` 抛出 `ValueError`。项目的原则本来就是“参数从不被静默丢弃”。

### B3. Stata 与教材默认不同的几处（StatsPAI 已有对应选项，只需补文档） 〔1.47.0：已修（文档）〕

- **RESET**：Stata `estat ovtest` 加到 4 次方，`sp.estat(r, "reset")` 默认 3 次方（与 Wooldridge 和 R 相同）。迁移表可以注明对应 Stata 时用 `powers=4`。
- **Breusch–Pagan**：Stata `estat hettest` 默认用拟合值、正态版本；StatsPAI 默认用全部回归元、Koenker 版本（与教材相同）。对应 Stata 时用 `estat hettest, rhs iid`。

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

1. 〔1.47.0：仍存在〕**常数项命名不统一**。`sp.regress` 和 `sp.glm` 叫 `Intercept`，`sp.poisson` 叫 `_cons`，`sp.qreg`、`sp.panel` 和 `sp.tobit` 叫 `const`。后果之一是 `sp.glm(..., family="poisson").std_errors / sp.poisson(...).std_errors` 在常数项一行得到 NaN（例 17.3，计算 QMLE 标准误之比时遇到）。建议统一为一个名字。
2. 〔1.47.0：仍存在〕**`sp.ivreg` 总把内生变量放在最后，不按公式顺序**（Wooldridge 第 15–16 章和 Mixtape 第 7 章都遇到）。`"lwage ~ (educ ~ fatheduc + motheduc) + exper + expersq"` 的系数顺序是 `Intercept, exper, expersq, educ`，Stata `ivregress` 则把内生变量放在最前。建议保持公式顺序。
3. 〔1.47.0：仍存在（只剩改名）〕**`sp.panel` 会重排公式中的项，并把 `I(exper**2)` 改名为 `I[exper ** 2]`**。`"lwage ~ married + C(year) + I(exper**2) + union"` 的结果顺序是 `married, year[...], I[exper ** 2], union`，命名也与 `sp.regress` 不一致。
4. 〔1.47.0：已修〕**`sp.panel(..., robust=True)` 抛 `MethodIncompatibility`**。`sp.panel` 只接受 `robust="robust"`，`sp.regress` 用的是 `"hc1"`，同一个参数在两个函数里取值不同。
5. 〔1.47.0：已修〕**`method="fd"` 没有保留常数项的选项**。现在等同于 `regress D.y D.x, nocons`，而 Wooldridge 第 13 章的一阶差分回归都带截距，只能退回 `sp.regress`。建议加 `constant=True` 参数。
6. 〔1.47.0：已修〕**RE 的 θ 和方差分量不是公开属性**。目前只能从私有的 `_lm_result.theta` 和 `.variance_decomposition` 取到，`model_info`、`diagnostics` 和 `to_dict` 里都没有。Stata 的 `xtreg, re theta` 会报告 θ。
7. 〔1.47.0：已修〕**`sp.three_sls` 的结果（`SURResult`）没有 `params` 或 `std_errors`**，`.tidy()` 抛出 `MethodIncompatibility: SURResult has no estimate table`，`.params_all` 是没有标签的数组，只能从 `.equations` 逐个方程取。它也因此不能直接放进 `sp.regtable`。
8. 〔1.47.0：仍存在〕**`sp.heckman(method="mle")` 的 `params` 把 `select:*`、`athrho`、`lambda` 混在一起**，与两步法的结构不同，比较或制表时要手动拆开。
9. 〔1.47.0：仍存在〕**`UnitRootResult`、`CointegrationResult` 没有 `params`**，`var.granger_table` 返回的是 DataFrame，与其他结果对象的约定（`params`、`tidy()`）不一致。
10. 〔1.47.0：已修〕**公式中 `inf` 作为变量名出现在交互项里会失败**。单独的 `inf` 可以，`partyWH:inf` 不行（Wooldridge 例 10.6 的 fair 数据）：

    ```python
    sp.regress("demvote ~ partyWH + incum + partyWH:gnews + partyWH:inf", woo.data("fair"))
    # MethodIncompatibility: numbers besides '0' and '1' are only allowed with **
    ```

    主效应已经做了保护，建议把同样的保护推广到交互项。
11. 〔1.47.0：部分修复〕**小摩擦**：
    - `residuals` 和 `fitted_values` 是方法而不是属性，写成 `r.residuals` 拿到的是绑定方法，不报错。
    - `predict()` 返回 ndarray 而不是带索引的 Series。
    - 结果对象没有 `df_resid`。
    - `sp.test` 返回的 `df` 是元组 `(q, df_r)`。
12. 〔1.47.0：仍存在〕**`residuals()` 默认返回无索引的 ndarray，样本有缺失时无法直接写回数据**（Wooldridge 例 16.7）。2SLS 用了 37 行中的 35 行，`df["uh"] = r.residuals()` 直接报长度不符；必须写成 `df.loc[r.sample_index, "uh"] = r.residuals()`。`residuals(as_series=True)` 已经存在，建议默认返回按原索引对齐的 Series。另外语义与 Stata 不同：Stata `predict uh, residuals` 对估计样本以外、变量齐全的行也算残差（这里是 36 行），StatsPAI 只给估计样本。例 16.7 的序列相关检验因此要在 Stata 端写 `predict uh if e(sample)` 才与 StatsPAI 一致，建议在文档里说明。
13. 〔1.47.0：仍存在〕**`sp.panel(..., method="hdfe", robust=...)` 抛 `TypeError: feols() got an unexpected keyword argument 'robust'`**。`method="fe"` 接受 `robust=`，换成 `hdfe` 就报内部函数的参数错误。建议在 `sp.panel` 层统一翻译成 `vcov=`。顺带说明：Stata `areg ..., robust`（HC1）对应 `sp.feols(..., vcov="hetero")`，而 `sp.panel(..., robust="robust")` 按个体聚类（对应 `xtreg, fe vce(robust)`），两者 SE 不同（0.6660 对 0.6701），迁移表应写清楚。
14. 〔1.47.0：仍存在〕**`BaconDecompositionResult.summary` 是方法，`["summary"]` 却是汇总表**。结果对象既是 dict 又有 `summary()` 方法，`b.summary` 与 `b["summary"]` 是两个不同的东西，容易用错。建议把汇总表改名为 `["table"]`，或者让 `summary()` 返回这张表。
15. 〔1.47.0：仍存在〕**`sp.ksmirnov` 没有精确 p 值**。渐近 p 值与 Stata `ksmirnov` 完全一致（D = 0.45，p = 0.0348）；Stata 还提供 `exact` 选项，小样本（如书中 20 对 20）时更合适。docstring 已说明未实现，建议补上。
16. 〔1.47.0：仍存在〕**`sp.feols` 遇到共线回归元直接报错**（2026-11-29 新增）。有没有固定效应都抛 `NumericalInstability`；`reghdfe` 删掉后面的列并注明，`sp.regress`、`sp.panel` 也是删列。实际场景：Mixtape 的 Baker 事件研究写成 `sp.feols("y ~ <相对时间虚拟变量> | id + year")` 直接报错。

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

## D. 警告误报与噪声

1. 〔1.47.0：已修〕**把年份虚拟变量当成“聚合层面的回归元”报警**。在混合截面中对 `d82`–`d87` 报 “`'d82' is constant within each 'year'` … but the standard errors are classical”，第 13 章和第 16 章每个年份虚拟变量各报一次。在面板中，又把年份虚拟变量报成 “assigned at the 'educ' level (13 groups)” 或 “assigned at the 'fare' level (363 groups)”（第 14 章）。这些年份效应本来就是时间固定效应，不是需要聚类的组层面处理变量。建议对 `C(year)` 或时间虚拟变量不报这个警告。
2. 〔1.47.0：已修〕**无截距回归报 “outcome has zero variance”**。稳健 LM 检验的标准做法是把常数 1 对 `ur1`、`ur2` 做无截距回归（例 8.3），这时 y 本来就是常数，报警属于误报。建议无截距时不检查这一项，或者改用非中心化 R²。
3. 〔1.47.0：已修〕**时间序列中的列表删除警告过多**。每个带滞后项的回归都会报 “1 of 49 rows dropped”，第 11、12、18 章各有十几条。删除的只是滞后项造成的开头几行，建议用 `sp.lag` 或 `sp.diff` 生成的列不报警，或者把警告合并为一条。
4. 〔1.47.0：撤销〕**`sp.regtable` 的样本量不同警告**。时间序列中比较不同滞后阶数的模型时，样本量本来就不同（第 9、11、12、18 章），每张表都会提示。可以保留，但建议提供一个关掉提示的参数。

---

## E. 数据差异（非 StatsPAI 问题，供参考）

- **PyPI 包与 `bcuse` 数据不同**。PyPI `wooldridge` 包里有 6 个数据集与 Stata `bcuse`（教材原始 .dta）不完全相同：
  - `401k`：`totemp` 有 2 行不同
  - `jtrain`：`sales` 有 25 行不同
  - `mlb1`：`whitepop` 有 25 行不同
  - `rdchem`：`rdintens` 和 `profmarg`，`bcuse` 四舍五入到 2 位小数
  - `vote1`：`expendA`、`expendB`、`shareA` 有最大 0.005 的舍入差异
  - `phillips`：`bcuse` 只到 1996 年，第 7 版和 PyPI 到 2003 年

  本仓库对前 5 个数据集改读教材原始 .dta，之后全部一致；`phillips` 由 Stata 端补齐缺少的年份。
- **.dta 中对数变量是 float 精度**。不少 .dta 文件把对数变量存成 `float`，与 `np.log` 相差约 1e-4。do 文件里已统一改为 double 精度重新计算。
- **Mixtape 书中代码自身的陷阱**（不是 StatsPAI 的问题）：
  - Hansen 数据中 `bac1 >= 0.08` 是 float 变量和 double 常数比较，恰好等于 0.080 的 909 名司机被编码为未超标。
  - `ri.do` 的 p 值依赖 `gsort` 对并列值的排序：注释里写 0.6，Stata 18 实际给出 0.371。
  - `cluster1.do`–`cluster4.do`：`restore` 之后计算置信区间的 `replace` 没有加 ``in `i'``，每一轮都用当前一轮的标准误改写所有行，最后 1,000 个区间用的都是最后一轮的标准误。
  - `rdd_simulate4.do`：`reg y D##c.(x x2 x3)` 中 `D` 的系数是 x = 0 处的差距，而不是断点 140 处的跳跃（本例得 −6067，SE 18715）；把 x 在断点处中心化后才是跳跃（约 −15，SE 212）。
  - `baker.do` 的事件研究不可识别：没有从未处理组，删哪几列只是归一化的选择。
  - `rdd_overtime.do` 读取作者本机的 Excel 文件，书中未提供，无法复现。
- **一个可选改进**：如果 `sp.load_dataset` 内置 Wooldridge 数据，可以直接用教材原始文件，避免上面的差异。

---

## 附：已确认与 Stata 完全一致的功能（Wooldridge 全书）

- **OLS 与检验**：`sp.regress`（经典、HC1、聚类、加权），`sp.test`，`lincom`，`sp.estat` 的 hettest、white、reset、bgodfrey、durbinalt、archlm、beta、endogenous、overid、firststage
- **其他线性模型**：`sp.prais`（PW 和 CO），`sp.qreg`，`sp.panel`（FE、RE、FD、Mundlak），`sp.hausman`，`sp.ivreg`，`sp.three_sls`
- **受限因变量**：`sp.logit`、`sp.probit` 和 `sp.margins`（APE 与 PEA，`I(x**2)` 的处理与 `c.x##c.x` 相同），`sp.tobit`，`sp.poisson` 与 `sp.glm`（QMLE），`sp.intreg`，`sp.truncreg`，`sp.heckman`（除 N 外）
- **时间序列**：`sp.unitroot`（ADF），`sp.engle_granger`，`sp.var` 与 Granger 检验
- **本轮新增**：两个内生变量的 `sp.ivreg` 及其后的 `sp.test`（例 16.7），工具变量与外生变量完全共线时的 2SLS（例 16.7 的序列相关检验，Stata 去掉一个工具变量，StatsPAI 结果相同），不平衡面板 FE（例 14.3），三个工具变量的 Sargan 检验（例 15.8），两步预测（例 18.10）

## 附：已确认与 Stata 完全一致的功能（Mixtape 全书）

- **设计估计**：`sp.rdrobust`，`sp.rddensity`，`sp.iv` 和 `sp.ivreg`（包括法官固定效应 2SLS），`sp.jive`（剔除共线列之后），`sp.panel`
- **匹配与加权**：IPW 和 teffects 类估计（ipw，psmatch 的 nn(5) 与 nn(3)），CEM
- **DiD 与合成控制**：事件研究，Bacon 分解，DDD，`sp.synth`（权重、RMSPE、gaps 与 placebo p 值）
- **随机化推断**：精确随机化推断，`sp.ksmirnov`（渐近 p 值）
- **模拟中顺带核对**（同一份模拟数据交给 Stata）：`sp.feols(..., vcov="hetero")` 与 `areg, robust` 的系数和 SE 一致，`sp.bacon_decomposition` 的加权和等于 TWFE 系数

逐项数字见：
- Wooldridge：[`books/wooldridge-introductory-econometrics/parity/PARITY.md`](../books/wooldridge-introductory-econometrics/parity/PARITY.md)
- Mixtape：[`books/causal-inference-mixtape/parity/PARITY.md`](../books/causal-inference-mixtape/parity/PARITY.md)

---

## 处理状态（StatsPAI 端，2026-11-28）

以下是修复时的记录；当前状态以开头的“1.47.0 复测结果”为准。

修复在 StatsPAI 分支 `wt/textbook-parity`，随下一个版本发布。每条都在 `tests/test_textbook_parity_nov28.py` 里对 Stata 18 MP 在原始 .dta 上的输出做了断言。

| 条目 | 状态 | 说明 |
|---|---|---|
| A1 hausman_test | 已修 | 新增 `fe.hausman_test(efficient=re)`，等于 `sp.hausman(fe, re)`，26.3609；不传时结果里写明所用 RE 设定，docstring 已改 |
| A2 heckman N | 已修 | 两步法 `n_obs` 改为 753，`model_info["n_selected"]` 为 428 |
| A3 jive 共线 | 已修 | `sp.jive`、`sp.liml` 按 Stata 顺序剔除 t6、judge_pre_8 并告警，jail3 = 0.1624352，SE 0.0701409 |
| A4 datetime | 已修 | 所有公式入口遇到日期列作回归元直接报错，并给出转成天数的写法；`C(date)` 仍可用 |
| B1 newey | 已修 | 新增 `robust="newey"` |
| B2 white fstat | 已修 | 实现 F 版本（例 8.5：F(2, 85) = 9.64）；不支持 `version=` 的检验改为报错 |
| B3 RESET / hettest | 文档 | 写入 `docs/guides/stata_defaults.md` |
| B4 test 被删项 | 已修 | `sp.test(..., omitted="skip")`；`sp.stata("test ...")` 默认用它 |
| B5 零权重 | 已修 | 回归类命令删去零权重行并提示，N = 736；rdrobust 按 R 保留 |
| B6 去掉哪个虚拟变量 | 不改 | 关心的系数不受影响，已写入文档 |
| B7 ivregress small | 已修 + 文档 | `sp.ivreg` 也接受 `small=False` |
| B8 synth | 已修 | 新增 `mspe_period=`。现象三与代码不符：内置 placebo 的供体池保留了处理单位（见 `model_info["placebo_weights"]`） |
| C1 常数项命名、C2 IV 系数顺序、C3 panel 项名 | 暂缓 | 会改变表格和 golden 文件，需走弃用流程，留到单独一轮 |
| C4 panel robust=True | 已修 | |
| C5 fd 截距 | 已修 | `sp.panel(..., method="fd", constant=True)`，式 13.20 一致 |
| C6 RE θ | 已修 | `model_info` 里有 `sigma_u`、`sigma_e`、`rho`、`theta` |
| C7 SURResult | 已修 | 有 `params` / `std_errors`（`方程:变量`），可进 `tidy()` 与 `sp.regtable` |
| C8 heckman MLE params、C9 UnitRootResult | 暂缓 | |
| C10 inf 交互项 | 已修 | |
| C11 小摩擦 | 部分 | 新增 `df_resid`；`residuals()` 仍是方法 |
| D1 年份虚拟变量误报 | 已修 | 每期内不变的 0/1 回归元视为时期效应，不再报警 |
| D2 无截距零方差 | 已修 | |
| D3 滞后造成的删行 | 已修 | 只在数据首尾删行时，同一数据框只提示一次 |
| D4 regtable 样本量 | 已有 | `consistency_check=False` 可关闭 |

