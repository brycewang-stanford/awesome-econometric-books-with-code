# StatsPAI 与 Stata 差异及问题汇总 — Wooldridge《Introductory Econometrics》第 7 版

本文件汇总在用 StatsPAI 复现教材例题、并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序：先列结果与 Stata 不一致的，再列默认值差异、API 不一致和警告误报。最后一节是数据来源造成的差异，与 StatsPAI 无关。

- **StatsPAI 版本**：发现于 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N 和检验统计量。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **复现时间**：2026-11-28

每条问题下的复现代码都已在本机独立重跑确认。

> 本文件于 2026-12-08 从原 `StatsPAI问题汇总-Wooldridge-Mixtape-done.md` 拆出。条目沿用原编号，所以编号不连续；Mixtape 的条目见 [StatsPAI问题汇总-causal-inference-mixtape-done.md](StatsPAI问题汇总-causal-inference-mixtape-done.md)。两本书都遇到的 B7、C2 两份都保留。

## 处理结果（StatsPAI main，2026-12-02）

"还要改的" 7 条在 StatsPAI main 上逐条处理完毕，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1、C2、C3 | 已修（2026-11-29，commit 26c2d19cb） | 单方程常数项统一为 `Intercept`（旧名带 `DeprecationWarning` 保留到 1.49）；IV 系数顺序为 Intercept、内生、外生；`sp.panel` 用 patsy 的项名 |
| C12 | 不改默认，补文档 | `residuals()` 默认仍返回数组：改成 Series 会让 `r1.residuals() - r2.residuals()` 这类运算按索引对齐，静默改变现有代码的结果。写回数据用 `r.residuals(as_series=True)`；与 Stata `predict` 的样本差别已写入迁移表 |
| C11 | 不改 | 同上理由：`residuals` / `fitted_values` 保持方法，`predict()` 保持数组，`sp.test` 的 `df` 保持 `(q, df_r)` |
| C8 | 暂缓 | 多方程模型的系数标签（heckman、zip、biprobit 等）要一起走弃用流程，单独一轮处理 |
| C9 | 不改 | 单位根和协整检验是检验结果（`statistic`、`pvalue`、临界值），没有系数向量，加一个 `params` 只会是空的 |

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

---

## 1.47.0 复测结果

共 22 条：**仍存在 6**，**已修 14**，**部分修复 1**，**撤销 1**。剩下的问题都不是数值错误，是接口不一致和缺功能。"已修"的条目都确认过：同一段复现在 1.46.6 上能复现（B3 是文档改动）。

### 还要改的

| 编号 | 问题 | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C12 | `residuals()` 默认无索引 | 仍存在 | 35 个残差对 37 行，赋值报 `ValueError`；位置 `core/results.py:1624` |
| C1 | 常数项命名不统一 | 仍存在（暂缓） | `Intercept` / `_cons` / `const` |
| C2 | IV 系数顺序不按公式 | 仍存在（暂缓） | `['Intercept', 'exper', 'expersq', 'educ']` |
| C3 | `sp.panel` 改名 `I(...)` 为 `I[...]` | 仍存在（暂缓） | 只剩改名；"重排顺序"的说法撤销（1.46.6 上顺序也与公式一致） |
| C8 | heckman MLE 的 `params` 结构 | 仍存在（暂缓） | 混有 `select:*`、`athrho`、`lambda`；两步法叫 `lambda (IMR)` |
| C9 | `UnitRootResult`、`CointegrationResult` 无 `params` | 仍存在（暂缓） | 两者 `hasattr(r, "params")` 均为 False |
| C11 | 小摩擦 | 部分修复 | `df_resid` 已有（86）；`residuals` 仍是方法，`predict()` 仍返回 ndarray，`test` 的 `df` 仍是元组 |

### 已修

| 编号 | 1.47.0 实测 |
|---|---|
| A1 | `fe.hausman_test(efficient=re)` = 26.3609；不传时仍是 37.01，但结果里写明 RE 设定 |
| A2 | 两步法 `n_obs` = 753 |
| B1 | `robust="newey"` 得 0.045719 |
| B2 | F(2, 85) = 9.6388 |
| B3 | `docs/guides/stata_defaults.md` 已写明 |
| B7 | `sp.ivreg(..., small=False)` 可用 |
| C4、C5、C6 | `panel(robust=True)`、`fd, constant=True`、`model_info["theta"]` 可用 |
| C7、C10 | `SURResult.params` 有了；`partyWH:inf` 可用 |
| D1、D2 | 不再报警 |
| D3 | 三个回归的删行提示从 3 条变为 1 条 |

### 撤销（原结论有误）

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

### B7. `sp.iv` 和 `sp.ivreg` 的小样本默认与 `ivregress` 不同 〔1.47.0：已修〕

- **现象**：StatsPAI 默认 `small=True`（t 分布和自由度修正），Stata `ivregress 2sls` 默认是大样本（z 分布，不修正）。对应 Stata 默认时要写 `sp.iv(..., small=False)`；Wooldridge 的 do 文件则在 Stata 端加 `small` 来对齐。
- **建议**：在迁移文档里明确写出来。

---

## C. API 不一致与使用摩擦（不影响数字，影响可用性）

- **C1.** 〔1.47.0：仍存在〕**常数项命名不统一**。`sp.regress` 和 `sp.glm` 叫 `Intercept`，`sp.poisson` 叫 `_cons`，`sp.qreg`、`sp.panel` 和 `sp.tobit` 叫 `const`。后果之一是 `sp.glm(..., family="poisson").std_errors / sp.poisson(...).std_errors` 在常数项一行得到 NaN（例 17.3，计算 QMLE 标准误之比时遇到）。建议统一为一个名字。
- **C2.** 〔1.47.0：仍存在〕**`sp.ivreg` 总把内生变量放在最后，不按公式顺序**（Wooldridge 第 15–16 章和 Mixtape 第 7 章都遇到）。`"lwage ~ (educ ~ fatheduc + motheduc) + exper + expersq"` 的系数顺序是 `Intercept, exper, expersq, educ`，Stata `ivregress` 则把内生变量放在最前。建议保持公式顺序。
- **C3.** 〔1.47.0：仍存在（只剩改名）〕**`sp.panel` 会重排公式中的项，并把 `I(exper**2)` 改名为 `I[exper ** 2]`**。`"lwage ~ married + C(year) + I(exper**2) + union"` 的结果顺序是 `married, year[...], I[exper ** 2], union`，命名也与 `sp.regress` 不一致。
- **C4.** 〔1.47.0：已修〕**`sp.panel(..., robust=True)` 抛 `MethodIncompatibility`**。`sp.panel` 只接受 `robust="robust"`，`sp.regress` 用的是 `"hc1"`，同一个参数在两个函数里取值不同。
- **C5.** 〔1.47.0：已修〕**`method="fd"` 没有保留常数项的选项**。现在等同于 `regress D.y D.x, nocons`，而 Wooldridge 第 13 章的一阶差分回归都带截距，只能退回 `sp.regress`。建议加 `constant=True` 参数。
- **C6.** 〔1.47.0：已修〕**RE 的 θ 和方差分量不是公开属性**。目前只能从私有的 `_lm_result.theta` 和 `.variance_decomposition` 取到，`model_info`、`diagnostics` 和 `to_dict` 里都没有。Stata 的 `xtreg, re theta` 会报告 θ。
- **C7.** 〔1.47.0：已修〕**`sp.three_sls` 的结果（`SURResult`）没有 `params` 或 `std_errors`**，`.tidy()` 抛出 `MethodIncompatibility: SURResult has no estimate table`，`.params_all` 是没有标签的数组，只能从 `.equations` 逐个方程取。它也因此不能直接放进 `sp.regtable`。
- **C8.** 〔1.47.0：仍存在〕**`sp.heckman(method="mle")` 的 `params` 把 `select:*`、`athrho`、`lambda` 混在一起**，与两步法的结构不同，比较或制表时要手动拆开。
- **C9.** 〔1.47.0：仍存在〕**`UnitRootResult`、`CointegrationResult` 没有 `params`**，`var.granger_table` 返回的是 DataFrame，与其他结果对象的约定（`params`、`tidy()`）不一致。
- **C10.** 〔1.47.0：已修〕**公式中 `inf` 作为变量名出现在交互项里会失败**。单独的 `inf` 可以，`partyWH:inf` 不行（Wooldridge 例 10.6 的 fair 数据）：

    ```python
    sp.regress("demvote ~ partyWH + incum + partyWH:gnews + partyWH:inf", woo.data("fair"))
    # MethodIncompatibility: numbers besides '0' and '1' are only allowed with **
    ```

    主效应已经做了保护，建议把同样的保护推广到交互项。
- **C11.** 〔1.47.0：部分修复〕**小摩擦**：
    - `residuals` 和 `fitted_values` 是方法而不是属性，写成 `r.residuals` 拿到的是绑定方法，不报错。
    - `predict()` 返回 ndarray 而不是带索引的 Series。
    - 结果对象没有 `df_resid`。
    - `sp.test` 返回的 `df` 是元组 `(q, df_r)`。
- **C12.** 〔1.47.0：仍存在〕**`residuals()` 默认返回无索引的 ndarray，样本有缺失时无法直接写回数据**（Wooldridge 例 16.7）。2SLS 用了 37 行中的 35 行，`df["uh"] = r.residuals()` 直接报长度不符；必须写成 `df.loc[r.sample_index, "uh"] = r.residuals()`。`residuals(as_series=True)` 已经存在，建议默认返回按原索引对齐的 Series。另外语义与 Stata 不同：Stata `predict uh, residuals` 对估计样本以外、变量齐全的行也算残差（这里是 36 行），StatsPAI 只给估计样本。例 16.7 的序列相关检验因此要在 Stata 端写 `predict uh if e(sample)` 才与 StatsPAI 一致，建议在文档里说明。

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
- **一个可选改进**：如果 `sp.load_dataset` 内置 Wooldridge 数据，可以直接用教材原始文件，避免上面的差异。

---

## 附：已确认与 Stata 完全一致的功能（Wooldridge 全书）

- **OLS 与检验**：`sp.regress`（经典、HC1、聚类、加权），`sp.test`，`lincom`，`sp.estat` 的 hettest、white、reset、bgodfrey、durbinalt、archlm、beta、endogenous、overid、firststage
- **其他线性模型**：`sp.prais`（PW 和 CO），`sp.qreg`，`sp.panel`（FE、RE、FD、Mundlak），`sp.hausman`，`sp.ivreg`，`sp.three_sls`
- **受限因变量**：`sp.logit`、`sp.probit` 和 `sp.margins`（APE 与 PEA，`I(x**2)` 的处理与 `c.x##c.x` 相同），`sp.tobit`，`sp.poisson` 与 `sp.glm`（QMLE），`sp.intreg`，`sp.truncreg`，`sp.heckman`（除 N 外）
- **时间序列**：`sp.unitroot`（ADF），`sp.engle_granger`，`sp.var` 与 Granger 检验
- **本轮新增**：两个内生变量的 `sp.ivreg` 及其后的 `sp.test`（例 16.7），工具变量与外生变量完全共线时的 2SLS（例 16.7 的序列相关检验，Stata 去掉一个工具变量，StatsPAI 结果相同），不平衡面板 FE（例 14.3），三个工具变量的 Sargan 检验（例 15.8），两步预测（例 18.10）

逐项数字见 [`books/wooldridge-introductory-econometrics/parity/PARITY.md`](../books/wooldridge-introductory-econometrics/parity/PARITY.md)。

---

## 处理状态（StatsPAI 端，2026-11-28）

以下是修复时的记录；当前状态以开头的“1.47.0 复测结果”为准。

修复在 StatsPAI 分支 `wt/textbook-parity`，随下一个版本发布。每条都在 `tests/test_textbook_parity_nov28.py` 里对 Stata 18 MP 在原始 .dta 上的输出做了断言。

| 条目 | 状态 | 说明 |
|---|---|---|
| A1 hausman_test | 已修 | 新增 `fe.hausman_test(efficient=re)`，等于 `sp.hausman(fe, re)`，26.3609；不传时结果里写明所用 RE 设定，docstring 已改 |
| A2 heckman N | 已修 | 两步法 `n_obs` 改为 753，`model_info["n_selected"]` 为 428 |
| B1 newey | 已修 | 新增 `robust="newey"` |
| B2 white fstat | 已修 | 实现 F 版本（例 8.5：F(2, 85) = 9.64）；不支持 `version=` 的检验改为报错 |
| B3 RESET / hettest | 文档 | 写入 `docs/guides/stata_defaults.md` |
| B7 ivregress small | 已修 + 文档 | `sp.ivreg` 也接受 `small=False` |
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
