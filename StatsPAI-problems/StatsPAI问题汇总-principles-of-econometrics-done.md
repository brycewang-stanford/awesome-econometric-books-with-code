# StatsPAI 问题汇总：Hill, Griffiths & Lim《Principles of Econometrics》（第 5 版）

本文件汇总用 StatsPAI 复现《Principles of Econometrics》第 5 版（2018），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。Stata 代码来自 Adkins & Hill《Using Stata for Principles of Econometrics》第 5 版。其他教材的问题见 [StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md](StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md)、[StatsPAI问题汇总-causal-inference-mixtape-done.md](StatsPAI问题汇总-causal-inference-mixtape-done.md)、[StatsPAI问题汇总-mastering-metrics-done.md](StatsPAI问题汇总-mastering-metrics-done.md)、[StatsPAI问题汇总-mostly-harmless-econometrics-done.md](StatsPAI问题汇总-mostly-harmless-econometrics-done.md) 和 [StatsPAI问题汇总-practical-introduction-rd-done.md](StatsPAI问题汇总-practical-introduction-rd-done.md)。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP；第 11 章另用 `ivreg2`（SSC）。
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量，`lincom`/`nlcom`/`margins` 结果，描述统计，单位根与协整统计量，VAR 脉冲响应与方差分解，以及蒙特卡洛模拟结果的均值和标准差。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **蒙特卡洛**：Stata 和 NumPy 的随机数不同，所以随机数由 `poe_data.py` 用固定种子一次生成，两边读同一个 CSV 文件，每次重复的结果完全相同。重复次数是 1,000 次，书中是 10,000 次。
- **复现时间**：2026-11-29
- **代码与数据**：[stata.com/texts/s4poe5](https://www.stata.com/texts/s4poe5/) 上的 do 文件和 158 个数据文件。

## 1.47.0 复测结果

共 17 条（C1、C3 按子项拆开）：仍存在 11、已修 0、部分修复 2、撤销 4、未复测 0。「撤销」的 4 条在 1.46.6 上就已经能做到，原结论有误。D 节不是 StatsPAI 的问题，未复测。

**最要紧的新发现（C7）**：`sp.stata` 翻译 `mlogit` 时基准组与 Stata 不同，没有任何提示，系数静默对不上。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C7 | `sp.mlogit(base=)` 是位置不是取值；`sp.stata`/`sp.from_stata` 照搬取值 | 仍存在 | `sp.stata("mlogit psechoice grades, baseoutcome(1)")` 的基准组是 2（应为 1）；不写 `baseoutcome` 时基准组是 1（Stata 为最多的类别 3）；均无警告 |
| C5 | `GARCHResult` 没有协方差矩阵 | 仍存在 | 无 `vcov`；涉及两个系数的 `lincom`/`nlcom`/`test` 报 `MethodIncompatibility` |
| C1b | `sp.margins` 没有 `expression=` | 仍存在 | `TypeError: margins() got an unexpected keyword argument 'expression'` |
| C3b | 没有 `hetregress` | 仍存在 | `AttributeError`；`from_stata` 报不支持 |
| C2 | `sp.nlcom` 长表达式递归溢出 | 仍存在 | 1,080 项扁平加法链：`RecursionError` |
| C8 | `sp.liml` 没有 `small=` | 仍存在 | `TypeError`；但 `sp.iv(method="liml", small=False)` 与 Stata 一致 |
| C9 | DF-GLS 没有共同样本选项 | 仍存在 | ffr 第 1 阶 −2.325568，Stata −2.317010；`common_sample=` 报 `TypeError` |
| C4 | `sp.lincom` 不接受括号 | 仍存在 | `Unknown coefficient '(exper'` |
| C3e | `xttest0` 名字不好找 | 仍存在 | 没有 `sp.xttest0`，`from_stata("xttest0")` 报不支持；`bp_lm_test()` 可用 |
| C3f | 没有 `reg3, 2sls` 的系统入口 | 仍存在 | `sp.three_sls(method="2sls")` 报 `TypeError`；逐方程 `sp.iv` 可替代 |
| C11 | 同类结果列名不统一 | 仍存在 | `AC`/`PAC`/`Q`、`dy/dx`、`margin` |
| C6 | RE 不报告 θ、σ_u、σ_e；FE 不报告 σ_u | 部分修复 | RE 已修（`model_info` 有 `sigma_u`、`sigma_e`、`rho`、`theta`，与 Stata 一致）；FE 仍没有 |
| C10 | 两处报告的 N 与 Stata 不同 | 部分修复 | Heckman 两步法已修（753）；`method="be"` 的 `nobs` 仍是 716 |
| C1a | `margins` 不支持 `eyex()`/`dyex()`/`eydx()` | 撤销 | `sp.slopes`/`sp.avg_slopes(slope="eyex")` 与 Stata 一致（1.46.6 就有） |
| C3a | 没有 `cnsreg` | 撤销 | `sp.cnsreg` 存在，例 6.9、6.17 与 Stata 一致（1.46.6 就有） |
| C3c | 没有 `xthtaylor` | 撤销 | `sp.xthtaylor` 存在，NLS 面板上与 Stata 一致（1.46.6 就有） |
| C3d | 没有 `asclogit` | 撤销 | `sp.clogit` 加备选项虚拟变量复现例 16.13，与 Stata 一致（1.46.6 就有） |

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_poe.py` 和 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C7 | 已修 | `sp.mlogit(base_value=1)` 按取值指定基准组，`base="most_frequent"` 是 Stata 的默认选法。`sp.stata("mlogit ..., baseoutcome(1)")` 现在的基准组是 1，不写时取最多的类别。`sp.mlogit` 自己的默认值（第一个类别）不变 |
| C5 | 已修 | `garch`、`arima`、`ardl`、`var` 的结果有 `vcov`，`lincom` / `nlcom` / `test` 可用于多个系数 |
| C2 | 已修 | `sp.nlcom` 的解析改成迭代，1,500 项加法链可算 |
| C4 | 已修 | `sp.lincom(r, "2*(x + z)")` |
| C8 | 已修 | `sp.liml(small=)` |
| C9 | 已修 | `sp.unitroot(..., common_sample=True)`，另有 `lag_table`；`sp.stata("dfgls ...")` 可翻译 |
| C6 | 已修 | FE 的 `model_info` 有 `sigma_u`、`sigma_e`、`rho`，与 `xtreg, fe` 一致（0.95243227、0.91376175、0.52071270） |
| C3e | 已修 | 此前 `sp.stata` 里的 `xttest0` 已可用。新增 `sp.xttest0`，非平衡面板上 lm 6.644300422900445，p .0049736765016987，与 Stata `xttest0` 一致到 1e-12 |
| C10 | 不改 | `method="be"` 的 `nobs` 是组数（组间回归的观测就是组），行数在 `model_info["n_rows"]`，文档已写明 |
| C1b | 已修 | `sp.margins` 新增 `expression=`（`xb()` / `predict()` 与 exp、ln、normal、invlogit 等函数的组合，或一个函数）。at()、dydx、eydx、atmeans 及与 unconditional 组合时，与 Stata `margins, expression()` 一致到 1e-10。logit 之后 `predict()*(1-predict())` 的点估计与 Stata 相对差 9e-5，来自 Stata 的数值导数，我们的值等于解析值 |
| C3b | 已修 | 新增 `sp.hetregress`（ML 与两步法）。ML 与 robust 与 Stata `hetregress` 一致到 1e-6，twostep 到 1e-8，LR 为 43.57 |
| C3f | 已修 | `sp.three_sls(method="2sls")` 对应 `reg3, 2sls`，dfk / small 默认和 nodfk / nosmall 两种设定都与 Stata 一致到 1e-10。与 Stata 一样，跨方程协方差为 0 |
| C11 | 不改（2026-12-08 决定） | 统一列名要走弃用流程，需要负责人决定，本轮没有分派。负责人决定（2026-12-08）：不统一列名，避免破坏现有代码 |
| C1a、C3a、C3c、C3d | 无需处理 | 已撤销 |

## 总体结果

| 章 | 内容 | ✅ | ⚠️ | ❌ |
|---|---|---:|---:|---:|
| 2 | 简单回归、预测、弹性、蒙特卡洛 | 38 | | |
| 3 | 区间估计与假设检验、覆盖率模拟 | 31 | | |
| 4 | 预测、拟合优度、JB 检验、影响点 | 29 | | |
| 5 | 多元回归、`lincom`/`nlcom`、交互项边际效应、χ² 误差模拟 | 50 | | |
| 6 | F 检验、约束最小二乘、模型选择、RESET、共线性、NLS | 79 | 1 | |
| 7 | 虚拟变量、Chow 检验、LPM、STAR、DiD | 47 | | |
| 8 | 异方差：稳健标准误、GLS、FGLS、BP/White 检验、蒙特卡洛 | 57 | | |
| 9 | 平稳时间序列：AR、ARDL、选阶、HAC、AR(1) 误差、乘数 | 228 | 2 | |
| 10 | 工具变量、第一阶段、过度识别、弱工具蒙特卡洛 | 55 | | |
| 11 | 联立方程：2SLS、`reg3`、LIML、Fuller、蒙特卡洛 | 60 | 1 | |
| 12 | 非平稳时间序列：ADF、DF-GLS、PP、协整、ECM | 42 | 6 | |
| 13 | VAR/VEC：`varlmar`、`varsoc`、IRF、FEVD | 157 | | |
| 14 | ARCH、GARCH、T-GARCH、GARCH-M | 9 | 6 | |
| 15 | 面板：FD、FE、LSDV、RE、聚类标准误、LM/Hausman 检验、Mundlak | 39 | | 1 |
| 16 | probit、logit、IV probit、mlogit、oprobit、Poisson、Tobit、Heckit | 84 | | |
| **合计** | 1,022 项 | **1,005** | **16** | **1** |

上表是 `PARITY.md` 的现状。1.46.6 时为 1,004 / 16 / 2；1.47.0 把例 16.17 两步法 Heckman 的 N 改成 753，该项转为一致。

**直接调用 `sp.*` 函数没有发现算错的数字**（经 `sp.stata` 调用 `mlogit` 的问题见 C7）。17 项差异的原因如下，都在 [PARITY.md](../books/principles-of-econometrics/parity/PARITY.md) 的备注里写明：

| 原因 | 个数 | 条目 |
|---|---:|---|
| Stata 的 `arima`、`arch` 在最大值前略早停止；StatsPAI 的对数似然不低于 Stata，参数差在第 4–5 位 | 8 ⚠️ | D1 |
| `dfgls, maxlag(4)` 对所有阶数用同一个样本；`sp.unitroot` 每个阶数用各自的样本，没有选项 | 6 ⚠️ | C9 |
| `sp.liml` 总用 N − K，Stata 不加 `small` 时用 N | 1 ⚠️ | C8 |
| RESET 辅助回归病态（ŷ ≈ 11，ŷ²、ŷ³ 与 ŷ 和常数项几乎共线），F 值随 ŷ 的舍入在第 3 位变动 | 1 ⚠️ | D2 |
| 报告的 N 不同（估计值到 1e-8 一致） | 1 ❌ | C10 |

问题主要是功能缺口：
- `margins` 不支持 `eyex()` 和 `expression()`（C1）。
- 没有 `cnsreg`、`hetregress`、`xthtaylor`、`asclogit`（C3）。
- `garch` 结果没有协方差矩阵（C5）。
- 随机效应结果不报告 θ 和方差分量（C6）。

1.47.0 实测：上面第 1 条只剩 `expression()`；第 2 条只剩 `hetregress`；第 4 条已修。

**速度上 StatsPAI 优势明显。** 第 11 章的蒙特卡洛（每次重复估计 2SLS、LIML 和两个 Fuller 估计量，共 1,000 次重复）StatsPAI 约 16 秒，Stata 约 37 分钟（2,000 次 `ivreg2`）。第 8 章的 21,000 个回归 StatsPAI 约 30 秒，Stata 约 19 分钟。Stata 运行时机器上同时开着别的 Stata 进程，所以这些时间只供参考。

---

## A. 结果与 Stata 不一致

无。

1.47.0 实测：复测时发现 `sp.stata` 的 `mlogit` 翻译会换掉基准组，见 C7（1.46.6 同样如此）。

---

## B. 性能

没有发现问题，见上面的速度对比。

---

## C. 易用性与功能缺口

### C1. `sp.margins` 不支持 `eyex()`/`dyex()`/`eydx()` 和 `expression()` · 严重：中 〔1.47.0：C1a 撤销；C1b 仍存在〕

《POE5》第 2、4、16 章大量用 `margins, eyex(x)` 求弹性，用 `margins, expression(exp(xb()))` 求对数线性模型的预测值和边际效应。StatsPAI 都没有，只能把表达式写成 `sp.nlcom` 的字符串。在某一点求值还好办；样本平均弹性要把 N 个观测的项写成一个长表达式，比如例 2.6 有 1,080 项。delta 方法的标准误与 Stata 完全一致，但写法很笨。建议：
- `sp.margins` 加 `elasticity="eyex"|"dyex"|"eydx"`；
- 加 `expression=` 参数，接受预测值的函数。

1.47.0 实测：
- **C1a（弹性）撤销**：`sp.slopes`/`sp.avg_slopes` 有 `slope="eyex"|"eydx"|"dyex"`，1.46.6 就有。`sp.avg_slopes(m, "income", slope="eyex")` 得 0.6796126（0.1466535），即 `margins, eyex(income)`；`sp.slopes(m, "income", newdata=pd.DataFrame({"income": [xbar]}), slope="eyex")` 得 0.7058399（0.1489436），即 `atmeans` 版本；例 2.6 的结果也与 Stata 一致。剩下的只是 `sp.margins` 和 `sp.stata("margins, eyex()")` 没有接到这个功能上。
- **C1b（`expression()`）仍存在**：`sp.margins(expression=)` 报 `TypeError`，`predict="exp(xb())"` 被拒绝，`sp.stata` 不翻译 `expression()`。只有个别情形能绕过，如对数线性模型里 exp(xb) 的弹性等于 `slope="dyex"`（0.956586，与 Stata 一致）。

### C2. `sp.nlcom` 对长表达式递归溢出 · 严重：中 〔1.47.0：仍存在〕

1,080 项的平均弹性写成扁平的加法链，`sp.nlcom` 解析时递归 1,000 多层，报 `RecursionError`。复现时改成平衡二叉树嵌套（`poefit.average_expr`），深度降到 log₂N，结果与 Stata 完全一致，耗时 0.02 秒。建议解析器对 `+` 链迭代处理，或在 C1 实现后不再需要这种写法。

1.47.0 实测：扁平写法仍报 `RecursionError: maximum recursion depth exceeded`。样本平均弹性可以直接用 `sp.avg_slopes(slope="eyex")`（见 C1a），不必拼长表达式。

### C3. 缺少几个 Stata 命令 · 严重：中 〔1.47.0：3 项撤销，3 项仍存在〕

| Stata | 书中位置 | 复现时的处理 |
|---|---|---|
| C3a `cnsreg`（约束最小二乘）〔1.47.0：撤销〕 | 例 6.9、6.17 | 把约束代入模型后用 OLS，被消去的系数用 `sp.lincom` 求出。结果与 `cnsreg` 完全相同，但用户要自己推导 |
| C3b `hetregress`（乘性异方差的 ML 和两步估计）〔1.47.0：仍存在〕 | 例 8.4–8.5 | 只复现了书中手工做的 FGLS 步骤 |
| C3c `xthtaylor`（Hausman–Taylor）〔1.47.0：撤销〕 | 第 15 章末 | 未复现 |
| C3d `asclogit`（备选项特定条件 logit）〔1.47.0：撤销〕 | 例 16.13 | 未复现 |
| C3e `xttest0`〔1.47.0：仍存在〕 | 例 15.11 | 有 `PanelResults.bp_lm_test()`，结果一致，但名字不好找 |
| C3f `reg3, 2sls`〔1.47.0：仍存在〕 | 例 11.1 | 逐个方程用 `sp.iv(small=True)` 即可；`sp.three_sls` 是 3SLS |

1.47.0 实测：
- C3a：`sp.cnsreg("lq ~ lpb + lpl + lpr + li", beer, "lpb + lpl + lpr + li = 0")` 得 lpb −1.299386（0.165738），与 `cnsreg` 一致；例 6.17 也一致。1.46.6 就有，原结论有误。
- C3c：`sp.xthtaylor("lwage ~ educ + exper + exper2 + tenure + tenure2 + black + south + union", nls, id="id", endog=["educ", "south"])` 的系数和标准误与 Stata `xthtaylor` 一致（1e-9 以内）。1.46.6 就有。
- C3d：下面的写法得到价格系数 −2.2963684（0.1376575）、对数似然 −1824.562123，常数项和标准误也与 `asclogit ..., basealternative(3)` 一致。1.46.6 就有。`from_stata` 不翻译 `asclogit`。

```python
cola = read_data("cola")            # poe_data
cola["alt"] = cola.groupby("id").cumcount() + 1
cola["pepsi"] = (cola.alt == 1).astype(float)
cola["sevenup"] = (cola.alt == 2).astype(float)
sp.clogit("choice ~ price + pepsi + sevenup", data=cola, group="id")
```

- C3b：`sp.hetregress` 不存在，`sp.from_stata("hetregress y x, het(z)")` 报 unsupported。
- C3e：没有 `sp.xttest0`，`from_stata("xttest0")` 报 unsupported；`PanelResults.bp_lm_test()` 仍可用。
- C3f：`sp.three_sls` 没有 `method=`，`from_stata` 不翻译 `reg3`。

### C4. `sp.lincom` 不接受括号 · 严重：低 〔1.47.0：仍存在〕

例 7.6 的 `lincom 100*(exper + c.educ#c.exper*16)` 在 StatsPAI 里报 "Unknown coefficient '(exper'"。只能手工展开成 `100*exper + 1600*_b[educ:exper]`。`sp.nlcom` 支持括号，`sp.lincom` 也应支持，至少应识别"常数 × 括号内的线性组合"。

1.47.0 实测：`sp.lincom(m, "100*(exper + educ:exper*16)")` 和 `sp.stata` 里的 `lincom` 仍报 `Unknown coefficient '(exper'`；`sp.nlcom` 同一表达式得 0.716770（0.126866）。

### C5. `sp.garch` 的结果没有协方差矩阵 · 严重：中 〔1.47.0：仍存在〕

`GARCHResult` 只有标准误，没有 `vcov`，所以 `sp.lincom`/`sp.nlcom`/`sp.test` 都不能用于联合检验或参数变换。例 14.7–14.8 的 T-GARCH 中，Stata 的 `arch` 系数在 GJR 参数化下等于 α + γ，它的标准误需要 cov(α, γ)，StatsPAI 给不出。复现时改在 Stata 一侧把结果换算成 GJR 形式再比较（`stata/pgjr.ado`）。建议给 `GARCHResult` 加上 `vcov()`，或者加一个 `parameterization="stata"` 选项，按 Stata 的 `tarch` 写法报告。

1.47.0 实测：`GARCHResult` 仍无 `vcov`；`sp.lincom(g, "alpha[1] + gamma[1]")`、`sp.nlcom`、`sp.test` 联合检验都报 `MethodIncompatibility`（this result carries only standard errors）。单个系数的检验可用。`sp.stata("arch r, arch(1) garch(1) tarch(1)")` 返回的同样是没有协方差矩阵的 `GARCHResult`。

### C6. `sp.panel(method="re")` 不报告 θ、σ_u、σ_e；FE 不报告 σ_u · 严重：中 〔1.47.0：部分修复〕

`xtreg, re` 报告 θ（例 15.9–15.10 用它手工做 GLS 变换）、σ_u、σ_e 和 ρ；`xtreg, fe` 报告 σ_u、σ_e 和 ρ。StatsPAI 的 `PanelResults` 都没有，复现时只能从 FE 和 BE 回归按 Swamy–Arora 公式自己算。建议放进 `model_info`。

1.47.0 实测：RE 已修，`model_info` 有 `sigma_u`、`sigma_e`、`rho`、`theta`（例 15.9 θ = 0.7904196，例 15.10 θ = 0.7436830，与 Stata 一致；1.46.6 没有）。FE 的 `model_info` 仍没有 `sigma_u`、`sigma_e`、`rho`。`summary()` 里也不显示这些量。

### C7. `sp.mlogit(base=)` 是位置不是取值 · 严重：低（经 `sp.stata` 时应为高） 〔1.47.0：仍存在〕

`base=1` 表示"排序后的第 2 个类别"，不是 Stata `baseoutcome(1)` 的"取值为 1 的类别"。照搬 Stata 写法会静默得到错误的基准组：例 16.12 写成 `base=1`，结果以第 2 类为基准。建议改成按取值指定，或者在 `base` 不是合法位置时报错，并在结果里写明基准类别的取值。

1.47.0 实测：`base=1` 仍以取值 2 为基准。超出范围的 `base=3` 报 `ValueError`，`model_info["base_category"]` 记录了基准取值（这两点 1.46.6 就有；`summary()` 不显示）。

**复测新发现，结果静默与 Stata 不同（1.46.6 同样如此）**：

```python
d = read_data("nels_small")         # poe_data，psechoice 取值 1/2/3
sp.stata("mlogit psechoice grades, baseoutcome(1)", data=d).model_info["base_category"]  # 2.0，应为 1
sp.stata("mlogit psechoice grades", data=d).model_info["base_category"]                  # 1.0，Stata 为 3
```

- `baseoutcome(v)` 的取值被原样传给按位置解释的 `base=`（`sp.from_stata` 生成的代码是 `base=1`）。类别 3 的 grades 系数得 −0.397408（相对类别 2），Stata 为 −0.706197（相对类别 1）。只有当类别恰好编码为 0、1、2… 时才对。
- 不写 `baseoutcome` 时 Stata 以观测最多的类别为基准（这里是 3，527 个），`sp.stata` 以最小取值为基准。
- 两种情形都没有警告。建议翻译层按取值换算位置，并实现 Stata 的默认基准组。

### C8. `sp.liml` 没有 `small=` 选项 · 严重：低 〔1.47.0：仍存在〕

`sp.liml` 的标准误总按 N − K 计算（相当于 Stata 的 `small`）。`ivregress liml` 默认用 N，例 11.4 第一个模型因此差 √(428/423)。`sp.iv` 有 `small=`，`sp.liml` 也应该有。

1.47.0 实测：`sp.liml(..., small=False)` 仍报 `TypeError`，kidsl6 的标准误 163.252106，Stata 162.295735。替代写法 `sp.iv(f, data=mroz, method="liml", small=False)`（1.46.6 就可用）和 1.47.0 新增的 `sp.ivreg(..., method="liml", small=False)` 都得 162.295729；`sp.stata("ivregress liml ...")` 也一致。

### C9. `sp.unitroot(test="dfgls")` 没有"共同样本"选项 · 严重：低 〔1.47.0：仍存在〕

Stata 的 `dfgls, maxlag(k)` 对 1…k 阶都用 k 阶回归能用的同一个样本。StatsPAI 指定 `lags=j` 时用 j 阶自己的样本，所以只有最高阶与 Stata 一致，低阶差 1e-3 量级。GLS 去趋势用的是整个序列，截短序列模拟不出来。建议加 `common_sample=True`，或者像 Stata 一样一次返回 1…maxlag 的整张表。

1.47.0 实测：ffr 第 1–4 阶为 −2.325568、−1.958198、−1.901848、−1.714701，Stata 为 −2.317010、−1.951820、−1.897628、−1.714701。加 `max_lags=4` 结果不变，`common_sample=` 报 `TypeError`，`sp.stata("dfgls ...")` 拒绝翻译。

### C10. 两处报告的 N 与 Stata 口径不同 · 严重：低 〔1.47.0：部分修复〕

- `sp.panel(method="be")` 的 `nobs` 是组数（716），`xtreg, be` 的 `e(N)` 是观测数（3,580）。
- `sp.heckman(method="twostep")` 的 `nobs` 是被选中的观测数（428），`method="ml"` 却报告全部 753 个，与 Stata 一致。同一个函数两种方法口径不同。

1.47.0 实测：Heckman 已修，`twostep` 和 `ml` 的 `n_obs` 都是 753（1.46.6 两步法为 428），`model_info["n_selected"]` 仍是 428。`method="be"` 未变，`nobs` = 716；观测数可从 `data_info["n_rows"]` 取（3580）。`PARITY.md` 现在只剩 `ex15_10_be` 一项 ❌（`ex16_17_heckit` 已是 ✅，但那一行的备注文字还是旧的）。

### C11. 小问题 〔1.47.0：仍存在〕

- `sp.corrgram` 的列名是 `AC`/`PAC`/`Q`，`sp.margins` 的边际效应列是 `dy/dx`，`sp.margins_at` 的是 `margin`。同类结果的列名不统一。

1.47.0 实测：列名未变。

---

## D. 不是 StatsPAI 的问题（记录在此，供参考）

### D1. Stata 的 `arima`/`arch` 在最大值前停止

例 9.15（AR(1) 误差的 ML）以及例 14.2、14.6–14.8（ARCH 族），StatsPAI 与 Stata 的估计值在第 4–5 位不同。在各自的估计值处计算同一个似然函数：

| 模型 | StatsPAI 对数似然 | Stata 对数似然 |
|---|---:|---:|
| 例 9.15 AR(1) 误差 | −89.10748040 | −89.10748114 |
| 例 14.6 GARCH(1,1) | −736.0281346 | −736.0281368 |
| 例 14.7 T-GARCH | −730.5539667 | −730.5539679 |
| 例 14.8 GARCH-M | −724.6549193 | −724.6549208 |

StatsPAI 的最大值都不低于 Stata。似然函数在最大值附近很平，Stata 默认的收敛标准下提前停止了。

### D2. 病态的 RESET 辅助回归

例 6.14 中 ŷ ≈ 11，ŷ² 和 ŷ³ 与 ŷ 和常数项几乎共线。F 统计量随 ŷ 的存储精度在第 3 位变化：double 为 1.2783，float 为 1.2857，Stata 为 1.2840。Stata 自己的 `estat ovtest` 会先标准化拟合值，那一项完全一致。

### D3. 作者代码中的陷阱

- **`modelselect` 忽略 `if`**：第 6、9 章的 `modelselect` 程序声明了 `[if]`，回归时却只用 `in`。所以例 9.8 的 `if date >= tq(1950q1)` 不起作用，不同滞后阶数的模型用的样本不同，AIC/SC 比较的不是同一个样本。复现照作者代码的实际行为做。
- **`margins ... at(time=...)` 用错变量**：例 4.8 写的是 `margins, dydx(*) at(time=(0.15 0.30 0.45))`，但模型里的变量是 `time0`。复现改成 `time0`。
- **作者的 `rmse` 调用重复了模型 (d)**：例 6.16 第 2 个 `rmse` 调用的是 `sqft age c.age#c.sqft`，与对应的 `modelsel` 模型（含 `sq_age`）不同。复现时两者都用 `modelsel` 的 8 个模型。
- **`estat imtest, white`**：White 统计量在 `r(chi2)`，`r(chi2_t)` 是信息矩阵检验的总和。
- **Stata 默认存储类型是 float**：`predict`、`gen` 生成的变量存成 float，影响例 6.14 的 RESET 和第 8 章 FGLS 的权重。复现时 Python 一侧也舍入成 float32。

### D4. 蒙特卡洛的做法

书中模拟都是 10,000 次 Stata 随机数。复现用 `poe_data.py` 一次生成的随机数（1,000 次），两边读同一份 CSV，所以每次重复的结果完全一致，但数值与书中不同。附录 5D 的 bootstrap 两边重抽样不同，只展示不比较。附录 8E 的两个 N = 5,000 的设计没有做。

### D5. Stata 的 `statsby` 很慢

`statsby` 用 `if` 选出每一组，每次都要扫描整个数据集（10 万行 × 1,000 组）。第 8、10 章的模拟因此超过了 10 分钟的超时。复现改用按 `in` 分块的循环（`stata/mcrun.ado`），并取消超时：第 8 章约 19 分钟，第 10 章约 12 分钟，第 11 章约 37 分钟（每次重复两次 `ivreg2`），第 16 章约 14 分钟。这些运行有 4 个 Stata 进程同时进行，所以时间只供参考，也没有和 `statsby` 在同等条件下比过快慢。

