# StatsPAI 问题汇总：Hill, Griffiths & Lim《Principles of Econometrics》（第 5 版）

本文件汇总用 StatsPAI 复现《Principles of Econometrics》第 5 版（2018），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。Stata 代码来自 Adkins & Hill《Using Stata for Principles of Econometrics》第 5 版。其他教材的问题见 [StatsPAI问题汇总-Wooldridge-Mixtape.md](StatsPAI问题汇总-Wooldridge-Mixtape.md)、[StatsPAI问题汇总-mastering-metrics.md](StatsPAI问题汇总-mastering-metrics.md)、[StatsPAI问题汇总-mostly-harmless-econometrics.md](StatsPAI问题汇总-mostly-harmless-econometrics.md) 和 [StatsPAI问题汇总-practical-introduction-rd.md](StatsPAI问题汇总-practical-introduction-rd.md)。

- **StatsPAI 版本**：1.46.6（PyPI）
- **Stata 版本**：18 MP；第 11 章另用 `ivreg2`（SSC）。
- **比对方法**：`tools/compare.py` 逐项比较系数、标准误、N、检验统计量，`lincom`/`nlcom`/`margins` 结果，描述统计，单位根与协整统计量，VAR 脉冲响应与方差分解，以及蒙特卡洛模拟结果的均值和标准差。相对误差不超过 1e-4 记为一致，实际多数在 1e-10 以内。
- **蒙特卡洛**：Stata 和 NumPy 的随机数不同，所以随机数由 `poe_data.py` 用固定种子一次生成，两边读同一个 CSV 文件，每次重复的结果完全相同。重复次数是 1,000 次，书中是 10,000 次。
- **复现时间**：2026-11-29
- **代码与数据**：[stata.com/texts/s4poe5](https://www.stata.com/texts/s4poe5/) 上的 do 文件和 158 个数据文件。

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
| 16 | probit、logit、IV probit、mlogit、oprobit、Poisson、Tobit、Heckit | 83 | | 1 |
| **合计** | 1,022 项 | **1,004** | **16** | **2** |

**没有发现 StatsPAI 算错的数字。** 18 项差异的原因如下，都在 [PARITY.md](books/principles-of-econometrics/parity/PARITY.md) 的备注里写明：

| 原因 | 个数 | 条目 |
|---|---:|---|
| Stata 的 `arima`、`arch` 在最大值前略早停止；StatsPAI 的对数似然不低于 Stata，参数差在第 4–5 位 | 8 ⚠️ | D1 |
| `dfgls, maxlag(4)` 对所有阶数用同一个样本；`sp.unitroot` 每个阶数用各自的样本，没有选项 | 6 ⚠️ | C9 |
| `sp.liml` 总用 N − K，Stata 不加 `small` 时用 N | 1 ⚠️ | C8 |
| RESET 辅助回归病态（ŷ ≈ 11，ŷ²、ŷ³ 与 ŷ 和常数项几乎共线），F 值随 ŷ 的舍入在第 3 位变动 | 1 ⚠️ | D2 |
| 报告的 N 不同（估计值到 1e-8 一致） | 2 ❌ | C10 |

问题主要是功能缺口：
- `margins` 不支持 `eyex()` 和 `expression()`（C1）。
- 没有 `cnsreg`、`hetregress`、`xthtaylor`、`asclogit`（C3）。
- `garch` 结果没有协方差矩阵（C5）。
- 随机效应结果不报告 θ 和方差分量（C6）。

**速度上 StatsPAI 优势明显。** 第 11 章的蒙特卡洛（每次重复估计 2SLS、LIML 和两个 Fuller 估计量，共 1,000 次重复）StatsPAI 约 16 秒，Stata 约 37 分钟（2,000 次 `ivreg2`）。第 8 章的 21,000 个回归 StatsPAI 约 30 秒，Stata 约 19 分钟。Stata 运行时机器上同时开着别的 Stata 进程，所以这些时间只供参考。

---

## A. 结果与 Stata 不一致

无。

---

## B. 性能

没有发现问题，见上面的速度对比。

---

## C. 易用性与功能缺口

### C1. `sp.margins` 不支持 `eyex()`/`dyex()`/`eydx()` 和 `expression()` · 严重：中

《POE5》第 2、4、16 章大量用 `margins, eyex(x)` 求弹性，用 `margins, expression(exp(xb()))` 求对数线性模型的预测值和边际效应。StatsPAI 都没有，只能把表达式写成 `sp.nlcom` 的字符串。在某一点求值还好办；样本平均弹性要把 N 个观测的项写成一个长表达式，比如例 2.6 有 1,080 项。delta 方法的标准误与 Stata 完全一致，但写法很笨。建议：
- `sp.margins` 加 `elasticity="eyex"|"dyex"|"eydx"`；
- 加 `expression=` 参数，接受预测值的函数。

### C2. `sp.nlcom` 对长表达式递归溢出 · 严重：中

1,080 项的平均弹性写成扁平的加法链，`sp.nlcom` 解析时递归 1,000 多层，报 `RecursionError`。复现时改成平衡二叉树嵌套（`poefit.average_expr`），深度降到 log₂N，结果与 Stata 完全一致，耗时 0.02 秒。建议解析器对 `+` 链迭代处理，或在 C1 实现后不再需要这种写法。

### C3. 缺少几个 Stata 命令 · 严重：中

| Stata | 书中位置 | 复现时的处理 |
|---|---|---|
| `cnsreg`（约束最小二乘） | 例 6.9、6.17 | 把约束代入模型后用 OLS，被消去的系数用 `sp.lincom` 求出。结果与 `cnsreg` 完全相同，但用户要自己推导 |
| `hetregress`（乘性异方差的 ML 和两步估计） | 例 8.4–8.5 | 只复现了书中手工做的 FGLS 步骤 |
| `xthtaylor`（Hausman–Taylor） | 第 15 章末 | 未复现 |
| `asclogit`（备选项特定条件 logit） | 例 16.13 | 未复现 |
| `xttest0` | 例 15.11 | 有 `PanelResults.bp_lm_test()`，结果一致，但名字不好找 |
| `reg3, 2sls` | 例 11.1 | 逐个方程用 `sp.iv(small=True)` 即可；`sp.three_sls` 是 3SLS |

### C4. `sp.lincom` 不接受括号 · 严重：低

例 7.6 的 `lincom 100*(exper + c.educ#c.exper*16)` 在 StatsPAI 里报 "Unknown coefficient '(exper'"。只能手工展开成 `100*exper + 1600*_b[educ:exper]`。`sp.nlcom` 支持括号，`sp.lincom` 也应支持，至少应识别"常数 × 括号内的线性组合"。

### C5. `sp.garch` 的结果没有协方差矩阵 · 严重：中

`GARCHResult` 只有标准误，没有 `vcov`，所以 `sp.lincom`/`sp.nlcom`/`sp.test` 都不能用于联合检验或参数变换。例 14.7–14.8 的 T-GARCH 中，Stata 的 `arch` 系数在 GJR 参数化下等于 α + γ，它的标准误需要 cov(α, γ)，StatsPAI 给不出。复现时改在 Stata 一侧把结果换算成 GJR 形式再比较（`stata/pgjr.ado`）。建议给 `GARCHResult` 加上 `vcov()`，或者加一个 `parameterization="stata"` 选项，按 Stata 的 `tarch` 写法报告。

### C6. `sp.panel(method="re")` 不报告 θ、σ_u、σ_e；FE 不报告 σ_u · 严重：中

`xtreg, re` 报告 θ（例 15.9–15.10 用它手工做 GLS 变换）、σ_u、σ_e 和 ρ；`xtreg, fe` 报告 σ_u、σ_e 和 ρ。StatsPAI 的 `PanelResults` 都没有，复现时只能从 FE 和 BE 回归按 Swamy–Arora 公式自己算。建议放进 `model_info`。

### C7. `sp.mlogit(base=)` 是位置不是取值 · 严重：低

`base=1` 表示"排序后的第 2 个类别"，不是 Stata `baseoutcome(1)` 的"取值为 1 的类别"。照搬 Stata 写法会静默得到错误的基准组：例 16.12 写成 `base=1`，结果以第 2 类为基准。建议改成按取值指定，或者在 `base` 不是合法位置时报错，并在结果里写明基准类别的取值。

### C8. `sp.liml` 没有 `small=` 选项 · 严重：低

`sp.liml` 的标准误总按 N − K 计算（相当于 Stata 的 `small`）。`ivregress liml` 默认用 N，例 11.4 第一个模型因此差 √(428/423)。`sp.iv` 有 `small=`，`sp.liml` 也应该有。

### C9. `sp.unitroot(test="dfgls")` 没有"共同样本"选项 · 严重：低

Stata 的 `dfgls, maxlag(k)` 对 1…k 阶都用 k 阶回归能用的同一个样本。StatsPAI 指定 `lags=j` 时用 j 阶自己的样本，所以只有最高阶与 Stata 一致，低阶差 1e-3 量级。GLS 去趋势用的是整个序列，截短序列模拟不出来。建议加 `common_sample=True`，或者像 Stata 一样一次返回 1…maxlag 的整张表。

### C10. 两处报告的 N 与 Stata 口径不同 · 严重：低

- `sp.panel(method="be")` 的 `nobs` 是组数（716），`xtreg, be` 的 `e(N)` 是观测数（3,580）。
- `sp.heckman(method="twostep")` 的 `nobs` 是被选中的观测数（428），`method="ml"` 却报告全部 753 个，与 Stata 一致。同一个函数两种方法口径不同。

### C11. 小问题

- `sp.corrgram` 的列名是 `AC`/`PAC`/`Q`，`sp.margins` 的边际效应列是 `dy/dx`，`sp.margins_at` 的是 `margin`。同类结果的列名不统一。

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

