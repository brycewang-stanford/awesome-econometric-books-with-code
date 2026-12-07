# StatsPAI 问题汇总：Croissant《Microeconometrics with R》

本文件汇总用 StatsPAI 复现 Yves Croissant《Microeconometrics with R》（Chapman & Hall/CRC 2025）时发现的问题。每个结果都与 Stata 18 MP 逐个数字比对，问题按严重程度排序。书中代码来自作者的 Quarto 源文件（`ycroissant/micsr_book`，commit `7f112cc`），用到 `micsr`、`mlogit`、`AER`、`countreg`、`survival`、`sandwich`、`rdrobust` 等包。其他教材的问题见同目录下的其他文件。

- **StatsPAI 版本**：1.47.0（PyPI，仓库 `.venv`）。已查 StatsPAI 仓库 CHANGELOG 的 `[Unreleased]`：只有 `sp.tobit` / `sp.intreg` 把 `const` 改名的说明，没有涉及下文任何一条的修复。
- **Stata 版本**：18 MP（另装 `rdrobust`、`rddensity`）。
- **比对结果**：
  - 293 项中 285 项一致（相对误差 ≤ 1e-4，多数在 1e-8 以内），8 项 ⚠️，0 项 ❌。
  - 8 项 ⚠️ 中，3 项来自 A1，2 项来自 A2，其余 3 项是收敛精度差异（C1、C3，以及 D2 的准完全分离）。
- **数据**：作者 GitHub 上 `micsr`、`micsr.data`、`micsr.count`、`necountries` 各包的 `.rda` 文件，都固定在某个 commit。
- **复现时间**：2026-12-03

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：2 条已修，1 条部分修复，2 条此前已修，3 条无需改动；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py` 和 `tests/test_book_dec05_ols.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | `sp.tobit` 的标准误现已与 Stata 的 OIM 一致，se(x3) 0.00128839 |
| A2 | 无需改动 | StatsPAI 停在精确的最小值处（独立的最小二乘精修只移动 < 4e-8），差异来自 Stata 默认的 Gauss-Newton 容差提前停止 |
| B1 | 已修 | `sp.tobit` 和 `sp.intreg` 存下 (b, sigma) 的协方差，`vcov()`、`sp.test`、`sp.nlcom` 都能用。模拟数据上 `test x1 x2` 为 97.4117086，与 Stata 一致 |
| B2 | 部分修复 | 此前已有 `sp.regress(vce="cr0")`。新增 `sp.intreg(het=)`（异方差 tobit / 区间回归），系数和 SE 与 Stata `intreg, het()` 一致到 1e-6；新增 `sp.mle`（通用 ML，与 Stata `mlexp` 一致到 1e-6），Weibull 区间回归可以用它写似然。书中的异方差 logit 是 `mlogit(heterosc=TRUE)`（HMNL），是另一种模型，本轮不做。`endogtest` 和 `cmtest(test="reset")` 本轮没有做 |
| C1 | 无需改动 | Stata 按默认容差提前停止，StatsPAI 在极大值处 |
| C2 | 已修 | `sp.nlogit` 和 `sp.clogit` 的 `model_info` 都新增 `n_cases`（选择情形数）和 `n_rows`（行数，对应 Stata `e(N)`）。`nobs` 的含义不变 |
| C3 | 无需改动 | Stata 提前停止，StatsPAI 在极大值处（λ = 0.461881） |
| C4 | 此前已修 | `sp.cloglog` 检测到准完全分离时发 `ConvergenceWarning`。不自动剔除变量 |
| D | 无需改动 | 数据与 R 包一侧的问题 |

## 一览

| 编号 | 问题（一句话） | 严重程度 |
|---|---|---|
| A1 | `sp.tobit` 的标准误来自有限差分 Hessian，步长不随回归元的尺度调整，与 Stata 的解析 OIM 最多差 0.8% | 偏离的数值 |
| A2 | `sp.ivpoisson(errors="multiplicative")` 的 GMM 估计与 Stata `ivpoisson gmm, multiplicative` 差 4e-4（一步）到 1.2e-3（两步），原因未查明 | 偏离的数值（待查） |
| B1 | `sp.tobit` 不存协方差矩阵，`sp.test` 拒绝做联合检验 | 中 |
| B2 | 缺少的函数：~~log-rank 检验~~（撤销：`sp.logrank_test` 在 1.47.0 已有）、~~ML 随机效应~~（撤销：`sp.mixed(..., method="ml")` 即 `xtreg, mle`）、异方差 tobit / `intreg, het()`、CR0 聚类标准误、通用 ML（类似 `mlexp`）、~~条件矩检验（`cmtest`）~~（撤销：`sp.cmtest` 在 1.47.0 已有，probit / tobit 之后）、异方差 logit、Weibull 区间回归 | 中 |
| C1 | `sp.ivprobit(method="mle")` 的收敛点与 Stata 差 8e-5（系数）、1.5e-4（标准误） | 低 |
| C2 | `sp.nlogit` 的样本量是选择情形数（434），而 `sp.clogit` 和 Stata 的 `e(N)` 都是行数（2170） | 低 |
| C3 | `sp.nlogit` 在似然很平的 λ 方向上提前停止：λ = 0.461881，Stata 是 0.461892 | 低 |
| C4 | `sp.cloglog` 不检测准完全分离：`workschl` 的系数发散，没有警告也没有剔除 | 低 |
| D | 不是 StatsPAI 的问题：`drinks` 的非整数计数、`trips` 数据的准完全分离、书中 `binomreg` 用期望信息矩阵、`poly()` 的正交基 | — |

## A1 `sp.tobit` 的标准误：有限差分步长不随尺度调整（偏离的数值）

§11.3，贸易保护的控制函数 tobit（`trade_protection`，194 个行业）。`x1 = vshipped / imports / elast`、`x2 = cap * x1`，最大值约 6,500，系数约 0.003。

```python
import numpy as np, statspai as sp
from mx_data import read_data
from mxfit import resid, dummies
tp = read_data("trade_protection")
tp["y"] = tp.ntb / (1 + tp.ntb)
tp["x1"] = tp.vshipped / tp.imports / tp.elast
tp["x2"] = tp.cap * tp.x1
tp["x3"] = tp.labvar
inst = dummies(tp, "sic3") + ["k_serv", "inv", "engsci", "whitecol", "skill", "semskill", "cropland",
       "pasture", "forest", "coal", "petro", "minerals", "scrconc", "bcrconc", "scrcomp", "bcrcomp",
       "meps", "kstock", "puni", "geog2", "tenure", "klratio", "bunion"]
for v in ("x1", "x2", "x3"):
    tp["rho_" + v] = resid(sp.regress(f"{v} ~ " + " + ".join(inst), data=tp))
xs = ["x1", "x2", "x3", "rho_x1", "rho_x2", "rho_x3"]
sp.tobit(tp, "y", xs, ll=0).std_errors["x3"]      # 0.0012990
```

```stata
tobit y x1 x2 x3 rho_x1 rho_x2 rho_x3, ll(0)    // se(x3) = 0.0012884
```

- **数值**：两边的系数一致到 1e-7。标准误中，`x3` 是 0.0012990，Stata 是 0.0012884（差 0.8%）；另外两个模型（GH、Short）分别差 0.06% 和 0.12%。
- **怀疑原因**：Hessian 用固定的绝对步长做数值差分，没有按参数或回归元的尺度缩放。
- **验证**：在同一组估计值上，用解析得分函数做中心差分、步长取 `1e-6 * max(|θ|, 1e-3)`，得到的标准误和 Wald 检验与 Stata 完全一致（脚本中的 `tobit_vcov`）。
- **建议**：用解析 Hessian（tobit 的 Hessian 有闭式解），或至少按参数尺度设定步长。

## A2 `sp.ivpoisson` 乘法误差 GMM 与 Stata 不同（偏离的数值，待查）

§12.4，男性吸烟量（`cigmales`，6160 人）。`habit` 是内生变量，工具变量为 `age3 educ3 educage lagprice reslgth`。

```python
exo = ["price", "restaurant", "income", "age", "age2", "educ", "educ2", "famsize", "race_white"]
ins = ["age3", "educ3", "educage", "lagprice", "reslgth"]
r1 = sp.ivpoisson(cg, "cigarettes", x=exo, endog="habit", instruments=ins,
                  errors="multiplicative", method="onestep")
r2 = sp.ivpoisson(cg, "cigarettes", x=exo, endog="habit", instruments=ins,
                  errors="multiplicative", method="twostep")
```

```stata
ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative onestep
ivpoisson gmm cigarettes `exo' (habit = `ins'), multiplicative
```

| | StatsPAI | Stata |
|---|---:|---:|
| 一步 `habit` | 0.0030555 | 0.0030560 |
| 一步 `price` | −0.0105539 | −0.0105537 |
| 两步 `habit` | 0.0031684 | 0.0031666 |
| 两步 `_cons` | 0.4190916 | 0.4186013 |
| 两步 Hansen J | 7.46731 | 7.46770 |

- **数值**：系数最多差 4.1e-4（一步）和 1.2e-3（两步），标准误最多差 3e-4。
- **已排除**：把工具变量重新缩放后，两边的结果都不变，所以不像是收敛容差的问题。
- **怀疑原因**：矩条件的写法不同（例如 `y/exp(xb) − 1` 与 `y − exp(xb)`），或一步估计的权重矩阵（`(Z'Z/N)⁻¹` 的归一化）不同。没有进一步确认，所以列为待查，不能断定是 StatsPAI 错。

## B1 `sp.tobit` 没有协方差矩阵（中）

`sp.tobit` 的结果没有 `vcov`，所以 `sp.test(res, [...])` 无法做联合 Wald 检验。§11.3 的两个联合检验（外生性、约束）只能在脚本里自己算 Hessian（`tobit_vcov`）。Stata 的 `test` 可以直接做；Stata 给出的是 F，乘以自由度即为 χ²。

## B2 缺少的函数（中）

| 书中（R） | Stata | 本书中的替代做法 |
|---|---|---|
| `survdiff()` log-rank 检验 | `sts test` | 已改用 `sp.logrank_test`，χ² = 47.655180298 与 Stata 完全相同 |
| `pglm(family=gaussian)` 的 ML 随机效应 | `xtreg, mle` | 已改用 `sp.mixed(method="ml")`：系数、σ_u、σ_e、对数似然与 Stata 一致（✅） |
| `tobit1(scedas=)` 异方差 tobit | `intreg, het()` | `scipy.optimize` |
| `vcovCL(type="HC0", cadjust=FALSE)`，即 CR0 | `vce(cluster)` 再重新缩放 | `sp.regress(cluster=)` 乘以 (G−1)/G·(N−K)/(N−1) |
| `micsr` 的通用 ML、Zellner–Revankar 生产函数 | `mlexp` | `scipy.optimize` |
| `cmtest()` 条件矩检验（probit、tobit） | — | 已改用 `sp.cmtest`（新增 `sec10_4_cmtest`、`sec11_2_cmtest` 两项，✅）：Stata 无此命令，do-file 用 Mata 独立实现（完整截断正态矩、参数 (b, σ)、解析得分、中心差分求 H 与 W，`stata/mx_cmtest.do`），8 个统计量与 `sp.cmtest` 一致到 1e-9，与 R `micsr::cmtest` 一致到 1e-10。`micsr` 的 skewness/kurtosis 报告 z，`sp.cmtest` 报告 χ²(1)=z²。仍缺：`cmtest(test="reset")`（probit 的 RESET 形式，书中 3.218）；第 5 章 GPF 生产函数的 CM 检验不是 probit/tobit，仍手算；第 13 章久期模型的 `cmtest` 未比对 |
| `endogtest()`、SCLS | — | 未比对 |
| `mlogit(heterosc=TRUE)` 异方差 logit 及其 score 检验 | — | 未比对 |
| Weibull 区间回归 | `stintreg` | 未比对 |

## C1 `sp.ivprobit(method="mle")` 的收敛精度（低）

§10.5，银行使用金融衍生品（`federiv`，794 家银行）：

- 系数最多差 8e-5，标准误最多差 1.5e-4；
- 同一模型的 `method="twostep"`（最小 χ²）和控制函数法与 Stata 完全一致；
- 怀疑原因：收敛准则比 Stata 宽。

## C2 `sp.nlogit` 的样本量口径（低）

§14.3，电话服务（`telephone`，434 户 × 5 种服务）。各方的样本量口径不同：

| 估计 | 报告的 N | 含义 |
|---|---:|---|
| `sp.nlogit(...).nobs` | 434 | 户数 |
| `sp.clogit(...)`，同一数据 | 2170 | 行数 |
| Stata `nlogit` 的 `e(N)` | 2170 | 行数 |
| Stata `nlogit` 的 `e(N_case)` | 434 | 户数 |

系数本身没有问题。比对时 Stata 端写的是 `e(N_case)`。建议同一个包里两个离散选择函数采用同一口径，或同时给出两个数。

## C3 `sp.nlogit` 在似然很平的方向上提前停止（低）

共同 λ 的嵌套 logit（§14.3）：

- **两边一致的部分**：对数似然一致到 1e-10。
- **λ**：StatsPAI 0.461881（se 0.110832），Stata 0.461892（se 0.110837）。
- **Wald 检验 λ = 1**：23.5736 对 23.5704，相对差 1.4e-4。
- **其他结果**：模型的系数一致到 1e-4 以内。
- **原因**：λ 方向的似然非常平，StatsPAI 的收敛准则偏宽。

## C4 `sp.cloglog` 不检测准完全分离（低）

§12.3，hurdle 模型的零部分（`trips`）。`workschl > 0` 的家庭全部出行，`workschl` 的系数因此发散。

- **StatsPAI**：`sp.cloglog` 照常返回一个很大的系数，不给警告。
- **Stata**：`cloglog` 默认剔除该变量和 302 个被完美预测的观测，加 `asis` 才保留。
- **影响**：两边在不同的大数值处停下，其余系数差到 9e-4。
- **建议**：像 Stata 一样报告并剔除，或者至少给出警告。

## D 不是 StatsPAI 的问题

1. **`drinks` 的计数不是整数**（§12.4 的 `escount`）。Stata `etpoisson` 拒绝非整数因变量，所以内生转换计数模型没有比对。
2. **`trips` 数据的准完全分离**（见 C4）。系数发散是数据本身的性质，zip/zinb 的 inflate 部分同理，`workschl` 不参与比对。
3. **书中 `binomreg` 的标准误用期望信息矩阵**。StatsPAI 和 Stata 默认用观测信息矩阵。§10.4 把四种方差估计（信息矩阵、Hessian、OPG、三明治）都算了一遍，四种都与 Stata 一致。
4. **`poly(x, 2)` 的正交基**（§6、§7）。换成原始平方项后，拟合值、其余系数和检验都不变，只是年龄项的系数换了基，不是差异。
