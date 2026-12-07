# StatsPAI 问题汇总 — Brooks《Introductory Econometrics for Finance》（第 4 版）

- 原书：Chris Brooks, *Introductory Econometrics for Finance*（4e, 2019），按其 Python 配套
  *Python Guide to Introductory Econometrics for Finance*（Tao & Brooks, 2019）逐例复现；指南代码用
  statsmodels、linearmodels、arch。
- 本仓库：[`books/brooks-econometrics-for-finance`](../books/brooks-econometrics-for-finance/)，第 2–25 章。
- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即最新发布版；2026-12-03 核对过 StatsPAI 仓库
  `CHANGELOG.md` 的 `[Unreleased]`：`sp.qreg` 常数名 `const` → `Intercept` 已在其中修改，下列其余问题都还没修），
  对照 Stata 18 MP。
- 结果：**127 项中 120 项完全一致，4 项 ⚠️、3 项 ❌**，见
  [`PARITY.md`](../books/brooks-econometrics-for-finance/parity/PARITY.md)。
  7 项差异**都不是 StatsPAI 算错**：ARMA 似然多峰时两边停在不同局部极大值（14 个模型中 13 个是
  StatsPAI 的更高，已用 Stata 在 StatsPAI 估计值处求似然验证）；EGARCH / GJR 的稳健标准误受数值 Hessian
  影响（似然有折点）；Stata `tssmooth` 的搜索停得早。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 9 条逐条处理完毕：8 条已修，1 条不改；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_arima.py`、`tests/test_book_dec05_mlsel.py`、`tests/test_book_dec05_garch.py`、`tests/test_book_dec05_ols.py`、`tests/test_book_dec05_var.py` 和 `tests/test_book_dec05_tsmisc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修 | ⚠️ 数值变化。`sp.arima` 对混合 ARMA 加了 ARMA(p−1,q−1) 起点，ARMA(5,4) 的对数似然从 −449.05 升到 −433.5574198971，高于 Stata 默认的 −447.0531，Stata 在我们的估计值上算出同一个数。新极大值的一个 MA 根在单位圆上，MA 系数的标准误很大，已有的 `AssumptionWarning` 会提示 |
| 2 | 已修 | `sp.stepwise` 只在 `method="both"` 时检查 `alpha_in <= alpha_out`。与 Stata `stepwise, pe(.2)` 一样选出 x1 x3 x5 |
| 3 | 已修 | `sp.garch(mean=...)` 接受 `True` / `False`、`1` / `0`、`"constant"`、`"zero"`、`"none"` 等写法，其他取值报错并列出可用值 |
| 4 | 已修 | 接口不变：`residuals()` 仍是方法，GARCH / ARIMA 结果仍是数组属性。把没调用的方法当数据用时立即报 `TypeError` 并提示写成 `result.residuals()`，约定写进了结果类的 docstring |
| 5 | 已修 | 只改文档，数值不变。lag 1–3 与 Stata `varsoc, noconstant` 一致；docstring 写明某个准则在 lag 0 最小时这里会选 0，Stata 不会 |
| 6 | 已修 | `sp.arima` 不再输出 statsmodels 的起始参数警告 |
| 7 | 已修 | 新增 `sp.tssmooth(method="exponential")`，起始值与 Stata 相同，α 按一步预测误差平方和最小化。书中数据拿不到，α = 0.23836 没有复现 |
| 8 | 已修 | 新增 `sp.value_at_risk`（历史、正态和参数分布法，同时给 ES）、`sp.hill` 和 `sp.gpd_fit`（POT）。书中 sp500 数据上与 Stata 参考一致。正态 VaR 90 / 95 / 99（`ddof=0`）为 −.0120671563683990 / −.0155723521823207 / −.0221475165864502，历史 VaR 为 −.00988653970557138 / −.0144381242916621 / −.025965714775369，GPD 的 ξ .3880711934（Stata `mlexp` .38807125），ll 689.82244126 相同。书中两个数没有复现，都是有意的。所谓 Hill ξ = 1.9026 不是标准的 Hill 统计量；GPD VaR 公式里的指数应为 −ξ，按标准公式（即 evir `riskmeasures`）是 −0.026027，书中为 −0.0259755 |
| 9 | 不改 | IRR、NPV 在本包里没有计量用途，`numpy_financial.irr` / `npv`（MIT 许可）已经提供 |
| 不是 StatsPAI 的问题 | 无需改动 | 均为 Stata 或数据一侧的原因 |

## 总览（按严重程度）

| # | 问题 | 类型 | 章 |
|:-:|---|---|:-:|
| 1 | `sp.arima` 在 ARMA(5,4) 停在较低的局部极大值（对数似然比 Stata 低 2.0） | 数值 / 局部最优 | 11 |
| 2 | `sp.stepwise(method="forward", criterion="pvalue")` 也要求 `alpha_in <= alpha_out`，纯向前选择用不到 `alpha_out`，却会报错 | 报错 | 7 |
| 3 | `sp.garch(mean="constant")` 报 `invalid literal for int()`，看不出 `mean` 只接受布尔值 | 报错信息 | 19 |
| 4 | 残差的取法不一致：`EconometricResults.residuals()` 是方法，`GARCHResult.residuals`、`ARIMAResult.residuals` 是数组属性；`EconometricResults` 没有 `.resid` | 易用性 | 10, 19 |
| 5 | `sp.varsoc(..., trend="n")` 多出一行 lag 0（零参数模型）及 lag 1 的 LR 检验；Stata `varsoc, noconstant` 没有 lag 0 | 与 Stata 不同 | 18 |
| 6 | `sp.arima` 高阶模型反复输出 “Non-stationary/Non-invertible starting parameters” 警告 | 易用性 | 11 |
| 7 | 没有 Stata `tssmooth exponential` 式的平滑（初值取前半样本均值、最小化一步预测误差平方和）；`sp.ets` 是另一种（ML 估计初值） | 缺功能 | 13 |
| 8 | 没有 VaR / 极值理论工具：正态与历史 VaR、Hill 估计量、广义 Pareto 分布的 ML 拟合 | 缺功能 | 25 |
| 9 | 没有内部收益率（IRR）等金融小函数（`np.irr` 已从 NumPy 移除） | 缺功能 | 2 |

不是 StatsPAI 的问题（详见下文）：Stata `arima` / `arch` / `tssmooth` 的默认收敛标准停得早（do-file 用更严的容差）；
Stata `arima` 在 14 个 ARMA 模型上停在比 StatsPAI 低的局部极大值；EGARCH / GJR 稳健标准误的数值 Hessian 差异；
指南代码本身的若干问题（第 10、12、18 章）以及指南印出的 Johansen 统计量来自更早的数据版本。

---

以下按章节列出复现代码、两边的数字和推测原因。

## 第 2–10 章：描述统计、回归、检验、分位数回归、主成分、诊断检验

- 结果：**42 项全部一致**。用到 `sp.sumstats`、`sp.regress`（含 `robust="hc1"`、`robust="newey", hac_lags=6`）、
  `sp.test`、`sp.qreg`、`sp.pca`、`sp.estat`（`hettest`（`rhs=True`，iid 与 fstat 两种）、`dwatson`、
  `bgodfrey`、`normality`、`reset`）、`sp.chow_test`、`sp.cusum_test(method="ols")`。

### B. 报错 / 易用性

1. **`sp.stepwise` 纯向前选择也要求 `alpha_in <= alpha_out`。** 指南第 7 章的向前选择用 p < 0.2 作进入标准：

   ```python
   d = bf_data.macro().dropna()
   X = ["ersandp", "dprod", "dcredit", "dinflation", "dmoney", "dspread", "rterm"]
   sp.stepwise(d, "ermsoft", X, method="forward", criterion="pvalue", alpha_in=0.2)
   # MethodIncompatibility: alpha_in=0.2 exceeds alpha_out=0.1; a term could enter and leave in turn forever.
   sp.stepwise(d, "ermsoft", X, method="forward", criterion="pvalue", alpha_in=0.2, alpha_out=0.3).selected
   # ['ersandp', 'rterm', 'dinflation']（与指南结果相同）
   ```

   Stata `stepwise, pe(.2): regress ...`（只有 `pe()`）就是纯向前选择，不要求 `pr()`；只有同时给 `pe()` 和 `pr()`
   时才要求 `pe < pr`。建议：`method="forward"` 时忽略 `alpha_out`，或只在 `method="both"` 时检查。
   另外指南的规则（每个候选变量单独加入后按 p 值排一次序、p < 0.2 的全部保留）与逐步选择不同，
   本书用 `sp.regress` 写出，不算 StatsPAI 的问题。

2. **残差的取法不一致。** `sp.regress(...).residuals` 是方法（要写 `.residuals()`），`.resid` 报
   `AttributeError`（报错信息已提示 `.residuals()`）；而 `sp.garch(...).residuals`、`sp.arima(...).residuals`
   是 `ndarray` 属性。同一个名字在不同结果对象里一个要加括号、一个不能加，写通用代码时容易出错。

## 第 11–13 章：ARMA、预测、指数平滑

- 结果：`corrgram`、ARMA(1,1)、AR(2) 预测（静态与动态）等 **14 项一致**；36 个 ARMA(p, q) 的 AIC/SBIC 网格
  6 行中 2 行 ⚠️、2 行 ❌；指数平滑 1 项 ⚠️。

### A. 数值 / 局部最优

1. **ARMA(5,4)：`sp.arima` 停在较低的局部极大值。**

   ```python
   dhp = bf_data.ukhp()["dhp"].to_numpy()
   sp.arima(dhp, order=(5, 0, 4)).log_likelihood   # -449.0526（AIC 920.105）
   ```

   Stata `arima dhp, ar(1/5) ma(1/4)`：对数似然 −447.053（AIC 916.106），高 2.0。
   推测原因：高阶 ARMA 似然多峰，单一起点只到局部极大值。
   **反过来的情况更多**：其余 13 个两边不同的模型里，`sp.arima` 的极大值更高，例如 ARMA(4,3)
   StatsPAI −434.1646、Stata −454.49。在 Stata 中用 `arima ..., from(b, copy) iterate(0)` 代入 StatsPAI 的估计值，
   得到的对数似然与 StatsPAI 完全相同（ARMA(4,3)、(5,2)、(3,5) 都验证过），所以 StatsPAI 那边的结果是真的更优。
   建议：`sp.arima` 提供多起点选项（`sp.mswitch` 已有 `starts=`），或在 `order` 较大时默认多试几个起点。

### B. 易用性

1. **高阶 ARMA 反复输出起始值警告。** 拟合 ARMA(3–5, 1–5) 时每次都打印
   `EstimationWarning: Non-stationary starting autoregressive parameters found. Using zeros as starting parameters.`
   （来自 statsmodels 的起始值），网格搜索时刷屏。建议：起始值退回零时只在 `verbose` 下提示。

### C. 缺功能

1. **没有 Stata 式的 `tssmooth exponential`。** `sp.ets(y, model="ANN")` 是状态空间的简单指数平滑，
   初值和平滑系数一起用 ML 估计（与指南 statsmodels `ExponentialSmoothing` 的做法一致：α = 0.2328，l₀ = 0.2510）；
   Stata `tssmooth exponential` 则固定初值为前半样本均值，只对 α 最小化一步预测误差平方和（α = 0.23836）。
   本书用 NumPy 写出 Stata 的版本（`bf_smooth.py`，与 Becketti 一书的 `bk_smooth.py` 相同）。
   建议：`sp.ets` 加 `init="stata"`，或增加 `sp.tssmooth(...)`（exponential / dexponential / hwinters / ma）。

## 第 14–18 章：2SLS、GMM、VAR、单位根、协整

- 结果：**31 项全部一致**。用到 `sp.iv(..., small=False)`（含 `robust="hc0"`）、`sp.var`、`sp.varsoc`、
  `granger_table()`、`sp.irf(..., orthogonal=False)`、`fevd()`、`sp.unitroot`（`adf`、`dfgls`）、
  `sp.johansen`（`trend="ct"`，trace 与 maxeig）、`sp.vec`。

### B. 与 Stata 不同（不影响数值）

1. **`sp.varsoc(trend="n")` 有 lag 0 行。** 无常数项时 lag 0 是零参数模型，Stata `varsoc ..., noconstant`
   不报这一行，因而也没有 lag 1 的 LR 检验；StatsPAI 报出 lag 0（LL = −601.83）和 lag 1 的 LR = 6992.96。
   其余各行（LL、LR、FPE、AIC、HQIC、SBIC）与 Stata 完全相同。建议：与 Stata 一致，`trend="n"` 时从 lag 1 开始，
   或在文档中说明。

## 第 19–20 章：ARCH/GARCH、季节性、马尔可夫转换

- 结果：ARCH LM、GARCH(1,1)、条件方差的静态与动态预测、1 月虚拟变量、两状态马尔可夫转换（含转移概率、持续期）
  **12 项一致**；EGARCH 1 项 ❌、GJR 1 项 ⚠️（只差在稳健标准误，见“不是 StatsPAI 的问题”）。

### B. 报错信息

1. **`sp.garch(mean="constant")` 的报错看不出原因。**

   ```python
   sp.garch(y, p=1, q=1, mean="constant")
   # ValueError: invalid literal for int() with base 10: 'constant'
   ```

   `mean` 是布尔值（有无常数项），但 arch 包的同名参数 `mean="Constant"` 是字符串，从 arch 迁移过来很容易这样写。
   建议：检查类型，报“`mean` 应为 True/False；均值方程的 AR 项用 `ar=`”。

## 第 21–25 章：面板、受限因变量、模拟、Fama–MacBeth、VaR

- 结果：**21 项全部一致**。用到 `sp.panel`（`fe`、`re`）、`sp.logit` / `sp.probit`（`robust="robust"`）、
  `sp.margins`、`sp.garch(vce="opg")` 及 `.forecast()`、`sp.fama_macbeth`。模拟（DF 临界值、亚式期权、
  GARCH 自助法 MCRR）由 Python 生成随机数写入缓存，Stata 读同一批数，结果一致。

### C. 缺功能

1. **没有 VaR / 极值理论工具。** 第 25 章的正态 VaR、历史 VaR（分位数）、Hill 尾部指数估计、
   广义 Pareto 分布（GPD）的极大似然拟合，都只能用 NumPy / SciPy 写（本书如此，结果与 Stata `mlexp` 一致）。
   `GARCHResult.value_at_risk` 只覆盖 GARCH 条件分布下的 VaR。建议：`sp.var_risk(returns, method="normal"|"historical"|"evt")`、
   `sp.hill(...)`、`sp.gpd_fit(...)`。优先级低。
2. **没有 IRR 等金融小函数**（第 2 章）：`np.irr` 已从 NumPy 移除，本书用多项式求根。优先级很低。

---

## 不是 StatsPAI 的问题

1. **Stata 的默认收敛标准停得早。** `arima`、`arch` 默认在似然尚未到极大值处停止，do-file 改用
   Newton–Raphson 与更严的容差；对 7,000 多个观测的 GARCH，`nrtolerance(1e-12)` 会一直 “backed up” 到迭代上限，
   改用 `nrtolerance(1e-9)`（个别模型仍到迭代上限，但估计值与 StatsPAI 一致到 1e-5）。ARMA(4,4) 需要 `difficult technique(bfgs)` 才收敛。
2. **ARMA 网格中 13 个模型 Stata 停在更低的局部极大值**（见第 11 章 A.1）。
3. **EGARCH / GJR 的稳健标准误。** 估计值和对数似然两边相差 1e-5 以内，OPG 矩阵相同到 1e-6；
   EGARCH 均值项稳健标准误相差约 1%（StatsPAI 0.005388，Stata 0.005332）。EGARCH 似然含 |z|，有折点，
   数值 Hessian 不稳定：Stata 在同一组估计值处 `iterate(0)` 重算，均值项稳健标准误变成 0.005624。
   GJR 的阈值项同理，差 4e-4。不能判定哪边错。
4. **Stata `tssmooth exponential` 的搜索停得早**：α 与最优值差 1e-4（相对），误差平方和相差 1e-8。
5. **指南代码本身的问题**（已在脚本中照原样复现并给出标准做法）：第 10 章 Chow 检验的两个子样本都包含 1996 年 1 月，
   参数个数用 `df_model` = 7；第 12 章 “样本外” 预测前用全样本重估了 AR(2)；第 18 章第二个 ECM 用当期对数水平而非滞后项；
   第 19 章静态预测对 700 天逐日重估 GARCH（本书按 Stata `predict` 固定参数）；Logit / Probit 的 `cov_type="HC1"`
   按 n/(n − k) 调整，Stata 与 StatsPAI 按 n/(n − 1)。
6. **数据版本**：指南印出的 Johansen 迹统计量（208.2, …）与公开的 `fred.xls` 算出的不同（statsmodels
   `det_order=1` 得 266.0），指南用的是更早版本的数据；statsmodels 的 `det_order=1` 去趋势方式也不完全对应 Stata 五种情形之一
   （与 `trend(trend)` 相差约 1%；`det_order=0` 则与 `trend(constant)` 完全相同）。
