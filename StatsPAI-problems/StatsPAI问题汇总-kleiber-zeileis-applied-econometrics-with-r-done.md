# StatsPAI 问题汇总 — Kleiber & Zeileis《Applied Econometrics with R》（2008）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已先查过 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都还没有处理（与之相关的只有
  “`sp.hurdle` / `sp.zinb` 公式里的 `| ...` 不再被静默忽略”，见文末）。
- 范围：R 包 AER 的七个 demo（`Ch-Intro` … `Ch-Programming`），即书的第 1–7 章。脚本在
  [`books/kleiber-zeileis-applied-econometrics-with-r/`](../books/kleiber-zeileis-applied-econometrics-with-r/)，
  逐例报告见 [`parity/PARITY.md`](../books/kleiber-zeileis-applied-econometrics-with-r/parity/PARITY.md)。
- 复现数据：`load(...)` 来自该目录的 `kz_data.py`（从 CRAN 包 AER 1.2-17 等的 GitHub 镜像下载 `.rda`）。
  下文代码默认已执行：
  ```python
  import numpy as np, pandas as pd, statspai as sp
  from kz_data import load
  ```

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.zinb` 报告 `converged=False`，膨胀方程的系数和标准误停在平坦的脊上 | 数值 / 收敛 | 5 |
| B1 | `sp.xtabond` 的 Sargan 统计量用 e'e/(N−k) 作 σ²，与 xtabond2 差一个 N/(N−k) 因子 | 约定不同 | 3 |
| B2 | `sp.garch` 默认 `vce="oim"`，而 Stata `arch` 默认 OPG；`sp.arima` 却默认 `"opg"` | 默认值不一致 | 6 |
| B3 | 预测接口不统一：`regress` 用 `newdata=`，`probit`/`logit` 用 `data=`，`qreg` 结果没有 `predict` | 接口不一致 | 1, 4, 5 |
| C1 | `sp.tobit` 结果不存协方差矩阵，联合 Wald 检验（`sp.test`）无法进行 | 缺功能 | 5 |
| C2 | `sp.sureg` 没有 `dfk`（自由度修正）选项 | 缺功能 | 3 |
| C3 | `sp.poisson` 没有 OPG 方差（`vce(opg)` / `sandwich::vcovOPG`） | 缺功能 | 5 |
| C4 | `sp.hurdle` 的零部分不能有自己的解释变量；没有零截断负二项（`tnbreg`） | 缺功能 | 5 |
| C5 | `sp.panel(method="re")` 只有 Swamy–Arora，没有 Wallace–Hussain / Amemiya / Nerlove | 缺功能 | 3 |
| C6 | HAC 没有预白化、二次谱核和自动带宽（`kernHAC`、`NeweyWest`） | 缺功能 | 4 |
| C7 | Durbin–Watson 检验只有统计量，没有 p 值 | 缺功能 | 4, 7 |
| C8 | 没有通用的最大似然 / 优化接口（R `optim`、Stata `ml`） | 缺功能 | 7 |
| C9 | 其他缺口：LTS、Holt–Winters、Yule–Walker `ar()`、Phillips–Ouliaris、`StructTS`、RE 波动检验、分位数间的联合检验 | 缺功能 | 4, 6 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 13 条逐条处理完毕：10 条已修，1 条部分修复，2 条无需改动；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_count.py`、`tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_systems.py`、`tests/test_book_dec05_ols.py` 和 `tests/test_book_dec05_tsmisc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | 估计值本来就对，`converged=False` 来自 BFGS 起始拟合。zip、zinb、hurdle 改在牛顿精修后的点上判断收敛，失败时发 `ConvergenceWarning`。Stata 收紧容差后 inflate quality −8.3968246（SE 4.1057233），我们 −8.3968248（SE 4.1057247） |
| B1 | 无需改动 | 有记录的约定：σ² 用 N−k 作除数，`sp.xtabond` 的 docstring 和模块文档已写明与 xtabond2 的差别 |
| B2 | 无需改动 | 有记录的默认值：`sp.garch` 的 docstring 写明 Stata `arch` 默认 OPG，传 `vce="opg"` 即可对应 |
| B3 | 已修 | `sp.probit` / `sp.logit` / `sp.cloglog` 的 `predict` 接受 `newdata=`；`sp.qreg` 结果新增 `predict`，新数据上等于手算的 x'b |
| C1 | 已修 | `sp.tobit` 存下 (b, sigma) 的协方差，`vcov()`、`sp.test`、`sp.nlcom` 都能用，`test x1 x2` 与 Stata 一致 |
| C2 | 已修 | `sp.sureg` 新增 `dfk=` 和 `small=`。`sureg, dfk` 的 y1:x1 0.640766944093138（SE 0.1476657955123），与 R systemfit 默认一致 |
| C3 | 已修 | `sp.poisson` 和 `sp.nbreg` 新增 `vce="opg"`。Poisson SE(quality) 0.007072277，与 Stata `vce(opg)` 一致 |
| C4 | 已修 | `sp.hurdle` 的零部分可以有自己的解释变量（`"y ~ x | z"` 或 `zero=[...]`），与 `pscl::hurdle` 一致到 1e-6，对数似然 −1556.22924536 相同。新增 `sp.tnbreg`（零截断负二项），系数、SE 和 lnalpha 与 Stata `tnbreg` 一致到 1e-6 |
| C5 | 已修 | `sp.panel(method="re")` 新增 `random_method=`（Amemiya、Wallace–Hussain、Nerlove）和 `effect="twoways"`，与 plm 一致到 1e-12。书中三家公司的 Grunfeld 用 Wallace–Hussain 拟合，θ = 0.837383，系数 −109.977 / 0.10428 / 0.34478，与书中 0.8374 一致 |
| C6 | 已修 | `sp.regress(robust="hac")` 新增预白化、二次谱核和自动带宽（Andrews、Newey–West 1994），与 R `kernHAC` / `NeweyWest` 一致到 1e-9 |
| C7 | 已修 | 新增 `sp.dwtest`（Imhof 精确法和精确矩正态近似），`estat dwatson` 也给出 p 值。n = 40 时为 0.36281642682982，R `lmtest::dwtest` 为 0.362816426829731。n = 150 的精确值 0.000174197470548 等于 `CompQuadForm::imhof`，R 默认的 Pan 算法（15 次迭代）在这里给 0.273，是错的 |
| C8 | 已修 | 新增 `sp.mle`，即通用的极大似然接口（类似 Stata `mlexp`）。方差可取 oim、opg、robust、cluster，与 `mlexp` 一致到 1e-6 |
| C9 | 部分修复 | 此前已加 Holt–Winters。新增 `sp.ar_yw`，与 R `ar.yw` 一致（ar 0.516977668052114 / −0.219159559813625，var.pred 1.10173916313361，预测和 AIC 也相同）；新增 `sp.phillips_ouliaris`，Pu 与 `urca::ca.po` 一致到 1e-10。`StructTS` 的 BSM 可用 `sp.ucm(model="lltrend", seasonal=s)`。LTS 不做，`MASS::lqs` 靠随机子抽样，没有确定的参考值。RE 波动检验和分位数间的联合检验本轮没有做 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 数值 / 收敛

1. **A1 `sp.zinb` 不收敛，膨胀方程停在脊上。**
   Stata：`zinb trips quality skiyes income userfeeyes costC costS costH, inflate(quality income)`。
   ```python
   rd = load("RecreationDemand")
   rd["skiyes"] = (rd["ski"] == "yes").astype(float)
   rd["userfeeyes"] = (rd["userfee"] == "yes").astype(float)
   X = ["quality", "skiyes", "income", "userfeeyes", "costC", "costS", "costH"]
   z = sp.zinb(data=rd, y="trips", x=X, inflate=["quality", "income"])
   z.model_info["converged"]                                  # False（maxiter=2000, tol=1e-10 也是 False）
   z.params["inflate_quality"], z.std_errors["inflate_quality"]   # -8.396825, 4.105725
   z.diagnostics["Log-Likelihood"]                            # -721.95139131
   ```
   Stata：`inflate_quality` = −8.396316，标准误 4.103117；对数似然与 StatsPAI 相同（差 1e-9）。
   其余系数相差 1e-5 以内。推测：似然在 `inflate_quality` 方向非常平（R 的 `zeroinfl` 也给出约 −8.4，
   标准误约 4.1），StatsPAI 的收敛判据按参数变化判断，在脊上走不完；数值本身离最优点很近，
   但 `converged=False` 时仍然照常报告结果、只在 `model_info` 里留一个标志，用户很难注意到。
   建议：不收敛时发出警告；收敛判据改用梯度范数（如 Stata 的 `nrtolerance`）。

## B. 约定不同 / 默认值不一致

1. **B1 `sp.xtabond` 的 Sargan 统计量比 xtabond2 小 N/(N−k) 倍。**
   Stata：`xtabond2 lemp L(1/2).lemp L(0/1).lwage lcapital L(0/1).loutput yr*, gmm(lemp, lag(2 .)) iv(L(0/1).lwage lcapital L(0/1).loutput yr*) noleveleq twostep robust`。
   ```python
   E = load("EmplUK")
   for v in ["emp", "wage", "capital", "output"]:
       E[f"l{v}"] = np.log(E[v])
   r = sp.xtabond(E, y="lemp", x=["l(0/1).lwage", "lcapital", "l(0/1).loutput"],
                  id="firm", time="year", lags=2, twostep=True, robust=True, time_dummies=True)
   r.model_info["sargan_stat"], r.model_info["hansen_stat"]   # 73.858108, 30.112467
   ```
   xtabond2：Sargan χ²(25) = 75.46372（一步、两步相同），Hansen J = 30.112467（与 StatsPAI 一致，
   系数和标准误也一致）。75.46372 × 598/611 = 73.85811，611 是观测数、13 是系数个数，所以 StatsPAI
   的一步 σ² 用了 e'e/(N−k)，xtabond2 用 e'e/N（Stata 自带 `xtabond` 的 `estat sargan` 又是 73.7346）。
   建议：与 xtabond2 对齐，或者在结果里说明用的是哪个 σ²。

2. **B2 `sp.garch` 与 `sp.arima` 的默认方差估计相反。**
   `sp.garch(y, p=1, q=1, mean=False)` 默认 `vce="oim"`；Stata `arch` 默认 `vce(opg)`，R `tseries::garch`
   也是 OPG。`sp.arima` 却默认 `vce="opg"`（同 Stata `arima`）。
   ```python
   mp = load("MarkPound")
   sp.garch(mp["value"].to_numpy(), p=1, q=1, mean=False).std_errors["alpha[1]"]             # 0.026725
   sp.garch(mp["value"].to_numpy(), p=1, q=1, mean=False, vce="opg").std_errors["alpha[1]"]  # 0.0138523
   ```
   Stata `arch value, noconstant arch(1) garch(1)`：0.0138523。默认调用的标准误
   几乎是 Stata 和 R 的两倍（`omega` 0.0028877 对 0.0012972）。两种方差在模型正确时渐近相同，
   这里差这么多本身说明模型设定有问题，但从 Stata 或 R 迁移的用户会以为 StatsPAI 算错了。
   建议：默认值与 `sp.arima` 一致、与 Stata 一致（OPG），或在文档里写明差别。

3. **B3 预测接口不统一。**
   ```python
   fit = sp.regress("np.log(subs) ~ np.log(citeprice)", data=j)
   fit.predict(newdata=nd, what="prediction")       # 可以
   sw = load("SwissLabor"); sw["part"] = (sw.participation == "yes").astype(float)
   pr = sp.probit("part ~ income + age", data=sw)
   pr.predict(newdata=sw.head(3))                   # TypeError: unexpected keyword argument 'newdata'
   pr.predict(data=sw.head(3))                      # 可以
   c = load("CPS1988"); c["lw"] = np.log(c.wage)
   q = sp.qreg(c, "lw ~ experience + education", quantile=0.5)
   hasattr(q, "predict")                            # False（QuantileRegressionResult），只能手算 X @ params
   ```
   R 的 `predict(fm, newdata = ...)` 对所有模型通用。建议所有结果都接受 `newdata=`，并给 `qreg` 加
   `predict`。

## C. 缺功能

1. **C1 `sp.tobit` 没有协方差矩阵。** 书中 `linearHypothesis(aff_tob, c("age = 0", "occupation = 0"), vcov = sandwich)`：
   ```python
   A = load("Affairs")
   t = sp.tobit(A, y="affairs", x=["age", "yearsmarried", "religiousness", "occupation", "rating"],
                ll=0, vce="robust")
   t.vcov()                                   # MethodIncompatibility：没有协方差矩阵
   sp.test(t, "age = 0, occupation = 0")      # MethodIncompatibility：需要完整协方差
   ```
   Stata：`tobit ..., ll(0) vce(robust)` 后 `test age occupation`。标准误本身与 Stata 一致，说明协方差
   已经算出来了，只是没有存。

2. **C2 `sp.sureg` 没有 `dfk`。** 书中 `systemfit(..., method = "SUR")` 默认用
   √((T−k_i)(T−k_j)) 修正误差协方差，即 Stata 的 `sureg ..., dfk`。Grunfeld（Chrysler、IBM）：
   `value_chr` 的标准误，`sureg` 0.0180534（= `sp.sureg`），`sureg, dfk` 0.0195817（= 书中数值）。
   `sp.sureg` 的签名只有 `method, maxiter, tol, alpha`。

3. **C3 `sp.poisson` 没有 OPG 方差。** `sp.poisson(f, data=rd, robust="opg")` 报错，可选值只有
   `cluster / hc0 / hc1 / nonrobust / robust`。书中 `sqrt(diag(vcovOPG(rd_pois)))`、Stata `vce(opg)`；
   脚本里只能用得分手算。

4. **C4 `sp.hurdle` 的两部分只能用同一组解释变量；没有零截断负二项。** 书中
   `hurdle(trips ~ . | quality + income, dist = "negbin")`：零部分只用 `quality`、`income`。
   `sp.hurdle(data, y, x, count_model, ...)` 没有给零部分单独指定变量的参数；而 StatsPAI 也没有
   单独的零截断负二项（Stata `tnbreg, ll(0)`）可以拼出来。脚本只能比对“两部分同一组变量”的设定。

5. **C5 随机效应只有 Swamy–Arora。** 书中 `plm(..., model = "random", random.method = "walhus")`，
   Grunfeld 只取三家公司：
   ```python
   G = load("Grunfeld")
   g3 = G[G.firm.isin(["General Electric", "General Motors", "IBM"])].assign(firm=lambda d: d.firm.astype(str))
   sp.panel(g3, "invest ~ value + capital", entity="firm", time="year", method="re")
   # ValueError：组间回归没有剩余自由度，至少需要 4 个个体
   ```
   Stata `xtreg, re` 同样拒绝（这一点两者一致）。缺的是 Wallace–Hussain（用混合 OLS 残差）、
   Amemiya、Nerlove 这些不依赖组间回归的方差分量估计。脚本手算 θ = 0.8374 后用 `sp.regress` 拟合。

6. **C6 HAC 方差的选项不全。** 书中 `kernHAC(fm)`（二次谱核、Andrews 自动带宽、VAR(1) 预白化）
   和 `NeweyWest(fm)`（Newey–West 自动带宽、预白化）。`sp.regress(..., robust="newey", hac_lags=)`
   只有 Bartlett 核和固定滞后，没有预白化，也没有 Andrews / Newey–West 自动带宽。

7. **C7 Durbin–Watson 检验没有 p 值。** `sp.estat(fit, "dwatson")` 只返回 d。书中 `dwtest()` 给出
   精确 p 值（Pan 算法，或正态近似），第 7 章的模拟正是比较 DW 与 BG 检验的功效；StatsPAI 版只能做
   BG 的功效。Stata `estat dwatson` 也没有 p 值，但 R 的 `lmtest` 有。

8. **C8 没有通用的最大似然接口。** 第 7 章用 `optim(par0, nlogL, hessian = TRUE)` 估计
   Zellner–Revankar 生产函数，Stata 用 `ml model lf`。StatsPAI 没有对应的“给定对数似然求极值、
   以 Hessian 求标准误”的函数，脚本改用 SciPy。

9. **C9 其他缺口**（均为书中出现、StatsPAI 没有的方法）：
   - `MASS::lqs`（LTS 稳健回归），第 4 章 OECD 增长回归；
   - `HoltWinters()`（Stata：`tssmooth shwinters`），第 6 章；
   - `ar()` 的 Yule–Walker 估计与 AIC 定阶；
   - `po.test()`（Phillips–Ouliaris 协整检验）；
   - `StructTS()`（基本结构模型）和 `efp(type = "RE")`（递归估计波动检验）；
   - `anova(rq1, rq2)`：不同分位点系数相等的联合 Wald 检验（Stata：`sqreg` 后 `test`）。

## 不是 StatsPAI 的问题

- **Stata `arima` 在两个模型上停在局部最优**（第 6 章 BIC 网格）：ARIMA(2,1,2)(0,1,0)₄ 上 StatsPAI 与 R 的
  BIC 一致（−352.709 / −352.705），Stata 停在更低的似然（BIC −350.850）；ARIMA(2,1,2)(1,1,0)₄ 上
  StatsPAI 找到比 R 和 Stata 都高的似然。
- **MurderRates logit 的完全分离**（第 5 章）：`southern = yes` 完全预测 `executed`。R 的 `glm` 给出发散的
  巨大系数，Stata 和 StatsPAI 都删掉该变量（N = 29），两者一致。
- **R 与 Stata 的样本分位数规则不同**（第 2 章）：R 默认 type 7。`sp.sumstats(percentile_method="linear")`
  就是 type 7，Stata 一方手写了同样的规则。
- **结构突变的 supF 刻度**（第 6 章）：`sp.structural_break(method="sup-f")` 报告的是 F 刻度，strucchange 的
  `sctest` 报告 k×F（Wald 刻度）；换算后一致（19.333，断点第 46 期）。文档写清楚即可。
- **已在 `[Unreleased]` 修好的**：1.47.0 中
  `sp.hurdle("trips ~ quality + ... + costH | quality + income", data=rd, count_model="negbin")`
  静默忽略 `|` 之后的部分，零部分仍用全部 7 个变量（已复现：参数名是 `hurdle_quality … hurdle_costH`）。
  按 R 的写法翻译书中代码就会得到另一个模型。`[Unreleased]` 改为报错。本书脚本没有用这种写法。
