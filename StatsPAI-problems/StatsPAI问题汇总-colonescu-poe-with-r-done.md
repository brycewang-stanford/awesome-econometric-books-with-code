# StatsPAI 问题汇总：Colonescu《Principles of Econometrics with R》

本文件汇总用 StatsPAI 复现 Colonescu《Principles of Econometrics with R》（2016，[bookdown.org/ccolonescu/RPoE4](https://bookdown.org/ccolonescu/RPoE4/)，POE 第 4 版的 R 配套书）时发现的问题，并与 Stata 18 MP 逐个数字比对，按严重程度排序。书中代码是 R（`plm`、`AER`、`lmtest`、`sandwich`、`systemfit`、`nnet`、`sampleSelection` 等），所以这里记的多是「R 有、StatsPAI 没有或不好用」的地方。其他教材的问题见同目录下的其他文件。

- **StatsPAI 版本**：1.47.0（PyPI，仓库 `.venv`）。已对照 StatsPAI `main`（2026-12-03，`7ff8fa0e2`）的 CHANGELOG `[Unreleased]` 和源码，下文各条在 `main` 上仍存在。
- **Stata 版本**：18 MP。
- **比对结果**：228 项中 226 项一致（相对误差 ≤ 1e-4，多数在 1e-10 以内），2 项 ⚠️，0 项 ❌。2 项 ⚠️ 都是 Stata `arch` 提前停止，不是 StatsPAI 的问题（见 D1）。
- **数据**：作者 R 包 [PoEdata](https://github.com/ccolonescu/PoEdata) 的 `.rda` 文件（固定 commit）。
- **复现时间**：2026-12-03

## 处理结果（StatsPAI main，2026-12-05）

本报告的 9 条逐条处理完毕：6 条已修，1 条部分修复，2 条此前已修；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_ols.py`、`tests/test_book_dec05_systems.py`、`tests/test_book_dec05_stats.py`、`tests/test_book_dec05_count.py` 和 `tests/test_book_dec05_tsmisc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 已修 | `sp.tobit` 存下 (b, sigma) 的协方差，`vcov()`、`sp.test`、`sp.nlcom` 都能用。书中 nlcom 的 SE 7.548908，Stata 7.548904，差别来自 Stata 的数值导数 |
| C2 | 此前已修 | 已有 `base_value=`：`base_value=1` 给出 Stata `baseoutcome(1)` 的结果，docstring 写明 `base` 是位置 |
| C3 | 已修 | `sp.regress` 新增 `vce="cr0"`（以及 `vcov={"CR0": g}`），与 R `vcovCL(type="HC0", cadjust=FALSE)` 一致：0.107509702302938 等。docstring 也写了 `sp.feols(ssc=...)` 这条路径 |
| C4 | 已修 | `sp.sureg` 新增 `dfk=` 和 `small=`，`sureg, dfk` 与 R systemfit 默认逐位一致 |
| C5 | 已修 | `sp.regress(robust="hac")` 新增核函数、自动带宽（截距的 score 权重为 0，与 sandwich 相同）和预白化，与 R `vcovHAC`、`kernHAC`、`NeweyWest` 一致到 1e-9 |
| C6 | 已修 | 新增 `sp.gqtest`，也可用 `sp.estat(m, "gqtest", variables="x")`，4 种设定与 R `lmtest::gqtest` 一致：按 x 排序时 GQ 12.9510873533181，F(20, 19) |
| C7 | 已修 | 新增 `sp.dispersiontest`，olympics 数据上 z 5.489265022、离散度 13.5792352，与 R 一致；`trafo=1`、`2`、`1.5` 也一致 |
| C8 | 部分修复 | 此前已加 Holt–Winters。Zakoian TGARCH 现在是 `sp.garch(model="tgarch")`；APARCH-M 用 `model="aparch", in_mean="sd", presample="rugarch"`，ll −1476.2392097，rugarch −1476.239209779872。新增 `sp.phillips_ouliaris`，Pu 与 `urca::ca.po` 一致到 1e-10，Zalpha 与 `tseries::po.test` 一致（−104.9421241269352）。Pz 先对序列去趋势，`trend="c"` / `"ct"` 时与 urca 不同，这是有文档的口径差异。嵌套模型的 `anova()` 比较本轮没有做，仍可用 `sp.test` |
| C9 | 此前已修 | `MIGRATION.md` 已登记 IV 系数顺序的变化（Intercept、内生、外生） |
| D | 无需改动 | 记录备查 |

## 一览

| 编号 | 问题（一句话） | 严重程度 |
|---|---|---|
| C1 | `sp.tobit`（MLE）的结果没有协方差矩阵，`sp.nlcom` 拒绝计算边际效应的标准误 | 中 |
| C2 | `sp.mlogit(base=)` 是位置不是取值（已在 POE5 文件 C7 报告） | 中 |
| C3 | 聚类标准误没有 CR0（无小样本校正）选项 | 中 |
| C4 | `sp.sureg` 没有 `dfk` 选项 | 低 |
| C5 | 没有 sandwich 式 HAC（`vcovHAC` / `kernHAC` / 预白化 `NeweyWest`）；`sp.lrvar` 自动带宽给截距列加了权 | 低 |
| C6 | 没有 Goldfeld–Quandt 检验 | 低 |
| C7 | 没有 AER `dispersiontest()` 默认形式（`trafo=NULL`） | 低 |
| C8 | 缺少的函数：Phillips–Ouliaris、最小二乘 `HoltWinters`、Zakoian TGARCH / APARCH(-M)、嵌套模型 `anova()` | 低 |
| C9 | 1.48 起 IV 系数顺序改变，按位置取系数的脚本会悄悄错位 | 提示 |

## C1 `sp.tobit` 的结果没有协方差矩阵（中）

书 16.9 节算教育对工作小时的边际效应 `β_educ·Φ(x'β/σ)`。Stata 用 `nlcom` 给出估计值和 delta 法标准误；StatsPAI 的 `sp.nlcom` 拒绝计算，`vcov()` 也报错。

```python
import statspai as sp
tb = sp.tobit(mroz, y="hours", x=["educ", "exper", "age", "kidsl6"], ll=0)
sp.nlcom(tb, "_b[educ]*normal((_b[const]+_b[educ]*12.29+_b[exper]*10.63+_b[age]*42.54+_b[kidsl6])/_b[sigma])")
# MethodIncompatibility: ... this result carries only standard errors ...
tb.vcov()
# MethodIncompatibility: This result stores no covariance matrix consistent with its 6 standard errors
```

```stata
tobit hours educ exper age kidsl6, ll(0)
nlcom _b[educ]*normal((_b[_cons]+_b[educ]*12.29+_b[exper]*10.63+_b[age]*42.54+_b[kidsl6])/sqrt(_b[/var(e.hours)]))
* 26.60554 (se 7.548904)
```

- StatsPAI：点估计只能手算，得 26.605548（与 Stata、R 一致）；标准误无法得到。
- 系数、标准误本身与 Stata 一致（educ 73.290988，se 20.474593）。
- 推测原因：`regression/tobit.py` 只在 SCLS 分支的 `model_info` 里存了 `var_cov`，MLE 分支没有存。MLE 的信息矩阵已经算出来了（标准误由它而来），只是没有存下来。

## C2 `sp.mlogit(base=)` 是位置不是取值（中，已报告）

`sp.mlogit("psechoice ~ grades", data=nels, base=1)` 的基准组是第 2 类，不是 Stata `baseoutcome(1)` 的第 1 类，而且没有任何提示。必须写 `base=0`。输出的系数是 `[1.0]_cons -2.506421`、`[3.0]_cons 3.263454`；正确的（`base=0`，与 Stata 和 R `nnet::multinom` 一致）是 `[2.0]_cons 2.506421`、`[3.0]_cons 5.769876`。

这一条已在 [StatsPAI问题汇总-principles-of-econometrics-done.md](StatsPAI问题汇总-principles-of-econometrics-done.md) 的 C7 报告。那里写的修复（`base_value=`）在 `main` 的源码和 CHANGELOG 中都还没有出现，所以这里再记一次。

## C3 聚类标准误没有 CR0 选项（中）

R `plm` 的 `vcovHC(type="HC0", cluster="group")` 和 `sandwich::vcovCL(type="HC0")` 都不做小样本校正。`sp.regress` 的聚类选项只有 `cr1`/`cr2`/`cr3`/`crv1`/`crv2`/`crv3`；写 `vcov={"CRV0": "id"}` 会报错：

```
regress: unknown cluster-robust spelling 'CRV0' in vcov={'CRV0': 'id'}.
  -> recovery: Use one of ['cr1', 'cr2', 'cr3', 'crv1', 'crv2', 'crv3'] ...
```

书 15.2 节（`nls_panel`，混合 OLS 聚类到 `id`）的截距标准误：

- R：0.0844094；
- StatsPAI `cluster="id"`（CR1）：0.084563；
- Stata `vce(cluster id)`：0.084563。

只能手动乘 `sqrt((G-1)/G·(N-K)/(N-1))`。`sp.panel` 的 `ssc=` 有 `linearmodels`/`stata`/`fixest` 三种，也没有「不校正」这一档。建议在 `vcov=` 中加入 `CRV0`/`CR0`（`fixest` 的 `ssc(adj=FALSE, cluster.adj=FALSE)`）。

## C4 `sp.sureg` 没有 `dfk` 选项（低）

`systemfit(method="SUR")` 默认用 `sqrt((T-k_i)(T-k_j))` 去除残差交叉积，相当于 Stata 的 `sureg, dfk`。`sp.sureg` 只除以 `T`（相当于 Stata 默认的 `sureg`），没有选项可改。

Grunfeld GE 方程截距的标准误（书 15.5 节）：

| 来源 | 标准误 |
|---|---:|
| R `systemfit` | 29.3212 |
| `sureg, dfk` | 29.3212 |
| `sp.sureg` | 27.0328 |
| Stata `sureg` | 27.0328 |

系数相同。建议加 `dfk=True`（以及 Stata 的 `small`）。

## C5 没有 sandwich 式 HAC；`sp.lrvar` 自动带宽给截距加了权（低）

书 9.4 节用 `sandwich::vcovHAC`、`NeweyWest`（Bartlett 核、Newey–West 带宽、VAR(1) 预白化）和 `kernHAC`（QS 核、Andrews 带宽、预白化）。`sp.regress(robust="hac")` 只有 Stata `newey` 那一种（固定滞后，不预白化）。

在 `sp.lrvar` 上可以拼出与 R 完全一致的结果（见本书 `rpfit.sandwich_hac`，Stata 端用 Mata 写的 `rphac.ado` 核对，三种都一致），但有两点要注意：

- `sp.lrvar` 的自动带宽在估计 AR(1) 参数时把截距对应的得分列也算进去了，而 `sandwich` 给截距列的权重是 0。带宽因此不同，只能手算带宽后以数值传入。
- 还要手动乘 `n/(n-k)`。

建议给 `sp.regress` 加一个 `vcov="vcovHAC"`/`"kernHAC"`/`"NeweyWest"` 的 R 兼容入口，或在 `sp.lrvar` 中加一个参数，排除截距列参与带宽。

## C6 没有 Goldfeld–Quandt 检验（低）

第 8 章（`cps2`、`food`）和第 15 章（`gqtest(grun.pool, point=0.5, alternative="two.sided", order.by=firm)`）都要用。StatsPAI 没有 `gqtest`/`goldfeld_quandt`，`sp.estat` 也没有这一项，只能分两段回归手算方差比。手算结果与 R 一致：GQ = 0.1341673，双侧 p = 0.000143。建议加 `sp.estat(m, "gqtest", split=, order_by=, alternative=)`。

## C7 没有 AER `dispersiontest()` 的默认形式（低）

`AER::dispersiontest(glm_poisson)` 的默认形式（`trafo=NULL`）是 `z = sqrt(n)·mean(aux)/sd(aux)`，其中 `aux = ((y-μ)²-y)/μ`。奥运奖牌 Poisson 模型（书 16.8 节，N = 1254）上：

- R：z = 5.489265，离散度 13.579；
- StatsPAI：`sp.poisson` 的 summary 只报告 Cameron–Trivedi 回归形式（相当于 `trafo=2`）：4.0814，alpha 0.7299。

两者不是同一个检验。手算可以得到与 R 一致的结果。建议在 `sp.estat(poisson, "overdispersion", trafo=None|1|2)` 中给出这几种形式。

## C8 缺少的函数（低）

| 书中 R 代码 | 章 | StatsPAI |
|---|---|---|
| `tseries::po.test`（Phillips–Ouliaris 协整检验） | 12 | 无（Stata 也无） |
| `HoltWinters(y, beta=FALSE, gamma=FALSE)`（最小二乘的简单指数平滑） | 9 | 无；`sp.ets` 是 ML 的 ETS(A,N,N)，与 `forecast::ets` 一致 |
| `rugarch` 的 `fGARCH`/`TGARCH`（Zakoian 条件标准差 TGARCH）、`apARCH` 带 GARCH-in-mean | 14 | `sp.garch` 只有 GARCH、GJR、EGARCH |
| `anova(m_restricted, m_full)` | 7 | 无嵌套模型比较；用 `sp.test` 替代，结果相同 |

## C9 1.48 起 IV 系数顺序改变（提示）

`[Unreleased]` 中写明：`sp.iv` 的系数顺序改为「截距、内生、外生」，1.47 是「外生、内生、截距」。本书第 10、11 章的比对脚本原来按位置对齐 Stata，升级后会悄悄错位。现在已改为用 `rpfit.exog_first` 按名字重排。这不是错误，但按位置取系数的用户代码（如 `params.iloc[1]`）会静默得到另一个系数，建议在 MIGRATION.md 里重点提示。

## D. 不是 StatsPAI 的问题

- **D1 Stata `arch` 提前停止（第 14 章两项 ⚠️）**：ARCH(1)（无常数项）和 GARCH(1,1) 上，StatsPAI 的对数似然更高（−938.82199847、−736.02813464）。Stata 加 `ltolerance(1e-12) nrtolerance(1e-12)` 后得到 −938.821998474、−736.0281346433，估计值与 StatsPAI 相同。
- **D2 `lmtest::bgtest(fill=NA)`**：R 删去前几行后用未中心化的 R²（F 版本用未中心化的约束残差平方和）；Stata `estat bgodfrey, nomiss0` 与 StatsPAI `fill="drop"` 用中心化的。所以书中是 F = 38.695、χ² = 33.594，Stata 与 StatsPAI 都是 38.675、33.385。
- **D3 probit 标准误**：R `glm` 用期望信息，Stata 和 StatsPAI 用观测信息。transport 模型截距的标准误是 0.4007 对 0.3992；logit 两者相同。
- **D4 AIC/BIC**：R 把误差方差算作参数（K+1），Stata 和 StatsPAI 不算（K），所以书中的值大 2 和 `log(N)`。
- **D5 `pFtest` 与 `f_test_effects()`**：`plm::pFtest(within, pooled)` 拿书中的混合模型（含 `educ`、`black`）比较，F(713, 2858) = 15.1875；`PanelResults.f_test_effects()` 是 Stata 的「all u_i=0」检验，F(715, 2858) = 19.658。两者都与 Stata 一致，只是检验对象不同。
- **D6 Student-t GARCH**：自由度趋于无穷，`rugarch` 停在上界 100，Stata `arch, distribution(t)` 不收敛，因此不比对。
- **D7 书中代码的错误**：
  - 11 章的价格简化式写成了 `q ~ ...`（应为 `p`）；
  - 16 章有序 probit 的边际效应用了 `pnorm`，应为 `dnorm`；
  - 16 章 `AME` 把截距也乘了平均密度，那一项没有意义。
- **D8 MCMC**：书中条件 logit 和有序 probit 用 `MCMCpack`，结果是随机的，这里用 ML（`sp.clogit`、`sp.oprobit`）替代，与 Stata `clogit`、`oprobit` 一致。
