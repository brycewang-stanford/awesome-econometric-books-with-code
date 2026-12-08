# StatsPAI 问题汇总 — Bivand, Pebesma & Gómez-Rubio《Applied Spatial Data Analysis with R》（第 2 版）

- 原书：<https://asdar-book.org/>（代码用 spdep、spatialreg、sphet、DCluster、splancs、spatstat）。
- 本仓库：[`books/bivand-applied-spatial-data-r`](../books/bivand-applied-spatial-data-r/)，比对第 4、7、9 章；第 8、10 章的数据（`meuse`、北卡 SIDS）不在原书的数据包里，没有移植。
- 测试版本：StatsPAI **1.47.0**，对照 Stata 18 MP；必要时用 R（spdep / spatialreg / sphet 当前版本）核对原书数值。2026-12-08 核对过 StatsPAI 仓库 main（`fc0722aeb`）的源码和 CHANGELOG `[Unreleased]`。
- 比对方法：邻接表 `NY_nb.gal` 由 Python 读入，权重矩阵以边列表写入缓存，Stata 读入同一个 W（Mata 稠密矩阵 / `spmatrix spfrommata, normalize(none)`）；随机数（模拟变量、常数风险下的 Poisson 抽样）也由 Python 生成后给 Stata 读入，所以两边的差别只来自统计量本身。
- 结果：**57 项中 50 项完全一致，3 项 ⚠️，2 项 ❌，2 项置换 p 值在蒙特卡洛误差内**，见 [`PARITY.md`](../books/bivand-applied-spatial-data-r/parity/PARITY.md)。
  两个 ❌ 一个是下表第 1 条，另一个是 GM 估计量不同（见末节，不是 StatsPAI 的问题）。

## 总览（按严重程度）

| # | 问题 | 类型 | 章 |
|:-:|---|---|:-:|
| 1 | `sp.glm` 有 `offset=` 时，零模型偏差（`Null deviance`）没有带 offset：用的是 `mean(y)`，R `glm` 和 Stata 都是“截距 + offset”的模型；由它算出的 pseudo R² 和零模型对数似然也跟着错 | 结果错误 ❌ | 9 |
| 2 | 空间 ML 模型（`sp.sar` / `sp.sem` / `sp.sdm` …）的 `diagnostics["Log-Likelihood"]` 被 `round(…, 4)` 截到小数点后 4 位，用它算的 LR 检验只剩 4–5 位有效数字 | 精度 ⚠️ | 9 |
| 3 | `sp.sem` / `sp.sar` / `sp.sdm` 默认报告解析信息矩阵（EIM）的标准误，`sp.sdem` 却报告观测信息矩阵（OIM）的；同一族模型约定不一，`sp.sdem` 也没有 `vce=` 选项 | 约定不一致 ⚠️ | 9 |
| 4 | `sp.moran` 只有随机化方差，没有正态假设下的方差（spdep `moran.test(randomisation=FALSE)`） | 缺选项 | 9 |
| 5 | `sp.moran_residuals` 只返回 `(I, 双侧 p)`：没有 E[I]、Var[I]，也没有 `alternative=`（spdep `lm.morantest` 默认单侧 “greater”） | 缺输出 | 9 |
| 6 | `sp.moran_local` 只有置换推断，没有 `localmoran` 的解析 E(Iᵢ)、Var(Iᵢ)、Z(Iᵢ) | 缺输出 | 9 |
| 7 | 没有 GeoDa `.gal` / `.gwt` 邻接文件读取器，也没有 `subset.nb`（按区域子集重编号邻接表） | 缺功能 | 9 |
| 8 | 没有空间相关图（`nblag` 求各阶邻居 + `sp.correlogram`） | 缺功能 | 9 |
| 9 | 没有经验贝叶斯率（`EBest`、`EBlocal`）、EB Moran（`EBImoran.mc`）、常数风险下的局部 Moran（`I_CR`）以及疾病制图函数（`probmap` 的 SMR 与 Poisson 概率图、`DCluster::empbaysmooth`） | 缺功能 | 4、9 |
| 10 | `spautolm` 的 CAR、SMA 模型和带精度权重的 SAR 都没有；`sp.sar` 把 `weights=` 当抽样权重拒绝，但 `spautolm(weights=POP8)` 是方差与 1/POP8 成比例的异方差模型，似然有定义 | 缺功能 | 9 |
| 11 | 没有空间滞后模型的 Breusch–Pagan 检验（`bptest.Sarlm`）、APLE（`aple`）、鞍点近似和精确 Moran 检验（`lm.morantest.sad` / `.exact`、`localmoran.sad` / `.exact`） | 缺功能 | 9 |

已在 `[Unreleased]` 修复、本书仍按 1.47.0 记录的：`sp.sem_gmm` 的 λ 没有标准误（1.47.0 是 NaN，CHANGELOG 记为已修）；`sp.sem_gmm(method="gs2sls")` 与 `sp.sar_gmm(sig2n_k=)` 两个与 Stata 对齐的可选约定（见末节）；`sp.sar` / `sp.sem` 的 `vce="eim" | "oim"`。

---

## 处理结果（StatsPAI main，2026-12-08）

本报告的 11 条逐条处理完毕：7 条已修，1 条部分修复，3 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_glm.py`、`tests/test_book_dec08_count.py` 和 `tests/test_book_dec08_spatial.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.glm`、`sp.poisson`、`sp.nbreg` 有 `offset=` / `exposure=` 时，零模型改为“截距 + offset”。书中数据零模型偏差 428.2547329016，与 R 一致（原来 544.1461）。Stata `poisson y x, exposure(expo)` 的 `e(ll_0)` −425.522502084、`nbreg`（NB2）−351.951296859 也一致。没有 offset 时不变 |
| 2 | 已修（StatsPAI 495cad4e2，未发布） | 空间 ML 模型的对数似然和 `sigma2` 改为全精度保存，SDM 的 Log-Likelihood −84.5727918720786，与 Stata `spregress, ml` 的 `e(ll)` 一致到 1e-10。SDM 各效应、`sac` 的 `lambda_hat` 和 GMM 的几个量也不再取整。`summary()` 显示不变 |
| 3 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.sdm`、`sp.sdem`、`sp.sac`、`sp.gns` 新增 `vce="eim"` / `"oim"`。`sdm(vce="oim")` 与 Stata `spregress, ml` 一致（rho 的 SE 0.162385074 对 0.162385070），`sdem(vce="eim")` 与 R `errorsarlm(Durbin=TRUE)` 一致（λ 的 SE 0.153334348），sac / gns 的 EIM 与 R `sacsarlm` 一致。默认值没有统一（sar / sem / sdm 用 EIM，sdem / sac / gns 用 OIM），是否统一留给负责人决定。负责人决定（2026-12-08）：默认值不统一，`sdem` / `sac` / `gns` 保持 `oim`（Stata `spregress` 口径），`sar` / `sem` / `sdm` 保持 `eim`，避免改变现有标准误；两种都可选 |
| 4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.moran` 新增 `assumption="normality"`，方差 0.00996520513865008，与 R `moran.test(randomisation=FALSE)` 一致到 1e-12。默认的随机化方差不变 |
| 5 | 已修（StatsPAI 495cad4e2，未发布） | `sp.moran_residuals` 新增 `alternative=` 和 `details=True`（返回 I、E[I]、Var[I]、z、p）。与 R `lm.morantest` 一致：E[I] −0.01212125545119891，Var[I] 0.00956160013453046，单侧 greater 的 p 0.0286040629097965。默认仍返回 `(I, 双侧 p)`；退化情形现在报 `NumericalInstability`，不再返回 `(I, nan)`。负责人决定（2026-12-08）：默认仍为双侧，R 的单侧用 `alternative="greater"`；`sp.moran` 有孤立单元时仍用全部 n，R `adjust.n` 口径只用于 `sp.spatial_correlogram` |
| 6 | 已修（StatsPAI 495cad4e2，未发布） | `sp.moran_local` 新增 `conditional=` 和 `alternative=`，输出增加 `E_Is`、`Var_Is`、`Z_Is`、`p_norm`。条件和无条件两种矩都与 R `localmoran` 一致到 1e-10（例如第 10 个单元 Z 1.938245098109186） |
| 7 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.read_gal`、`sp.read_gwt`，结构与 R `read.gal` / `read.gwt2nb` 一致；新增 `W.subset(keep)`，对应 `subset.nb` / `subset.listw`，子集上的 Moran I 0.364062331875922，与 R 一致到 1e-12 |
| 8 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `W.lag_order(k, cumulative=False)`（R `nblag` / `nblag_cumul`）和 `sp.spatial_correlogram`（R `sp.correlogram`），11 阶的 I 与方差与 R 一致到 1e-10，孤立单元按 R `adjust.n` 处理。Geary 的 `method="C"` 不支持 |
| 9 | 未做 | 新功能（经验贝叶斯率、EB Moran、I_CR、疾病制图），留待后续一轮 |
| 10 | 未做 | 新功能（`spautolm` 的 CAR、SMA 和精度权重 SAR），留待后续一轮。`sp.sar(weights=)` 仍按抽样权重拒绝 |
| 11 | 未做 | 新功能（`bptest.Sarlm`、APLE、鞍点与精确 Moran 检验），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## 1. `sp.glm` 的零模型偏差忽略了 offset（结果错误）

**原书 / Stata：** 第 9 章，NY8 白血病病例数的 Poisson GLM，offset 为 `log(POP8)`。

```stata
glm Cases PEXPOSURE PCTAGE65P PCTOWNHOME, family(poisson) offset(lnPOP8)   // deviance 353.3506
glm Cases, family(poisson) offset(lnPOP8)                                  // 零模型 deviance 428.2547
```

R：`glm(Cases ~ ... + offset(log(POP8)), family="poisson")` 的 `null.deviance` 也是 428.2547。

**StatsPAI：**

```python
m = sp.glm("Cases ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME", data=NY8, family="poisson", offset="lnPOP8")
m.diagnostics["Deviance"]        # 353.350555   ✅
m.diagnostics["Null deviance"]   # 544.146123   ❌（应为 428.254733）
```

**原因：** `src/statspai/regression/glm.py`（main 第 1224 行起）

```python
null_mu = np.full(n, np.average(y, weights=weights))
null_dev = family.deviance(y, null_mu, weights)
ll_null = family.log_likelihood(y, null_mu, weights, phi_likelihood)
```

零模型取常数均值，没有把 offset 放进去。有 offset（或 exposure）时，零模型应是“只有截距 + offset”的 GLM：对 Poisson / log 连接，截距有闭式解 `μ₀ᵢ = exp(offsetᵢ) · Σy / Σexp(offset)`；一般情形需要一次只含截距的 IRLS。`ll_null` 和 `1 − deviance / null_dev`（pseudo R²）同样受影响。

**建议：** 有 offset 时用截距 + offset 的拟合值作 `null_mu`；加一个 offset 的回归测试（本例：428.2547329016）。

## 2. 空间 ML 模型的对数似然被四舍五入到 4 位小数（精度）

`src/statspai/spatial/models/ml.py`（main 第 274 行）：

```python
"Log-Likelihood": round(float(log_lik), 4),
```

用它算的 LR 检验（第 9 章 `anova(nymix, nylag)`、`LR.Sarlm(nyerr, nymix)`）：

| LR | StatsPAI（由 `diagnostics` 计算） | Stata（`e(ll)`） |
|---|---|---|
| SDM vs SAR | 4.367600 | 4.367753 |
| SDM vs SEM | 6.693200 | 6.693294 |
| SEM(B) vs OLS | 5.243802 | 5.243766 |

相对误差 1e-5 到 4e-5，这次仍在 1e-4 的容差内，但 LR 统计量小、对数似然大时会更差。建议 `diagnostics` 里保存未舍入的值（显示时再格式化）。

## 3. 空间 ML 模型标准误的约定不一致

| 模型 | StatsPAI 1.47.0 | R spatialreg（原书） | Stata `spregress, ml` |
|---|---|---|---|
| `sp.sem`、`sp.sar`、`sp.sdm` | 解析信息矩阵（与 spatialreg 一致到 1e-6） | 解析 | OIM |
| `sp.sdem` | OIM（与 Stata 一致到 1e-7） | 解析（λ 的 s.e. 0.0875） | OIM（0.0922） |

本书在 Stata 一侧用 Mata 在 Stata 的估计值处重算解析信息矩阵，前三种模型完全一致；`sp.sdem` 直接与 Stata 的 OIM 一致。两种约定都对，但同一族模型应当一致，或者 `sp.sdem` / `sp.sdm` 也提供 `vce=`（`[Unreleased]` 只给 `sp.sar` / `sp.sem` 加了 `vce="eim" | "oim"`）。另：原书的 `spautolm` 对 λ 用数值 Hessian（0.01720，接近 Stata 的 OIM 0.01720），`errorsarlm` 和 `sp.sem` 用解析值 0.01621；docstring 可以写明这一点。

## 4–6. Moran 检验缺少的选项和输出

- `sp.moran`：只有 Cliff–Ord 随机化方差。原书 `moran.test(..., randomisation=FALSE)` 用正态假设方差 `(n²S1 − nS2 + 3S0²)/((n²−1)S0²) − E[I]²`。本书改用 `sp.moran_residuals(y − ȳ, W, X=1)` 绕过（结果与 Stata 一致），但这不是直观的用法。建议加 `randomisation=False`。
- `sp.moran_residuals`：只返回 `(I, p)`，p 为双侧。spdep 的 `lm.morantest` 返回 I、E[I]、Var[I]，默认单侧。本书的数值（I 和双侧 p）与 R、Stata 都一致到 1e-12，只是输出不够。
- `sp.moran_local`：本书的 Iᵢ（C 型权重下）与 Stata 一致到 1e-15，但没有 `localmoran` 的解析矩（`E.Ii`、`Var.Ii`、`Z.Ii`），只有置换 p 值。

## 7–11. 缺少的函数

本书用 NumPy 或 Mata 自己实现、并与 Stata 对过的部分，StatsPAI 可以考虑补上：

- `.gal` 读取器（本书 `asdarfit.read_gal`，约 10 行）和 `subset.nb`；
- 邻居阶数（`nblag`）和空间相关图（本书用最短路径求阶数，再逐阶调用 `sp.moran`，8 阶的 I 和方差与 Stata 一致到 1e-15）；
- Marshall 经验贝叶斯率与 EB Moran（Assunção–Reis 1999，本书的 a、b、I 与 Stata 一致到 1e-15）；
- 常数风险下的局部 Moran `I_CR` 及其参数自助 p 值；
- `probmap` 的 SMR 与 Poisson 概率图（第 4 章，本书用 SciPy）、`empbaysmooth`；
- `bptest.Sarlm`（本书用 n·R²，7.70094，与原书 7.7009 一致）；
- CAR / SMA / 带权重的 SAR（`spautolm`）、APLE、鞍点和精确 Moran 检验：本书未覆盖。

## 不是 StatsPAI 的问题

- **Stata 的 ML 标准误是 OIM。** `spregress, ml` 报告观测信息矩阵的标准误，与原书和 StatsPAI 的解析值差 1–6%（例如 SAR 的 PEXPOSURE：Stata 0.034184，StatsPAI / R 0.034433）。估计值一致到 1e-7。本书的 Stata 参照在 Stata 估计值处用 Mata 重算解析信息矩阵（Anselin 1988）后比较，Stata 自己的 OIM 标准误留在日志里。
- **GM 误差模型不是同一个估计量。** `sp.sem_gmm` 是 Kelejian–Prucha (1999) GM，与原书 `GMerrorsar` 一致（λ 0.193913，系数一致到 1e-6）；Stata `spregress, gs2sls errorlag()` 是 Drukker–Prucha–Raciborski (2013) 的 GS2SLS（λ 0.220040），R `sphet::spreg(model="error")` 又是 0.21623。❌ 来自估计量不同。`[Unreleased]` 的 `sp.sem_gmm(method="gs2sls")` 应能对上 Stata，本书用 1.47.0 没有测试。
- **`sp.sar_gmm` 的自由度。** 估计值完全一致；标准误大 √(n/(n−k)) = 1.009，因为 StatsPAI（和原书的 `stsls`）把 σ² 除以 n − k，Stata 除以 n。`[Unreleased]` 有 `sig2n_k=` 可选。
- **置换检验。** `moran.mc` 与 EB Moran 的置换 p 值两边各抽各的，差别在 3 个蒙特卡洛标准误内。
- **本仓库的工具。** 复用 `books/rey-geographic-data-science/stata/gds_setup.do` 时发现，它的 `gds_moran_resid` 在方差里用了 tr(MW(MW)′) = tr(MWW′)，Cliff–Ord 的公式是 tr(MWMW′)；本书的副本已改正（改正后 `lm.morantest` 的 p 值与 R 和 StatsPAI 一致到 1e-12）。Rey 那本书的 Stata 参照可能要复查，与 StatsPAI 无关。
