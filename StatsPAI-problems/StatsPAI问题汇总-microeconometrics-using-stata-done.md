# StatsPAI 问题汇总：Cameron & Trivedi《Microeconometrics Using Stata》（第 2 版）

本文件汇总用 StatsPAI 复现《Microeconometrics Using Stata》第 2 版（2022），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。

- **StatsPAI 版本**：发现于 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测（1.46.6 作对照）。
- **Stata 版本**：18 MP。
- **比对方法**：`tools/compare.py`，相对误差不超过 1e-4 记为一致。
- **随机数**：模拟数据、抽样子集、分组和蒙特卡洛的随机数由 `mus_data.py` 用固定种子生成，两边读同一份文件。
- **复现时间**：2026-11-29
- **代码与数据**：[stata-press.com/data/mus2](https://www.stata-press.com/data/mus2/mus2.zip)

## 1.47.0 复测结果

仍存在 37、已修 0、部分修复 1、撤销 5、未复测 0（共 43 项；D 节按行编号，行内原说法有误的子项单列为 D1b、D2b、D3b、D9b、D11b）。另有两处原文说法在条目内作了更正：A2 的“ρ 不限制在 [-1, 1]”（Stata 同样不限制）和 C1 的“没有 pearson / deviance 残差”（存在于 `data_info`）。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| A1 | `panel_fgls(panels="correlated")` 被静默忽略 | 仍存在 | `lnp` -0.349795（与异方差版相同），Stata -0.549412，无警告 |
| A2 | `panel_fgls` 的 AR(1) 结果与 `xtgls` 不同，命名相反 | 仍存在 | 异方差 + 公共 ρ：-0.307011 / Stata -0.281301；异方差 + 个体 ρ：-0.216050 / Stata -0.277265 |
| A4 | `truncreg` 因变量量级大时返回错误系数 | 仍存在 | `age` -7384.41，`converged=False`，llf -23589.24；Stata 28484.41，-23265.70 |
| A5 | `xttobit` 因变量量级大时发散 | 仍存在 | `converged=False`，`_cons` 1.25e11；只警告两项标准误不是有限值 |
| A3 | `ivprobit` 极大似然标准误错误 | 仍存在 | `ins:linc` 0.418895 / Stata 0.372692；robust 0.493403 / 0.385213 |
| A7 | `panel_logit(method="re")` 默认求积精度不够 | 仍存在 | 默认 12 节点：RE 最大差 3.9%（`child` 0.201134 / 0.193536），CRE 7.6%，无警告；30 节点 6e-4 |
| B3 | `sar_gmm` / `sem_gmm` / `sarar_gmm` 与 `spregress gs2sls` 不同，λ 标准误为 NaN | 仍存在 | SAR ρ 0.022354 / 0.037984；SARAR ρ 0.160 / 0.594，λ -0.019 / -0.394；λ se=nan |
| B1 | `cox().ph_test()` 忽略稳健方差 | 仍存在 | robust 与默认拟合都是 66.767；Stata robust 61.731 |
| B2 | `sar` / `sem` ML 标准误与 Stata 不同，无 `vce` | 仍存在 | ρ 0.100488 / 0.095841（+4.8%），λ 0.140490 / 0.144187（-2.6%） |
| B4 | Driscoll–Kraay 没有滞后阶数选项，混合 OLS 差 1.5% | 仍存在 | `lnp` se 0.259895 / `xtscc lag(3)` 0.263897；`lags=4` 被接受但不起作用 |
| C1 | `glm().residuals("pearson")` 静默返回响应残差 | 仍存在 | 与响应残差差 7e-15，与 Pearson 残差最大差 82.8 |
| C4 | `weakrobust` 控制变量有缺失时只有部分统计量 | 仍存在 | AR 照常给出；`clr_error`、`weak_iv_ci_error`："non-finite values in exog (299 row(s))" |
| C2 | 索引重复时 `logit(cluster=)` 报错 | 仍存在 | logit、probit、cloglog 报 "clusters length must match"；poisson、regress 正常 |
| A6 | `qreg` 只有常数项时崩溃 | 仍存在 | `IndexError: index 1 is out of bounds` |
| C3 | `fmm(family="poisson")` 对种子敏感 | 仍存在 | `seed=1` `ConvergenceFailure`；`seed=10101` llf -11502.686（警告最大值只有 1 个起点达到） |
| B12 | `panel(method="re")` 共线时报错 | 仍存在 | `ValueError: exog does not have full column rank` |
| B5 | `wild_cluster_bootstrap` 的 `ci_boot` 不是检验反演 | 仍存在 | `ci_boot` (-0.05335, -0.00338)；`boottest` (-0.07982, -0.01104)；`ci_inv` (-0.07989, -0.01133) |
| B11 | gamma GLM 的 AIC 口径不同 | 仍存在 | 57770.98 / Stata 57794 |
| B10 | `match(method="psm")` 默认 ATT，ATE 标准误需绕行 | 仍存在 | 默认 -47.367；ATE -48.935，se 10.074 / Stata 14.0806；nnmatch 绕行 14.0805 |
| B9 | `cox`、`finegray` 默认稳健标准误不带 N/(N-1) | 仍存在 | Cox `ui` 0.0608991 / `ssc="stata"` 0.0609082；finegray 0.0598602 / 0.0598692 |
| B6 | `mixed` 随机斜率 ML 略未到最大值 | 仍存在 | llf -38818.717804 / -38818.717727 |
| B7 | `nls` 病态问题停得略早 | 仍存在 | RSS 169854.54276 / 169854.54275；系数最多差 1.3e-4，标准误 2.9e-3 |
| B8 | `gmm` 单位权重、病态时标准误丢精度 | 仍存在 | 控制函数 GMM：标准误相对误差 5.8e-4（数值雅可比）、1.9e-4（解析）；分块权重时 2e-9 以内 |
| C5 | `jive` 摘要在 `robust="hc0"` 时写 iid | 仍存在 | "Std. errors: classical (iid)"；se 0.178303（nonrobust 0.175221） |
| C8 | `nlogit` 的 N 口径不同 | 仍存在 | 1182 / Stata 4728 |
| C6 | `zinb` 不支持 `C()`、`I()` | 仍存在 | `MethodIncompatibility`："takes column names only" |
| C7 | `mepoisson` 随机斜率只能 Laplace | 仍存在 | `nAGQ=7` 报 `MethodIncompatibility`；`cov_type="independent"` 不认 |
| D1 | 缺 `rreg`、`cnsreg`、非线性 stepwise、`mtest`、`opg` | 仍存在 | `TypeError` / "Unknown robust option: 'opg'" |
| D2 | 缺 `vce(unconditional)`、`truncreg` 后预测、`pr(k)`、`alternative()` | 仍存在 | `TypeError` / `MethodIncompatibility` |
| D3 | 缺若干面板命令与 `xtabond`、`gee` 选项 | 仍存在 | 无对应函数；`small=` 等 `TypeError` |
| D5 | 随机效应 / `mprobit` 无稳健方差 | 仍存在 | `robust=`、`vce=`、`cluster=` 均 `TypeError` |
| D6 | 缺若干离散与计数模型 | 仍存在 | 无对应函数 |
| D7 | 缺若干生存分析功能 | 仍存在 | `dist='gompertz'` `ValueError` 等 |
| D8 | 缺非参数 / 半参数命令 | 仍存在 | 无对应函数（有部分替代） |
| D9 | 缺 `ml`、`eregress`、`sem`/`gsem`；DK 的 `feols` 需 `pyfixest` | 仍存在 | `MissingDependencyError: pyfixest` |
| D10 | `aipw` 只能一组协变量；`g_computation` 无聚类 | 仍存在 | `ps_covariates=`、`cluster=` 均 `TypeError` |
| D11 | 其他接口缺口（`oaxaca`、`suest`、`sureg`、`igmm`、`fmm`） | 仍存在 | 见 D 节 |
| D4 | FE 常数项与 θ、σ_u、σ_e、ρ | 部分修复 | RE 的四个分量已有且等于 Stata；FE 仍无常数项和方差分量 |
| D1b | “缺 Hosmer–Lemeshow” | 撤销 | `sp.logit_gof(r, groups=10)` = 31.48064，等于 `estat gof, group(10)`（1.46.6 已有） |
| D2b | “缺 `eyex` / `dyex`” | 撤销 | `sp.avg_slopes(r, slope="eyex")` 等于 `margins, eyex()`（1.46.6 已有） |
| D3b | “缺 `xtdidregress`” | 撤销 | `sp.didregress(..., id=)` 与 `xtdidregress` 一致（1.46.6 已有） |
| D9b | “缺 `weakivtest` 临界值” | 撤销 | `sp.effective_f_test(..., y=)` 给出 TSLS、LIML、simplified 临界值（1.46.6 已有） |
| D11b | “多维聚类只有 G_min 修正” | 撤销 | `sp.twoway_cluster` 等于 `vcemway` 默认（1.46.6 已有） |

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_mus_*.py`（panel_fgls、panel_binary、spatial、ml_scale、optim、misc）和 `tests/test_book_problems_dec02.py`。带 ⚠️ 的会改变现有调用的数值，MIGRATION.md 有说明。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1、A2 | 已修 ⚠️ | `panel_fgls` 的 `panels` × `corr` 九种组合全部与 `xtgls` 一致。`panels="correlated"` 已实现；`corr="ar1"` / `"psar1"` 的含义对调成 Stata 的（原来是反的）。默认 `panels="heteroskedastic"` 不变 |
| A3 | 已修 ⚠️ | 数值 Hessian 的步长随每个参数的曲率取。`ivprobit` 的 `ins:linc` 标准误 0.372693（Stata 0.372692），robust 0.385214（0.385213）。共用这个 Hessian 的其他似然估计器在回归元尺度很差时标准误变动 1e-5 到 2e-3，系数不变 |
| A4 | 已修 ⚠️ | `truncreg` 在标准化后的尺度上拟合：`age` 28483.35（Stata 28484.41），llf -23265.704256。剩下的 4e-5 是 Stata 没有走到极大值（它自己收紧容差后报 "convergence not achieved"） |
| A5 | 已修 ⚠️ | `xttobit` 同上：`lcoins` -31.1024748、σ_u 371.3134、σ_e 715.1779、llf -130030.44985，与 Stata `intpoints(40)` 一致到 1e-10。这个数据上拟合约需 6 分钟（高负载机器上测得），所以没有放书上数据的测试 |
| A6 | 已修 | `sp.qreg("y ~ 1")` 可用 |
| A7 | 已修 ⚠️ | 随机效应 logit / probit 默认改为自适应求积 `intmethod="mvaghermite"`，`child` 0.193536 与 Stata 一致；`intmethod="ghermite"` 给旧结果。`model_info["quadrature_check"]` 相当于 `quadchk`。12 个自适应节点下的稳健标准误与 Stata 还有小差，原因未查清 |
| B1 | 已修 ⚠️ | `ph_test()` 用拟合自己的稳健方差：61.7308 |
| B2 | 加选项 | `sp.sar` / `sp.sem` 的 `vce="eim"\|"oim"`，默认不变 |
| B3 | 已修，部分 ⚠️ | `sem_gmm` / `sarar_gmm` 的 `method="kp"\|"gs2sls"`，`sar_gmm(sig2n_k=)`；λ 的标准误不再是 NaN。⚠️ 权重矩阵没有行标准化时 `sar_gmm` 的工具变量多了滞后的常数项，结果会变 |
| B4 | 已修 | `sp.panel(robust="driscoll-kraay", dk_lags=)`；`ssc="stata"` 时与 `xtscc` 一致到 4e-14（pooled、fe） |
| B6 | 已修 ⚠️ | 极大值在边界（相关系数为 1）上，现在走到边界：llf -38818.7177224，高于 Stata 的 -38818.7177244。系数与 Stata 仍差到 5.5e-5，是 Stata 没有走到极大值。边界解的 `variance_components_se` 为空 |
| B7 | 已修 ⚠️ | `nls` 的 Jacobian 步长和收尾判据：系数与解析 Jacobian 的解差 8.6e-9。与 Stata 差 4.6e-7 / 8.8e-6，是 Stata `nl` 自己的数值微分精度 |
| B8 | 已修 | `gmm` 的方差用 QR 求解：控制函数例子的标准误与 Stata 差 2e-10（原来 6e-4） |
| B12 | 已修 | `panel(method="re")` 遇到共线回归元时省略并记录，不再报错 |
| C1 | 已修 | `glm().residuals(type=)` 支持 response、pearson、deviance、anscombe、working；其他结果上 `residuals("pearson")` 明确拒绝 |
| C2 | 已修 | logit / probit / cloglog 在索引重复时的 `cluster=` 可用 |
| C3 | 已修 | `fmm` 的 Newton 步在缩放后的信息矩阵上判断正定：`seed=1` 得 -11502.686175，10 个起点全部到达 |
| C4 | 已修 | `weakrobust` 先统一删掉不完整的行（`n_dropped`），某一部分算不出时给警告 |
| C5 | 已修 | `jive` / `liml` 摘要里的方差标签与实际一致 |
| C6 | 已修 | `zip` / `zinb` 接受 `C()`、`I()` |
| B5、B9、B10、B11、C7、C8 | 不改，补文档 | 都是有意的口径差异。各自的 docstring 写明 Stata 的对应写法：`wild_cluster_ci_inv`、`small_sample=True` / `ssc="stata"`、`estimand="ATE"`、AIC 的离散参数、`cov_type="diagonal"` 与 Laplace、`nlogit` 的 N |
| D4 | 已修 | FE 的 `model_info["constant"]` 给出 `xtreg, fe` 的 `_cons`（估计、标准误、与斜率的协方差），`model_info` 另有 `sigma_u`、`sigma_e`、`rho`。常数项不进 `params`，因为组内估计量本身没有常数 |
| D11 | 部分 | `sureg` 有联合协方差，`nlcom` 可跨方程。`oaxaca` 组均值的标准误、`suest` 的子样本没有做 |
| D1–D3、D5–D10 | 部分修复 | 这一行范围很大，本轮做了一部分。新增 `sp.rreg`（系数和权重与 Stata `rreg` 一致到 1e-9，SE 差 4e-4 到 1e-3，docstring 已写明）、logit / probit / cloglog 的 `robust="opg"`、`sp.margins(vce="unconditional")`、truncreg 之后的 `predict` 与 margins、计数模型的 `pr(k)`、clogit 之后按备选项的 margins、`sp.clogit(alt=, case_vars=)`、`sp.xtpoisson`、`sp.hetprobit`、`sp.tnbreg` / `sp.tpoisson`、`sp.survreg` 的 Gompertz、逆高斯脆弱项和 PH 口径、`sp.lowess`、`sp.fracpoly`、`sp.mkspline`、`sp.mle`（对应 `mlexp`），均对 Stata 18。`xtpcse` 原来就有（`sp.xtpcse`）。`npregress` 不做，单回归元可用 `sp.lpoly`。还没有的是非线性 `stepwise`、`test, mtest()`、`xtregar`、`xthtaylor`、`xtheckman`、多层模型的稳健方差（D5）、`eprobit`、`gnbreg`、计数模型的 `estat gof`、`qcount`、`streg` 之后的 margins、Nelson–Aalen、`semipar`、`sls`、`orthpoly`、`eregress` 和 D10 的两项，不在本轮分工里 |
| D1b、D2b、D3b、D9b、D11b | 无需处理 | 已撤销 |

## 总体结果

| 章 | 内容 | ✅ | ⚠️ | ❌ | 🎲 |
|---|---|---:|---:|---:|---:|
| 3 | 线性回归基础 | 31 |  |  |  |
| 4 | 预测、边际效应、suest、Oaxaca、DiD | 36 |  |  |  |
| 5 | 模拟：偏误、内生性、测量误差 | 15 |  |  |  |
| 6 | FGLS、聚类、混合模型、SUR、抽样设计 | 38 | 2 |  |  |
| 7 | IV、GMM、弱工具变量、3SLS | 107 | 1 |  |  |
| 8 | 面板基础：FE、RE、Hausman | 63 |  | 1 |  |
| 9 | 动态面板、长面板 FGLS | 24 |  | 6 |  |
| 10 | probit/logit 与边际效应 | 16 |  |  |  |
| 11 | 检验、多重比较、功效 | 50 |  |  |  |
| 12 | bootstrap、wild cluster、刀切法 | 18 | 1 | 1 | 1 |
| 13 | Poisson、NLS、GMM、预测 | 36 |  | 2 |  |
| 14 | 有限混合、样条 | 34 | 1 | 1 |  |
| 15 | 分位数回归 | 37 |  | 1 |  |
| 17 | 二元结果、IV probit、分组数据 | 31 |  | 1 |  |
| 18 | mlogit、条件与嵌套 logit、有序 | 23 |  | 1 |  |
| 19 | Tobit、两部分、Heckman、流失修正 | 57 |  | 1 |  |
| 20 | 计数模型 | 29 | 2 | 2 |  |
| 21 | 生存分析 | 47 |  | 3 |  |
| 22 | 非线性面板 | 18 | 3 | 3 |  |
| 23 | 混合模型与内生性 | 16 | 2 | 2 |  |
| 24 | 处理效应 | 20 | 1 |  |  |
| 25 | 内生处理、断点回归 | 30 |  |  |  |
| 26 | 空间回归 | 11 |  | 5 |  |
| 27 | 半参数 | 7 |  |  |  |
| 28 | 预测与模型选择 | 70 |  |  |  |
| **合计** | | **864** | **13** | **30** | **1** |

未覆盖：第 1–2 章（Stata 基础与数据管理）、第 16 章（用 `ml`/Mata 自写似然）、第 29–30 章（贝叶斯 MCMC）。

## A. 数值错误（建议优先修）

### A1. `sp.panel_fgls(panels="correlated")` 被静默忽略 〔1.47.0：仍存在〕

结果与 `panels="heteroskedastic"` 逐位相同，截面相关完全没有进入估计，也没有任何警告。

```python
c = read_data("mus209cigar")
sp.panel_fgls(c, "lnc", ["lnp", "lny", "lnpmin", "year"], id="state", time="year",
              panels="correlated").params["lnp"]      # -0.349795
# Stata: xtgls lnc lnp lny lnpmin year, panels(correlated)  ->  -0.549412
```

原因：`panel/panel_fgls.py` 的 GLS 循环只用了每个个体自己的 `sigma2_i`，没有构造 Σ⊗Ω。

1.47.0 实测：叠加 AR(1) 时同样被忽略。`corr="psar1"`（公共 ρ）给 -0.307011，Stata `panels(correlated) corr(ar1)` 为 -0.329506；`corr="ar1"`（个体 ρ）给 -0.216050，Stata `panels(correlated) corr(psar1)` 为 -0.326068。

1.47.0 实测（另一个问题）：`panels=` 和 `corr=` 不校验取值。传 `panels="nonsense"` 按 `"heteroskedastic"` 估计，`corr="nonsense"` 按 `"independent"` 估计，都不报错。应当抛 `ValueError`。

### A2. `sp.panel_fgls` 的 AR(1) 结果与 `xtgls` 不同 〔1.47.0：仍存在〕

- 个体方差用未变换的 OLS 残差估计，Stata 用 Prais–Winsten 变换后的残差。异方差加公共 AR(1) 时，`lnp` 为 -0.307011，Stata 为 -0.281301。同方差时系数一致，但标准误偏大 5.7%。
- **命名与 Stata 相反**（文档字符串也是反的）：`corr="ar1"` 实际是 Stata 的 `psar1`（每个个体一个 ρ），`corr="psar1"` 是公共 ρ。
- 个体 ρ 不限制在 [-1, 1]。本例有 ρ = 1.0996，导致该个体的方差块为负。
- `model_info` 不报告 ρ。

1.47.0 实测：个体 ρ（`corr="ar1"`）时系数差距更大，同方差 -0.206683 / Stata -0.272168，异方差 -0.216050 / -0.277265。`model_info` 仍无 ρ，只有 `diagnostics["mean_rho"]`。

更正（ρ 的范围）：Stata 的 `e(rho)` 里同样是 1.099565，也不做限制；区别在处理方式。Stata 做 Prais–Winsten 变换时首期乘 sqrt(1-ρ²)，|ρ|>1 时为缺失，该行因此被丢掉；StatsPAI 则把整个精度矩阵除以负的 (1-ρ²)。按下面的步骤手工计算，能逐位复现 Stata 的四组结果（同方差 / 异方差 × 公共 / 个体 ρ）：用 OLS 残差估 ρ_i；做 Prais–Winsten 变换（首期缺失则丢弃）；对变换后数据做 OLS，用其残差估 σ_i²（同方差时合并）；再做加权最小二乘。

### A3. `sp.ivprobit`（极大似然）在回归元量级悬殊时标准误错误 〔1.47.0：仍存在〕

系数与 Stata 一致，标准误偏大最多 28%。

```python
d = read_data("mus217hrs"); d["linc"] = np.log(d.hhincome.where(d.hhincome > 0))
x = ["female","age","age2","educyear","married","hisp","white","chronic","adl","hstatusg"]
r = sp.ivprobit(d, "ins", x=x, endog="linc", instruments=["retire","sretire"])
r.std_errors["ins:linc"]     # 0.418895；Stata（默认 OIM）0.372692
# vce="robust": 0.493403；Stata 0.385213
# 把 age2 除以 1000 后：0.372677 / 0.385182，与 Stata 一致
```

原因：`regression/_optim_helpers.py` 的 `ml_scores_hessian` 用 `1e-5*max(1,|θ|)` 的步长在原始尺度上做中心差分。在标准化后的回归元上重算 Hessian，能复现 Stata 到 5e-6。

**同一个函数还被这些模块调用，建议一并检查**：heckprobit、selection/heckman ML、tobit、truncreg、intreg、zeroinflated、et_count、fracreg、gologit、nested_logit、xtintreg、panel_binary、survival/models、cmtest。

1.47.0 实测：四个数字（0.418895、0.493403、0.372677、0.385182）均与原值相同，步长代码未改。

### A4. `sp.truncreg` 在因变量量级大时不收敛，返回错误系数 〔1.47.0：仍存在〕

```python
m = read_data("mus219mepsambexp")       # ambexp 以美元计
t = sp.truncreg(m, y="ambexp", x=["age","female","educ","blhisp","totchr","ins"], ll=0)
t.params["age"], t.model_info["converged"]     # (-7384.4, False)；Stata: 28484.4
```

对数似然为 -23589，Stata 为 -23266。唯一的提示是「两项标准误不是有限值」，**没有不收敛警告**。`ambexp/1000` 时与 Stata 一致。

### A5. `sp.xttobit` 在因变量量级大时发散 〔1.47.0：仍存在〕

`mus218rhie` 的 `med`（美元），`ll=0`：系数量级为 1e9，`converged=False`，同样只警告标准误不是有限值。`med/1000` 时与 Stata 逐位一致。

1.47.0 实测：`lcoins` -2.14e9，`_cons` 1.25e11，llf -1.709e7（`med/1000` 时 -21350.74）。

A4、A5 的建议：内部先对 y 和 X 标准化；不收敛时应报错或至少发出明确警告，而不是返回系数。

### A6. `sp.qreg` 对只有常数项的公式崩溃 〔1.47.0：仍存在〕

`sp.qreg(data, "y ~ 1", quantile=0.25)` 抛 `IndexError`（`regression/quantile.py` 中 `main_coef = float(beta[1])`）。

### A7. `sp.panel_logit(method="re")` 默认求积精度不够 〔1.47.0：仍存在〕

默认 12 个非自适应 Gauss–Hermite 节点。`mus218rhie`（σ_u ≈ 1.85）上系数与 Stata 最多差 4%（CRE 设定 8%），没有任何警告。`n_quadrature=30` 时与 Stata 相差 6e-4。建议改用自适应求积（Stata 默认 `mvaghermite`），或在增加节点后结果明显变化时给出警告。

1.47.0 实测：默认设置下 RE 最大相对差 3.9%（`child`），CRE 7.6%（`avechild` -0.139649 / -0.151069），均无警告；`n_quadrature=30` 时分别为 6e-4 和 2e-4。

## B. 与 Stata 结果不一致或行为不同

| # | 位置 | 现象 | 章 |
|---|---|---|---|
| B1 〔1.47.0：仍存在〕 | `sp.cox(...).ph_test()` | 忽略拟合时的稳健方差：robust 与默认拟合给出同一统计量（66.77），Stata `estat phtest` 在 `vce(robust)` 下为 61.73 | 21 |
| B2 〔1.47.0：仍存在〕 | `sp.sar` / `sp.sem`（ML） | 系数与 `spregress, ml` 一致到 2e-7，标准误相差 3%–5%，且没有 `vce` 选项（哪一边是观测信息矩阵版本未独立核实） | 26 |
| B3 〔1.47.0：仍存在〕 | `sp.sar_gmm` / `sem_gmm` / `sarar_gmm` | W 未行标准化时不使用 W·1 作工具变量，而 `spregress gs2sls` 使用；用 `sp.iv` 加上该工具变量可复现 Stata。`sem_gmm`、`sarar_gmm` 的 λ 标准误为 NaN | 26 |
| B4 〔1.47.0：仍存在〕 | `sp.panel(robust="driscoll-kraay")` | 没有滞后阶数选项；同为默认 3 阶时，混合 OLS 标准误仍与 `xtscc` 差 1.5% | 9 |
| B5 〔1.47.0：仍存在〕 | `sp.wild_cluster_bootstrap` | `ci_boot` 是 percentile-t 区间，不是检验反演；反演要另调 `sp.wild_cluster_ci_inv`，端点与 `boottest` 最多差 3e-4 | 12 |
| B6 〔1.47.0：仍存在〕 | `sp.mixed` | 随机斜率模型的 ML 停在离最大值很近处（-38818.717804 对 -38818.717726） | 6 |
| B7 〔1.47.0：仍存在〕 | `sp.nls` | 病态问题上停得略早（残差平方和 169854.54276 对 169854.54275） | 20 |
| B8 〔1.47.0：仍存在〕 | `sp.gmm(method="onestep")` | 单位权重、恰好识别且病态时，用 D'WD 形式的三明治方差丢失 3–4 位精度 | 13 |
| B9 〔1.47.0：仍存在〕 | `sp.cox`、`sp.finegray` | 默认稳健标准误不带 Stata 的 N/(N-1)，需 `ssc="stata"`、`small_sample=True` | 21 |
| B10 〔1.47.0：仍存在〕 | `sp.match(method="psm")` | 默认估计 ATT；ATE 的点估计与 `teffects psmatch` 一致，但标准误要用 `method="nnmatch"` 对倾向得分匹配才能复现 | 24 |
| B11 〔1.47.0：仍存在〕 | `sp.glm(family="gamma")` | AIC 按估计的离散参数计算（57771），Stata 按离散参数 1 计算（57794） | 23 |
| B12 〔1.47.0：仍存在〕 | `sp.panel(method="re")` | 回归元共线时报秩错误，Stata 会删掉该变量继续 | 6 |

1.47.0 实测（B 节各项数值见上方复测表，以下只列与表格正文不同或需要补充之处）：

- 1.47.0 实测（B2）：差距实际为 0.07%–4.8%，并非都在 3%–5%。`sar`：`ln_population` -0.6%、`poverty` +1.3%、`_cons` -0.07%、ρ +4.8%；`sem`：-1.4%、-0.2%、-0.8%、λ -2.6%。
- 1.47.0 实测（B3）：“`sp.iv` 加上 W·1 可复现 Stata”只对 `sar_gmm` 核实过（逐位一致）；`sem_gmm`（λ 0.107314 / 0.114646）和 `sarar_gmm` 的系数差异没有用 `sp.iv` 复现。
- 1.47.0 实测（B4）：`sp.panel` 的 `lags=` 只用于动态面板 GMM，配 Driscoll–Kraay 时传 0 或 4 结果完全一样，也不报错。FE 的标准误与 `xtscc, fe lag(3)` 接近（`lnp` 0.155318 / 0.155294）。
- 1.47.0 实测（B8）：触发例子是 13.4 节的控制函数 GMM（15 个矩、15 个参数，`W` 默认单位阵）；同节的 5 参数 Poisson GMM 不触发（相对误差 5e-9）。对照值为同一参数处的 G⁻¹SG⁻ᵀ，它与 Stata 相差 3e-10。

## C. 报错、静默行为与易用性

| # | 内容 | 章 |
|---|---|---|
| C1 〔1.47.0：仍存在〕 | `sp.glm(...).residuals("pearson")` 静默返回响应残差（第一个参数是 `as_series`），没有 pearson / deviance / anscombe 残差 | 13 |
| C2 〔1.47.0：仍存在〕 | 数据索引有重复值时（例如 `DataFrame.loc` 复制行之后），`sp.logit(cluster="id")` 报 `clusters length must match` | 21 |
| C3 〔1.47.0：仍存在〕 | `sp.fmm(family="poisson")` 对随机种子敏感：`seed=1` 抛 `ConvergenceFailure`，`seed=10101` 正常 | 20 |
| C4 〔1.47.0：仍存在〕 | `sp.weakrobust` 在控制变量有缺失时，CLR 和置信集部分报错，AR 部分却按列表删除处理 | 7 |
| C5 〔1.47.0：仍存在〕 | `sp.jive` 的摘要在 `robust="hc0"` 时仍写 "classical (iid)"（数值是稳健的） | 7 |
| C6 〔1.47.0：仍存在〕 | `sp.zinb` 只接受列名，不支持 `C()`、`I()` | 20 |
| C7 〔1.47.0：仍存在〕 | `sp.mepoisson` 带随机斜率时只能用 Laplace；独立协方差的写法是 `cov_type="diagonal"` | 23 |
| C8 〔1.47.0：仍存在〕 | `sp.nlogit` 的 N 是选择次数，Stata `nlogit` 是行数 | 18 |

- 1.47.0 实测（C1，更正）：Pearson 和 deviance 残差其实有，在 `r.data_info["pearson_residuals"]`、`r.data_info["deviance_residuals"]`（数值正确，1.46.6 也有）；缺的只是 anscombe。`residuals("pearson")` 静默返回响应残差的问题不变。
- 1.47.0 实测（C4）：发生在默认的 `test_vcov=None` 路径；`test_vcov="robust"` 时全部按列表删除处理。错误只写进结果字典（`clr_error`、`weak_iv_ci_error`）。

## D. 缺少的功能

| 编号 | 类别 | 缺少 |
|---|---|---|
| D1 〔1.47.0：仍存在〕（Hosmer–Lemeshow 一项为 D1b：撤销） | 回归与检验 | `rreg`、`cnsreg`、`stepwise`（非线性模型）、`test, mtest()`、Hosmer–Lemeshow、`opg` 方差 |
| D2 〔1.47.0：仍存在〕（`eyex` / `dyex` 为 D2b：撤销） | 边际效应 | `eyex` / `dyex`、`vce(unconditional)`、`truncreg` 后的 `predict()`、`predict(pr(k))`、`alternative()` |
| D3 〔1.47.0：仍存在〕（`xtdidregress` 为 D3b：撤销） | 面板 | `xtpcse`、`xtregar`、`xthtaylor`、`xtpoisson, re`（gamma）、`xtdidregress`、`xtheckman`；`sp.xtabond` 没有 `small`、`gmmstyle/ivstyle`、AR(3) 检验和差分 GMM 的常数项；`sp.gee` 没有 AR(2) |
| D4 〔1.47.0：部分修复〕 | 固定效应 / 随机效应输出 | `sp.panel(method="fe")` 不报告常数项；没有 θ、σ_u、σ_e、ρ |
| D5 〔1.47.0：仍存在〕 | 随机效应模型的稳健方差 | `sp.meologit`、`sp.meglm`、`sp.mixed`、`sp.mprobit` |
| D6 〔1.47.0：仍存在〕 | 离散与计数 | `hetprobit`、`eprobit`、`cmclogit`、`gnbreg`、`tnbreg` / `tpoisson`、`estat gof`、`qcount`、`mprobit` 的稳健方差 |
| D7 〔1.47.0：仍存在〕 | 生存分析 | Gompertz、逆高斯脆弱项、PH 形式的 `streg`、`streg` 后的 `margins`、Nelson–Aalen |
| D8 〔1.47.0：仍存在〕 | 非参数 / 半参数 | `npregress`、`semipar`、`sls`、`fp`、`mkspline`、`orthpoly`、`lowess` |
| D9 〔1.47.0：仍存在〕（`weakivtest` 临界值为 D9b：撤销） | 其他 | `mlexp` / `ml`（用户似然）、`eregress`、`sem` / `gsem`（`sp.sem` 是空间误差模型）、`weakivtest` 临界值、Driscoll–Kraay 的 `sp.feols` 需要另装 `pyfixest` |
| D10 〔1.47.0：仍存在〕 | `sp.aipw` | 结果方程与处理方程只能用同一组协变量；`sp.g_computation` 没有聚类选项 |
| D11 〔1.47.0：仍存在〕（多维聚类一项为 D11b：撤销） | 其他接口 | `sp.oaxaca` 不报告组均值的标准误；`sp.suest` 不能按方程取子样本；`sp.sureg` 没有联合协方差矩阵；`sp.regress` 多维聚类只有 G_min 修正；`sp.ivregress` 没有 `igmm`（用 `sp.gmm` 实现）；`sp.fmm` 没有 `lcbase()` 和 `margins` |

各行实测：

- 1.47.0 实测（D1）：`sp.robreg` 有 M / S / MM 估计，但没有 `rreg` 的算法（`method="rreg"` 报错）；`sp.regress(constraints=)`、`sp.stepwise(family=)`、`sp.test(mtest=)` 均 `TypeError`（多重检验可逐个 `sp.test` 后用 `sp.adjust_pvalues`）；`probit` / `logit` / `poisson` / `nls` 不接受 `opg`。
- 1.47.0 实测（D1b，撤销）：`sp.logit_gof(r, groups=10)` 为 31.480639（df 8），Stata `estat gof, group(10)` 为 31.480639。
- 1.47.0 实测（D2）：`margins(vce=)`、`margins(alternative=)` `TypeError`；注意 `margins(vcov="unconditional")` 不报错（`vcov` 是布尔参数），结果与默认相同。`truncreg` 后 `sp.margins` 拒绝（默认和 `predict=` 都是），结果对象的 `.predict(data)` 报 `Prediction data missing column(s): ['ln_sigma']`。`poisson` / `nbreg` 后 `predict="pr(2)"` 拒绝；`clogit` 后 `margins` 整个不支持。
- 1.47.0 实测（D2b，撤销）：`sp.avg_slopes(r, variables=["hhincome"], slope="eyex")` 为 0.053167（se 0.016673），Stata `margins, eyex(hhincome)` 为 0.0531669（0.0166728）；均值处用 `sp.slopes(r, newdata=均值行, slope="eyex")`，0.065395（0.021614），与 `atmeans` 一致。`eydx`、`dyex` 也可选。
- 1.47.0 实测（D3）：五个命令仍无对应函数；`xtabond(small=/gmmstyle=/ivstyle=/artests=)` `TypeError`，只有 `ar1_z`、`ar2_z`，差分 GMM 的 `constant=True` 抛 `NotImplementedError`；`gee(corstr="ar2")` 不认，`"ar-m"` 只是 AR(1)（`exp` 0.025596，Stata `corr(ar 2)` 为 0.064105）。
- 1.47.0 实测（D3b，撤销）：`sp.didregress(..., id="state")` 即 `xtdidregress`；香烟数据上构造的处理变量，ATT 0.096247（se 0.080060），与 Stata 一致。
- 1.47.0 实测（D4）：RE 的 `model_info` 现有 `sigma_u` 0.1000185、`sigma_e` 0.1143028、`rho` 0.433646、`theta` 0.795750，与 `xtreg, re theta` 一致（1.46.6 为空）。FE 仍只有三个斜率（Stata `_cons` 8.461569），`model_info` 无 σ_u、σ_e、ρ；`constant=True` 只用于 `method="fd"`。
- 1.47.0 实测（D5）：四个函数的 `robust=`、`vce=`、`cluster=` 均 `TypeError`。
- 1.47.0 实测（D6）：无对应函数。`cmclogit` 可用 `sp.clogit` 加交互项代替（第 18 章即如此）；二元模型的 `estat gof` 有 `sp.logit_gof`，计数模型没有（`sp.estat(r, "gof")` 报 `Unknown estat test`）。
- 1.47.0 实测（D7）：`survreg(dist="gompertz")` `ValueError`；`frailty="invgaussian"` 报只支持 `gamma`；无 PH 参数化；`survreg` 后 `sp.margins` 拒绝（`log(sigma)`）；无 Nelson–Aalen（Stata 第 10 期累积风险 0.448437；`sp.cox("spell ~ 1", ...)` 也报 `ValueError: zero-size array`，不能借基线风险得到）。
- 1.47.0 实测（D8）：七个命令都没有。部分替代：单回归元用 `sp.lpoly`，可加模型用 `sp.gam`，部分线性模型可用级数估计 `sp.series`，公式里可写 `bs()`。另外 `statspai.nonparametric` 的模块说明列了 `npregress`，实际没有这个函数。
- 1.47.0 实测（D9）：前几项仍无。`sp.feols(vcov="DK", vcov_kwargs={...})` 抛 `MissingDependencyError: pyfixest`（报错文字说是高维固定效应需要它，即使公式里没有固定效应）。
- 1.47.0 实测（D9b，撤销）：`sp.effective_f_test(data, "hi_empunion", ["ssiratio","multlc"], exog=x2, y="ldrugexp")` 给出 TSLS 5.3463 / 4.2801 / 3.6757 / 3.4586，LIML 19.6179 / 12.3642 / 8.3082 / 6.8022，与 `weakivtest` 一致（30% 档因 Stata 取 x=3.33 略有差别）。不传 `y=` 时只有 simplified 临界值。
- 1.47.0 实测（D10）：`aipw(ps_covariates=)`、`g_computation(cluster=)` 均 `TypeError`。`aipw(propensity=列名)` 可传入另行估计的倾向得分，但把它当作已知。
- 1.47.0 实测（D11）：`oaxaca` 的 `group_stats` 有 `mean_a` / `mean_b`，没有它们的标准误；`suest(subset=)` `TypeError`；`SURResult` 在 1.47.0 新增了 `params` / `std_errors`，仍没有联合协方差矩阵；`sp.iv(method="igmm")` 不认；`fmm(lcbase=)` `TypeError`，`fmm` 后 `sp.margins` 拒绝。
- 1.47.0 实测（D11b，撤销）：`sp.regress` 本身确实用 G_min，但其文档字符串已指明 `sp.twoway_cluster(result, data, a, b)` 按各项自己的 G/(G-1)；实测 `lnhhexp` 0.031295、`illness` 0.066174，与 `vcemway` 默认一致。

## E. Stata 一侧或数据本身的问题（与 StatsPAI 无关）

- **Stata `fmm` 默认初值停在局部最优**，而 `sp.fmm` 找到更高的似然（Stata 用随机初值也能达到同一值）：
  - 第 14 章 `lcprob(female)`：-4014.12 对 -3973.46；
  - 第 20 章泊松混合：-12100.19 对 -11502.69；
  - 第 23 章 logit 混合：该模型几乎不可识别，Stata 默认 -1991.8，随机初值 -1882.9，`sp.fmm` -1876.7。
- 第 15 章水平值中位数回归有多个最优解（两组系数的目标函数值相同）。
- 第 20 章 `zinb` 的膨胀方程弱识别（`actlim` 系数 -4.2，标准误 19）。
- `rego`、`heckmancopula`、`ivqte`、`condivreg`、`rivtest` 不在 SSC，`countfit` 安装失败，相应例子未比对。
