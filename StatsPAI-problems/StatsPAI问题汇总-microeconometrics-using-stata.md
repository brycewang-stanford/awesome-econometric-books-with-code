# StatsPAI 问题汇总：Cameron & Trivedi《Microeconometrics Using Stata》（第 2 版）

本文件汇总用 StatsPAI 复现《Microeconometrics Using Stata》第 2 版（2022），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。

- **StatsPAI 版本**：1.46.6（PyPI）。A1、A3、A4、A6 另在本地源码 1.47.0 上复现过，问题仍在；其余未在 1.47.0 上重测。
- **Stata 版本**：18 MP。
- **比对方法**：`tools/compare.py`，相对误差不超过 1e-4 记为一致。
- **随机数**：模拟数据、抽样子集、分组和蒙特卡洛的随机数由 `mus_data.py` 用固定种子生成，两边读同一份文件。
- **复现时间**：2026-11-29
- **代码与数据**：[stata-press.com/data/mus2](https://www.stata-press.com/data/mus2/mus2.zip)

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

### A1. `sp.panel_fgls(panels="correlated")` 被静默忽略

结果与 `panels="heteroskedastic"` 逐位相同，截面相关完全没有进入估计，也没有任何警告。

```python
c = read_data("mus209cigar")
sp.panel_fgls(c, "lnc", ["lnp", "lny", "lnpmin", "year"], id="state", time="year",
              panels="correlated").params["lnp"]      # -0.349795
# Stata: xtgls lnc lnp lny lnpmin year, panels(correlated)  ->  -0.549412
```

原因：`panel/panel_fgls.py` 的 GLS 循环只用了每个个体自己的 `sigma2_i`，没有构造 Σ⊗Ω。

### A2. `sp.panel_fgls` 的 AR(1) 结果与 `xtgls` 不同

- 个体方差用未变换的 OLS 残差估计，Stata 用 Prais–Winsten 变换后的残差。异方差加公共 AR(1) 时，`lnp` 为 -0.307011，Stata 为 -0.281301。同方差时系数一致，但标准误偏大 5.7%。
- **命名与 Stata 相反**（文档字符串也是反的）：`corr="ar1"` 实际是 Stata 的 `psar1`（每个个体一个 ρ），`corr="psar1"` 是公共 ρ。
- 个体 ρ 不限制在 [-1, 1]。本例有 ρ = 1.0996，导致该个体的方差块为负。
- `model_info` 不报告 ρ。

### A3. `sp.ivprobit`（极大似然）在回归元量级悬殊时标准误错误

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

### A4. `sp.truncreg` 在因变量量级大时不收敛，返回错误系数

```python
m = read_data("mus219mepsambexp")       # ambexp 以美元计
t = sp.truncreg(m, y="ambexp", x=["age","female","educ","blhisp","totchr","ins"], ll=0)
t.params["age"], t.model_info["converged"]     # (-7384.4, False)；Stata: 28484.4
```

对数似然为 -23589，Stata 为 -23266。唯一的提示是「两项标准误不是有限值」，**没有不收敛警告**。`ambexp/1000` 时与 Stata 一致。

### A5. `sp.xttobit` 在因变量量级大时发散

`mus218rhie` 的 `med`（美元），`ll=0`：系数量级为 1e9，`converged=False`，同样只警告标准误不是有限值。`med/1000` 时与 Stata 逐位一致。

A4、A5 的建议：内部先对 y 和 X 标准化；不收敛时应报错或至少发出明确警告，而不是返回系数。

### A6. `sp.qreg` 对只有常数项的公式崩溃

`sp.qreg(data, "y ~ 1", quantile=0.25)` 抛 `IndexError`（`regression/quantile.py` 中 `main_coef = float(beta[1])`）。

### A7. `sp.panel_logit(method="re")` 默认求积精度不够

默认 12 个非自适应 Gauss–Hermite 节点。`mus218rhie`（σ_u ≈ 1.85）上系数与 Stata 最多差 4%（CRE 设定 8%），没有任何警告。`n_quadrature=30` 时与 Stata 相差 6e-4。建议改用自适应求积（Stata 默认 `mvaghermite`），或在增加节点后结果明显变化时给出警告。

## B. 与 Stata 结果不一致或行为不同

| # | 位置 | 现象 | 章 |
|---|---|---|---|
| B1 | `sp.cox(...).ph_test()` | 忽略拟合时的稳健方差：robust 与默认拟合给出同一统计量（66.77），Stata `estat phtest` 在 `vce(robust)` 下为 61.73 | 21 |
| B2 | `sp.sar` / `sp.sem`（ML） | 系数与 `spregress, ml` 一致到 2e-7，标准误相差 3%–5%，且没有 `vce` 选项（哪一边是观测信息矩阵版本未独立核实） | 26 |
| B3 | `sp.sar_gmm` / `sem_gmm` / `sarar_gmm` | W 未行标准化时不使用 W·1 作工具变量，而 `spregress gs2sls` 使用；用 `sp.iv` 加上该工具变量可复现 Stata。`sem_gmm`、`sarar_gmm` 的 λ 标准误为 NaN | 26 |
| B4 | `sp.panel(robust="driscoll-kraay")` | 没有滞后阶数选项；同为默认 3 阶时，混合 OLS 标准误仍与 `xtscc` 差 1.5% | 9 |
| B5 | `sp.wild_cluster_bootstrap` | `ci_boot` 是 percentile-t 区间，不是检验反演；反演要另调 `sp.wild_cluster_ci_inv`，端点与 `boottest` 最多差 3e-4 | 12 |
| B6 | `sp.mixed` | 随机斜率模型的 ML 停在离最大值很近处（-38818.717804 对 -38818.717726） | 6 |
| B7 | `sp.nls` | 病态问题上停得略早（残差平方和 169854.54276 对 169854.54275） | 20 |
| B8 | `sp.gmm(method="onestep")` | 单位权重、恰好识别且病态时，用 D'WD 形式的三明治方差丢失 3–4 位精度 | 13 |
| B9 | `sp.cox`、`sp.finegray` | 默认稳健标准误不带 Stata 的 N/(N-1)，需 `ssc="stata"`、`small_sample=True` | 21 |
| B10 | `sp.match(method="psm")` | 默认估计 ATT；ATE 的点估计与 `teffects psmatch` 一致，但标准误要用 `method="nnmatch"` 对倾向得分匹配才能复现 | 24 |
| B11 | `sp.glm(family="gamma")` | AIC 按估计的离散参数计算（57771），Stata 按离散参数 1 计算（57794） | 23 |
| B12 | `sp.panel(method="re")` | 回归元共线时报秩错误，Stata 会删掉该变量继续 | 6 |

## C. 报错、静默行为与易用性

| # | 内容 | 章 |
|---|---|---|
| C1 | `sp.glm(...).residuals("pearson")` 静默返回响应残差（第一个参数是 `as_series`），没有 pearson / deviance / anscombe 残差 | 13 |
| C2 | 数据索引有重复值时（例如 `DataFrame.loc` 复制行之后），`sp.logit(cluster="id")` 报 `clusters length must match` | 21 |
| C3 | `sp.fmm(family="poisson")` 对随机种子敏感：`seed=1` 抛 `ConvergenceFailure`，`seed=10101` 正常 | 20 |
| C4 | `sp.weakrobust` 在控制变量有缺失时，CLR 和置信集部分报错，AR 部分却按列表删除处理 | 7 |
| C5 | `sp.jive` 的摘要在 `robust="hc0"` 时仍写 "classical (iid)"（数值是稳健的） | 7 |
| C6 | `sp.zinb` 只接受列名，不支持 `C()`、`I()` | 20 |
| C7 | `sp.mepoisson` 带随机斜率时只能用 Laplace；独立协方差的写法是 `cov_type="diagonal"` | 23 |
| C8 | `sp.nlogit` 的 N 是选择次数，Stata `nlogit` 是行数 | 18 |

## D. 缺少的功能

| 类别 | 缺少 |
|---|---|
| 回归与检验 | `rreg`、`cnsreg`、`stepwise`（非线性模型）、`test, mtest()`、Hosmer–Lemeshow、`opg` 方差 |
| 边际效应 | `eyex` / `dyex`、`vce(unconditional)`、`truncreg` 后的 `predict()`、`predict(pr(k))`、`alternative()` |
| 面板 | `xtpcse`、`xtregar`、`xthtaylor`、`xtpoisson, re`（gamma）、`xtdidregress`、`xtheckman`；`sp.xtabond` 没有 `small`、`gmmstyle/ivstyle`、AR(3) 检验和差分 GMM 的常数项；`sp.gee` 没有 AR(2) |
| 固定效应 / 随机效应输出 | `sp.panel(method="fe")` 不报告常数项；没有 θ、σ_u、σ_e、ρ |
| 随机效应模型的稳健方差 | `sp.meologit`、`sp.meglm`、`sp.mixed`、`sp.mprobit` |
| 离散与计数 | `hetprobit`、`eprobit`、`cmclogit`、`gnbreg`、`tnbreg` / `tpoisson`、`estat gof`、`qcount`、`mprobit` 的稳健方差 |
| 生存分析 | Gompertz、逆高斯脆弱项、PH 形式的 `streg`、`streg` 后的 `margins`、Nelson–Aalen |
| 非参数 / 半参数 | `npregress`、`semipar`、`sls`、`fp`、`mkspline`、`orthpoly`、`lowess` |
| 其他 | `mlexp` / `ml`（用户似然）、`eregress`、`sem` / `gsem`（`sp.sem` 是空间误差模型）、`weakivtest` 临界值、Driscoll–Kraay 的 `sp.feols` 需要另装 `pyfixest` |
| `sp.aipw` | 结果方程与处理方程只能用同一组协变量；`sp.g_computation` 没有聚类选项 |
| 其他接口 | `sp.oaxaca` 不报告组均值的标准误；`sp.suest` 不能按方程取子样本；`sp.sureg` 没有联合协方差矩阵；`sp.regress` 多维聚类只有 G_min 修正；`sp.ivregress` 没有 `igmm`（用 `sp.gmm` 实现）；`sp.fmm` 没有 `lcbase()` 和 `margins` |

## E. Stata 一侧或数据本身的问题（与 StatsPAI 无关）

- **Stata `fmm` 默认初值停在局部最优**，而 `sp.fmm` 找到更高的似然（Stata 用随机初值也能达到同一值）：
  - 第 14 章 `lcprob(female)`：-4014.12 对 -3973.46；
  - 第 20 章泊松混合：-12100.19 对 -11502.69；
  - 第 23 章 logit 混合：该模型几乎不可识别，Stata 默认 -1991.8，随机初值 -1882.9，`sp.fmm` -1876.7。
- 第 15 章水平值中位数回归有多个最优解（两组系数的目标函数值相同）。
- 第 20 章 `zinb` 的膨胀方程弱识别（`actlim` 系数 -4.2，标准误 19）。
- `rego`、`heckmancopula`、`ivqte`、`condivreg`、`rivtest` 不在 SSC，`countfit` 安装失败，相应例子未比对。
