# StatsPAI 问题汇总 —— Rabe-Hesketh & Skrondal《Multilevel and Longitudinal Modeling Using Stata》第 4 版

书籍目录：[books/rabe-hesketh-skrondal-multilevel](../books/rabe-hesketh-skrondal-multilevel/)。
环境：StatsPAI 1.47.0（仓库 `.venv`），Stata 18 MP。发现问题前已查阅
`StatsPAI/CHANGELOG.md` 的 `[Unreleased]`，撰写时下列问题均未在其中出现。
数据来自 <https://www.stata-press.com/data/mlmus4/>（`rh_data.load(...)` 会下载并校验）。

一致性结果（`tools/compare.py`，2026-12-04，StatsPAI 1.47.0）：194 个结果中
171 个一致（≤ 1e-4），15 个接近（≤ 1e-2），8 个不同；逐项原因见
[`parity/PARITY.md`](../books/rabe-hesketh-skrondal-multilevel/parity/PARITY.md)。
8 个"不同"的来源：3 个是下面的 StatsPAI 数值问题（第 0 项 `clogit`，第 0b 项
`xtlogit` 与 `meologit`）；1 个是第 2 项的 p 值；2 个是 StatsPAI 的口径或功能缺失
（第 4 项的 `nobs`，第三节的 `mixed ..., vce(robust)`）；2 个不是 StatsPAI 的问题（第四节）。

**StatsPAI 主分支的更新（2026-12-04 核对 `CHANGELOG.md` 的 `[Unreleased]`，尚未发布到 PyPI）**：
第 2、7、10 项已修复，见各项标注；其余各项在 `[Unreleased]` 中仍未出现。

以下按严重程度排列。

---

## 处理结果（StatsPAI main，2026-12-05）

本报告的 27 条（第一、二节 13 条，第三节表格 14 行）逐条处理完毕：19 条已修，2 条部分修复，2 条不改（其中 1 条 2026-12-08 决定），3 条此前已修，1 条无需改动；第四节记为无需改动。第三节的行按表格顺序引用书中命令。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_multilevel.py`、`tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_count.py`、`tests/test_book_dec05_panel.py` 和 `tests/test_book_dec05_spatialfx.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 0 | 已修 | `sp.clogit` 对有多个“成功”的组改用精确的条件似然。month −0.38159、trt_month −0.09812（SE 0.047094 / 0.073623），N = 767，与 Stata 一致。全 1 或全 0 的组仍剔除，现在会告警并计数 |
| 0b | 无需改动 | 不是错误：`nAGQ` 对应 Stata 的 `intmethod(mcaghermite)`，报告比的是默认的 mvaghermite，极大值是达到了的，docstring 已写明。另外补上了 `meologit` 的 `variance_components_se`（方差 .77022，se .263633；Stata .770228，se .263618） |
| 1 | 已修 | `sp.gee` 新增可选的 `ssc="stata"`，乘以 G/(G−1)。wagepan 上 se(black) 0.048798273508，与 Stata `xtgee, corr(ar 1) vce(robust)` 一致。默认仍按 geepack，`vce` 的说明不再称默认是 Stata 的 |
| 2 | 此前已修 | `bp_lm_test()` 已给出减半的 `pvalue_one_sided` |
| 3 | 已修 | `sp.mixed` 检查停止点（牛顿减量和 Hessian 正定），不通过时用中心差分梯度从该点重启，仍不通过就发 `ConvergenceWarning`。`asian` 3×3 非结构协方差对数似然 −241.01653666706，Stata −241.016536667117 |
| 3b | 已修 | 只改文档。`sp.fepois(ssc={"k_adj": False})` 即 Stata `xtpoisson, fe` 的口径；`sp.feols` / `sp.fepois` 的 docstring 现在列出 `ssc=` 的各个键（`k_adj`、`k_fixef`、`G_adj`、`G_df`）和与 Stata 命令的对应关系 |
| 4 | 不改（2026-12-08 决定） | `sp.panel(method="be")` 已有 `model_info["n_rows"]` 和 `model_info["n_groups"]`。`nobs` 仍是组数，这是模块文档里的既定设计。是否改成 Stata `e(N)` 的口径，需要负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| 5 | 已修 | `sp.xtivreg(method="re")` 在平衡面板加年份虚拟变量时不再报错，组间步骤去掉与均值共线的列。b_w .606254483678219、sigma_u .859105906128857，与 Stata `xtivreg, re` 一致到 1e-9 |
| 6 | 已修 | 只有截距的公式 fe 和 re 都能跑。re 的 `_cons` 1.22156913643741（se .309749131302217）；fe 的常数放在 `model_info["constant"]`，1.13745701621622，均与 Stata 一致 |
| 7 | 此前已修 | `sp.panel(cluster=...)` 在时间列同时作回归元时已能拟合 |
| 8 | 已修 | `MEGLMResult` 新增 `std_errors` 和 `vcov()`，`sp.lincom` 可用。`lincom x + tx` 为 1.21865（se .200544），Stata 1.218658（se .2005419），差别来自两边的停止点 |
| 9 | 已修 | `sp.lrtest` 接受 OLS 对 `sp.mixed` 的比较。ML 下 chi2 46.269290792544，chibar2(01) p 5.1533e-12，与 Stata `mixed` 的 `e(chi2_c)` / `e(p_c)` 一致；顺序给反或固定效应不同时给出清楚的报错 |
| 10 | 此前已修 | `sp.mlogit` 已有 `base_value=` |
| 三、`mixed ..., vce(robust)` | 已修 | `sp.mixed` 新增 `vce="robust"` / `"cluster"` 和 `cluster=`（仅 ML，与 Stata 相同）。`asian` 的 `vce(robust)` e(V) 一致到 1e-7 |
| 三、`xtreg ..., mle vce(robust)` | 已修 | Stata 18 接受 `xtreg, mle vce(robust)`（按面板聚类），原来的拒绝没有依据。`sp.panel(method="mle")` 现在接受 `robust="robust"` 和 `cluster=`（个体内不变的列），用面板得分的三明治并乘 G/(G−1)。x1 的 SE 为 0.093027113713701（Stata 0.093027113717395），`vce(cluster region)` 为 0.029757068118880（Stata 0.029757068129675），sigma_u / sigma_e 的 SE 也一致。Stata 一侧要收紧容差，默认收敛下它的三明治在第五位有效数字上会动 |
| 三、`dfmethod(kroger)` | 已修 | `sp.mixed` 新增 `dfmethod="kroger"`，结果新增 `.df`，`wald_test` 给出 KR 的 F 检验。Grunfeld 交叉随机效应 REML 的 df 10.7626308 / 104.995121 / 89.900009，R pbkrtest 为 10.76263079923 / 104.9951200654 / 89.90000763011；KR 联合 F 296.21205、分母 df 97.652601，与 KRmodcomp 一致；ll 与 Stata 相对差小于 1e-10 |
| 三、`residuals(...)` | 已修 | `sp.mixed` 新增 `residuals=`（independent、exchangeable、ar1、unstructured）、`residuals_time=` 和 `residuals_by=`。wagepan 前 150 个面板（ML）上 EX、AR、RIAR、RCHET（按 ethnic 异方差）、UN 五种结构的 ll 与 Stata 相对差小于 1e-10，例如 UN −557.8414579268 |
| 三、三层模型的随机斜率 | 已修 | `sp.mixed` 的 `x_random` 和 `cov_type` 可以是按层的 dict。模拟数据上 child 层带 t 的随机斜率、cov(un) 的三层模型，REML ll −438.9681126035 等于 Stata；KR 下 trt 的 df 为 10.0215113，Stata 10.0215112851；SE 与方差分量与 lme4 相对差小于 1e-6 |
| 三、三层方差分量与 ICC 的标准误 | 已修 | 三层 `sp.mixed` 加了牛顿精修和方差分量的标准误，`sp.icc` 给出标准误与置信区间。school .0898485（se .0622339）等，与 Stata `estat icc` 一致 |
| 三、交叉随机效应 | 已修 | `sp.mixed(crossed=True)`。Grunfeld 交叉随机效应 REML 的 ll 与 Stata −1097.8951392431 相对差小于 1e-10，KR 自由度与 pbkrtest 一致 |
| 三、多层 GLMM | 已修 | `sp.meglm` 的 `group` 可以是嵌套列表（外层在前），嵌套模型用 Laplace 近似。模拟 40×3×4 数据上 melogit ll −294.2913028647（Stata −294.2913028643），meprobit −293.0403028763（Stata −293.0403028765）；系数、SE 和方差分量与 glmmTMB 一致到约 1e-7。Stata 的 Laplace SE 与 glmmTMB 差约 1%，来自 Stata 的 Hessian 口径，SE 以 glmmTMB 为准 |
| 三、多个随机效应的自适应求积 | 已修 | 有随机斜率时也可用 `nAGQ > 1`（上限 `nAGQ**q ≤ 20000`），求积规则与 Stata 相同。在 Stata 的估计值处，q = 2 / q = 3 的 melogit 和有序 logit 斜率模型的 ll 与 Stata e(ll) 一致到 2.5e-10。点数少时估计值与 Stata 不同，schiz 斜率模型 K = 5 时我们的 ll 高 0.0037，K = 12 时只差 2.4e-8。Stata 在每个 Newton 步内固定自适应节点，收敛到的不是似然的最大值点，我们取真正的最大值点，已写进 meglm 的 Notes |
| 三、`mecloglog` / `link=` | 已修 | 新增 `sp.mecloglog`，`sp.meglm` 新增 `link=`（binomial 族可取 logit、probit、cloglog）。toenail 数据的 ll 等于 glmmTMB 的 −615.002607857，系数和 SE 与 Stata 相对差小于 1e-6 |
| 三、`meoprobit` 与异方差有序 probit | 部分修复 | 新增 `sp.meoprobit`，`sp.meologit` 新增 `link="probit"`。Laplace 的 ll −1700.86585494 与 R clmm 一致；AGHQ10 的 ll −1699.7365716239 等于 R，SE 与 Stata 相对差小于 5e-6。gllamm 的异方差有序 probit 本轮没有做 |
| 三、`cmxtmixlogit` | 不改 | 面板混合 logit 依赖模拟抽样，`sp.mixlogit` 与 Stata 的抽样方式不同，没有确定性的对照可比 |
| 三、`streg, shared()`、`mestreg`、`stintreg` | 部分修复 | `sp.survreg` 新增 `shared=`（gamma 或逆高斯脆弱项）。书中 15.10.1 节 `streg i.occ treat, d(lognormal) shared(subj) frailty(gamma)` 的系数、SE 和 ll −73.7912880572093 与 Stata 一致到 1e-9（treat 0.199280830392084，SE 0.0575946761776735）；指数分布的共享脆弱模型与 `streg` 完全相同。Weibull 共享脆弱模型的估计值和 ll 与 `streg` 相同，SE 高约 1.4%（x1 0.0322669，`streg` 0.0318263）。Stata 自己的 `ml model d0`、R parfm 2.7.8 和有限差分 Hessian 都给出我们的值，负责人已决定按精确的观测信息矩阵，记为有文档的口径差异。`mestreg` 和 `stintreg` 本轮没有做 |
| 三、`sp.hausman` 接受 `sp.mixed` | 已修 | `MixedResult.vcov()` 补上后 `sp.hausman` 可用。`asian` 上 0.8760922，Stata `hausman fe ., equations(1:1)` 为 .876091217 |
| 四 | 无需改动 | 记录备查 |

## 一、数值与 Stata 不一致

### 0. `sp.clogit` 只使用恰好一个"成功"的组，其他组被静默丢弃（高）

toenail 数据中每位病人有最多 7 次观测，结局可能出现多次 1。
- Stata `clogit outcome month trt_month, group(patient)` 使用条件（置换）似然，保留所有组内结局有变化的病人：115 人、767 个观测。
- `sp.clogit` 只保留恰好一个 1 的组（离散选择的似然），只剩 23 组，而且没有任何警告。

```python
df = rh_data.load("toenail").astype(float); df["trt_month"] = df.treatment * df.month
c = sp.clogit("outcome ~ month + trt_month", data=df, group="patient")
c.params                    # month 0.0172, trt_month -0.1836
c.diagnostics["n_groups"]   # 23
```
Stata：month −0.38159（SE 0.04709），trt_month −0.09812（SE 0.07362），N = 767。
源码中 `valid_rows = chosen_per_group[codes_all] == 1` 就是原因。
建议：组内有多个 1 时用 Stata / R `survival::clogit(method="exact")` 的置换似然（递推计算）；至少应该报错或警告，不能静默丢组。
（`sec10_13_clogit`）

### 0b. `sp.melogit(nAGQ=30)` 没有达到最大似然（中）

toenail 随机截距 logit（var(_cons) ≈ 16，很多病人结局全是 0）：
- Stata `xtlogit ..., intpoints(30)` 与 `melogit ..., intpoints(30)` 的对数似然都是 −625.38557；
- `sp.melogit(..., nAGQ=30)` 停在 −625.39709，`nAGQ=12` 时更是 −625.760，相差远大于求积误差应有的量级；
- 收紧 `tol=1e-12, maxiter=10000` 后结果不变。

系数相差最多 2e-3，标准误相差最多 1e-2。
怀疑原因：自适应求积节点的位置或尺度（随机效应方差很大、后验分布偏斜时）计算不准，或者在每次似然计算时没有重新求后验众数。
Laplace（`nAGQ=1`）的对数似然与 Stata 完全一致（−627.8089）。

`sp.meologit(nAGQ=7)` 也有同样的问题（schiz 数据）：
- 对数似然 −1701.3871，Stata `meologit ... || id:`（7 点 mvaghermite）为 −1701.3811；
- 系数相差最多 3%（treatment 系数接近 0）。

另外，`sp.meologit` 的 `variance_components_se` 为空，var(_cons) 没有标准误；Stata 报 0.465。
（`sec11_6_*`）
（`sec10_6_*`、`sec10_8_icc`）

### 1. `sp.gee(vce="robust")` 的稳健标准误缺少 G/(G−1) 修正（中）

文档写的是 "Stata `vce(robust)`"，但 Stata `xtgee, vce(robust)` 会给夹心估计乘上 G/(G−1)（G 为聚类数）。
StatsPAI 没有乘这个因子，所以所有稳健标准误都系统性地偏小 √((G−1)/G)。
系数完全一致（设 `dof_correction=False`、`tol=1e-12` 时相对误差 < 1e-11）。

```python
import statspai as sp, rh_data
d = rh_data.load("wagepan").astype(float); d["educt"] = d.educ - 12; d["yeart"] = d.year - 1980
X = "black + hisp + union + married + exper + yeart + educt"
f = sp.gee("lwage ~ " + X, d, id="nr", corstr="ar1", time="year", tol=1e-12, dof_correction=False)
f.std_errors["black"]      # 0.048753
```
Stata：`xtgee lwage black hisp union married exper yeart educt, corr(ar 1) vce(robust) tolerance(1e-12)`。
black 的标准误是 0.048798。所有项的比值都恒为 0.999082，等于 √(544/545)。
第 6 章 `sec6_6_gee_ar1` 与 `sec6_6_gee_exch`、第 10 章 GEE（logit）、第 13 章 GEE（Poisson）都受影响。
建议：`vce="robust"` 默认乘 G/(G−1)，与 Stata 一致；R `gee` 不乘，可以另设参数。

### 2. `bp_lm_test()`（Stata `xttest0`）的 p 值没有减半（中）——主分支已修复

> 主分支 `[Unreleased]`：`bp_lm_test()` 新增 `pvalue_one_sided`，即 `xttest0` 的 χ̄²(01) p 值。发布后本移植改读该键即可。

LM 统计量与 Stata 完全相同（pefr 数据为 15.893383），但 p 值不同：
- StatsPAI 报 χ²(1) 的上尾概率 6.70e-05；
- Stata 18 的 `xttest0` 把零假设视为在参数空间的边界上（σ²_u = 0），报 χ̄²(01) 的 p 值，即一半：3.35e-05。

```python
w = rh_data.load("pefr").astype(float)
l = pd.wide_to_long(w, ["wp", "wm"], i="id", j="occasion").reset_index(); l["occ2"] = (l.occasion == 2) * 1.0
sp.panel(l, "wm ~ occ2", entity="id", time="occasion", method="re").bp_lm_test()["pvalue"]   # 6.70e-05
```
Stata：`xtreg wm occ2, re` 后接 `xttest0`，p = 3.35e-05。
（`sec2_9_xttest0`）

### 3. `sp.mixed` 的默认容差对多个随机效应或平坦似然不够（低–中）

收紧容差即可解决，但默认值得到的结果与 Stata 相差到 ⚠️ 级别。
- asian 数据，3×3 无结构随机效应（随机截距、age、age²），ML：
  - 默认 `tol=1e-9` 时对数似然 −241.017975，Stata 为 −241.016537，系数相差 2e-3；
  - `tol=1e-12, maxiter=5000` 时达到 −241.0165365，与 Stata 一致。
- kenya 三层随机截距 REML（12 所学校）：默认容差下学校方差 0.134738，Stata 为 0.134766，相差 2e-4；`tol=1e-13` 时一致。

建议：随机效应维数大于 1 或似然平坦时自动收紧容差，或者以梯度范数作停止准则。

### 3b. `sp.fepois(..., vcov="iid")` 的标准误多乘了 √((N−1)/(N−K))（低–中）

drvisits 数据（每人 2 期），固定效应 Poisson 回归：
- `sp.fepois("numvisit ~ reform + educ + married + badh + loginc + summer | id", vcov="iid")` 的系数与 Stata `xtpoisson ..., fe` 一致；
- 但 reform 的标准误是 0.05032，Stata 为 0.03542，比值 1.4206 = √(1227/608)。
  也就是说，把被吸收的 614 个个体效应计入 K，做了 OLS 式的小样本修正。
- 条件极大似然（以及带个体虚拟变量的 Poisson ML，`sp.poisson(... + C(id))` 给出 0.03542）不应做这一修正。

本移植改用虚拟变量 Poisson。

### 4. `sp.panel(method="be")` 的 `nobs` 是组数（低）

`xtreg ..., be` 的 `e(N)` 是观测数（smoking：8,604），StatsPAI 的 `nobs` 是母亲数（3,978）。系数与标准误完全一致。（`sec3_7_be`）

---

## 二、报错或拒绝（Stata 能做）

### 5. `sp.xtivreg(method="re", ec2sls=True)` 加入年份虚拟变量时报错（中）

```python
cr = rh_data.load("crime").astype(float)
YR = ["d82", "d83", "d84", "d85", "d86", "d87"]
sp.xtivreg(cr, "lcrmrte", x=["lprbconv", "lprbpris", "lavgsen", "ldensity", "lpctmin"] + YR,
           endog=["lprbarr", "lpolpc"], instruments=["ltaxpc", "lmix"], id="county", method="re", ec2sls=True)
# MethodIncompatibility: fewer independent instruments than regressors (8 < 14)
```
Stata 的 `xtivreg ... i.year (lprbarr lpolpc = ltaxpc lmix), ec2sls` 可以正常估计。
原因推测：平衡面板中年份虚拟变量的组均值是常数，组间回归里它们完全共线。Stata 在组间（方差分量）回归里会删除这些变量，StatsPAI 则直接认为模型不可识别。
受影响：第 5.7.4 节，以及 5.7.5 节 FE2SLS 与 EC2SLS 的 Hausman 检验。

### 6. `sp.panel` 只有常数项的公式（低–中）

- `sp.panel(l, "wm ~ 1", ..., method="fe")` 返回空的 `params`。Stata `xtreg wm, fe` 会报告 `_cons`。
- `method="re"` 直接报错 `ValueError: No objects to concatenate`，出错位置是 `panel/_ssc.py` 的 `panel_ssc_inference`。
- `method="mle"` 可以正常运行。

（第 2 章 `xtreg wm, re` / `fe` / `xttest0` 无法照搬。）

### 7. `sp.panel(..., cluster=...)` 的时间列同时作为回归变量时报错（低）——主分支已修复

> 主分支 `[Unreleased]` 的 Fixed 一节：`cluster=` 或 `robust=` 与作为回归变量的时间列同时使用时不再报 "column label is not unique"。

minwage 的 `xtset store post` 加 `xtreg fte post treated, fe vce(robust)`：
```python
sp.panel(mw, "fte ~ post + treated", entity="store", time="post", method="fe", cluster="store")
# ValueError: The column label 'post' is not unique.   （panel/_ssc.py 第 233 行）
```
不加 `cluster=` 时可以运行。临时办法是复制一列作为 `time`。

### 8. `sp.lincom` 不接受 `MEGLMResult`（低）

```python
m = sp.melogit(toenail, "outcome", ["treatment", "month", "trt_month"], "patient", nAGQ=30)
sp.lincom(m, "treatment + 20*trt_month")   # AttributeError: 'MEGLMResult' object has no attribute 'std_errors'
```
`MEGLMResult` 的标准误属性叫 `bse`，其他结果对象叫 `std_errors`，名字不统一。
Stata 中 `lincom 1.treatment + 1.treatment#c.month*20` 可在 `melogit` 后直接使用。（10.9.1 节未能移植）

### 9. `sp.lrtest` 不接受 `sp.regress` 作为受限模型（低）

书中 `lrtest ri .` 检验随机截距（`mixed wm || id:, reml` 对比 `mixed wm, reml`）。
`sp.lrtest(sp.regress("wm ~ 1", l), sp.mixed(l, "wm", [], "id"))` 报错 "the full model carries no log-likelihood"。错误信息也不对：缺少对数似然的其实是受限模型。

### 10. `sp.mlogit(base=)` 是类别的位置而不是取值（低）——主分支已改进

> 主分支 `[Unreleased]`：新增 `sp.mlogit(base_value=)`，按取值指定基准类别；`base="most_frequent"` 对应 Stata 的默认选择。`base=` 仍是位置下标。

文档写 "Equivalent to Stata's `mlogit y x, base(0)`"，但 `base` 实际是排序后类别的下标。
`base=4`（Stata `baseoutcome(4)`）会报 `base must be in [0, 3], got 4`，必须写 `base=3`。容易误用，建议接受类别取值。

---

## 三、缺少的功能（书中用到，StatsPAI 没有）

| 书中命令 | 章节 | StatsPAI 现状 |
|---|---|---|
| `mixed ..., vce(robust)` | 3、4、5、7 章（全书大量使用） | `sp.mixed` 没有夹心标准误；本移植两边都用模型标准误 |
| `xtreg ..., mle vce(robust)` | 3 章 | `sp.panel(method="mle")` 拒绝 `cluster=` / `robust=` |
| `mixed ..., dfmethod(kroger)` | 2、3、8、9 章 | 没有 Kenward–Roger 自由度 |
| `mixed ..., residuals(unstructured / ar 1 / ma 1 / banded / toeplitz / independent, by())` | 6 章、7.5 节、7.7 节 | `sp.mixed` 没有残差协方差结构，也没有异方差的第一层残差 |
| 三层模型中的随机斜率（`\|\| schoolid: \|\| id: relyear`） | 8.13 节 | 报 "three-level models currently support random intercepts only" |
| 三层 `sp.mixed` 方差分量的标准误、ICC 的标准误 | 8 章 | `variance_components_se` 为空，`sp.icc(...).se` 为 NaN；Stata 都会给出 |
| 交叉随机效应（`\|\| _all: R.sid \|\| pid:`） | 9 章（整章）、16.3 节 | `sp.mixed` / `sp.melogit` 只支持嵌套 |
| 多层 GLMM（`melogit ... \|\| cluster: \|\| mom:`） | 16 章 | `meglm()` 只接受一个分组变量 |
| 多个随机效应的自适应求积（`meologit` / `mepoisson` 带随机斜率，Stata 默认 mvaghermite 7 点） | 11.7 节、13.6 节 | `nAGQ > 1` 只适用于单个随机效应；本移植两边都改用 Laplace |
| `mecloglog`（或 `meglm` 的 `link=`） | 14.7 节 | 没有；`sp.meglm` 没有 link 参数 |
| `meoprobit` 及 gllamm 的异方差有序 probit | 11.9–11.12 节 | 没有 |
| `cmxtmixlogit`（面板混合 logit） | 12.5–12.6 节 | `sp.mixlogit` 存在，但抽样方式不同，无法逐数比对，未移植 |
| `streg ..., shared() frailty(gamma)`、`mestreg`、`stintreg` | 15 章 | 没有对应函数（`sp.cox_frailty` 可用，已比对一致） |
| `sp.hausman` 接受 `sp.mixed` 结果 | 3 章 | `MixedResult` 没有系数协方差矩阵；改用 `sp.panel(method="mle")`，结果一致 |

---

## 四、不是 StatsPAI 的问题

- **11.7 节随机系数有序 logit（Laplace）**：Stata 从默认初值出发时陷在非凹区域（对数似然 −1776.9，比随机截距模型还低）。改为以随机截距估计为初值并加 `difficult` 后，十几次迭代才到达 −1679.30616；StatsPAI 一次就到达同一值。两边似然与 LR 统计量一致，系数和标准误的差异来自最优点附近的非凹、平坦曲面。

- **14.2.6 节竞争风险 mlogit**（`sec14_2_mlogit_1/2`）：第 1 年没有人换工作，"换工作"方程的第 1 年系数是准完全分离、趋于负无穷，两边停在不同的位置：
  - Stata：−16.1（SE 590）；
  - StatsPAI：−24.7（SE 44,216）。

  这个参数本身不可识别，其余系数一致到 1e-4。
- **5.8.2 节 `estat sargan`**：Stata 在两步估计后报告的是两步 J 统计量（31.0566），对应 StatsPAI `xtabond` 的 `hansen_stat`；StatsPAI 的 `sargan_stat`（35.587）是一步统计量。两者都正确，只是命名不同。
- **`ivregress ..., vce(robust)`**：不加 `small` 时不做 N/(N−k) 修正，所以要用 `robust="hc0"` 而不是 `"hc1"`。这是 Stata 的约定，不是 bug。
- **其余三个 ⚠️，差异在优化器停止点或数值导数的量级**：
  - `sec10_5_logit_cluster`：treatment 系数约为 −0.00058，相对差 1.4e-4 只相当于绝对差 8e-8；
  - `sec10_10_laplace(_var)`：两边 Laplace 对数似然相同（−627.8089），似然平坦，估计相差 4e-5；
  - `sec13_5_mepoisson_var`：方差一致到 1e-5，其标准误相差 1.8e-4（数值 Hessian）。
- **Stata 变量名缩写**：书中写的 `oild` 指 garrett 数据里的 `oildep`。
