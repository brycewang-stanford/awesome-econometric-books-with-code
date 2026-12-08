# StatsPAI 问题汇总：Croissant & Millo《Panel Data Econometrics with R》

本文件汇总用 StatsPAI 复现 Croissant 和 Millo《Panel Data Econometrics with R》（Wiley 2018）时发现的问题，并与 Stata 18 MP 逐个数字比对，按严重程度排序。书中代码是 R 包 [pder](https://cran.r-project.org/package=pder) 各数据集帮助页的 `\examples`，用的是 `plm`、`pglm`、`splm`、`survival`。所以这里记的多是「`plm` 有、StatsPAI 没有或不一样」的地方。其他教材的问题见同目录下的其他文件。

- **StatsPAI 版本**：1.47.0（PyPI，仓库 `.venv`）。已对照 StatsPAI `main`（2026-12-03，`da3360381`）的 CHANGELOG `[Unreleased]` 和源码，下文各条在 `main` 上仍存在。
- **Stata 版本**：18 MP（另装 `xtabond2`、`ivreg2`、`xtoverid`、`xtmg`、`xtdcce2`、`pescadf`）。
- **比对结果**：129 项中 124 项一致（相对误差 ≤ 1e-4，多数在 1e-10 以内），1 项 ⚠️，4 项 ❌。4 项 ❌ 中只有 1 项是 StatsPAI 的问题（A1），其余 3 项见 D 节。
- **数据**：pder 1.0-2 的 `.rda` 文件（CRAN 镜像 `cran/pder` 的固定 commit）。
- **复现时间**：2026-12-03

## 处理结果（StatsPAI main，2026-12-05）

本报告的 13 条逐条处理完毕：9 条已修，1 条部分修复，2 条不改（其中 1 条 2026-12-08 决定），1 条此前已修；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_systems.py`、`tests/test_book_dec05_panel.py` 和 `tests/test_book_dec05_count.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.clogit` 对有多个 1 的组改用精确的条件似然。length 1.017714（SE 0.276671）、N = 543，与 Stata 一致。全 1 或全 0 的组仍剔除，现在会告警并在 `model_info` 里计数 |
| A2 | 已修 | `sp.iv` 公式里有 `- 1` / `0` 时第一个因子保留全部水平。Lddem 0.4686593、Ldinc −0.1035793，与 Stata `ivregress` 一致 |
| A3 | 已修 | 同 Baum 文件 A2：`sp.xtabond(method="system", time_dummies=True)` 保留水平方程第一期的虚拟变量，与 xtabond2 一致到 1e-8 |
| B1 | 已修 | 新增 `sp.xtrc`（Swamy 随机系数）、`sp.xtmg`（均值组与 CCE）和 `sp.cips`，与 plm 2.6.7 或 Stata 18 一致。HousePricesUS 上 `xtrc` 为 0.288922668158（SE 0.096606969768），chi2(96) 2439.829；均值组 0.3018117（0.0933256）；CCE 均值组 1.1354048（0.1954567）。log price 的 CIPS 为 −2.034152181，与 plm 和 Stata `pescadf` 相同 |
| B2 | 已修 | 新增 `sp.pcdtest`（CD、LM、scaled / bias-corrected LM、rho、absrho 和局部 CD）和 `sp.cortab`，与 plm 逐项一致。RDSpillovers 单位回归的 CD 为 28.6116774，房价局部 CD（`usaw49`）为 37.2884355。非平衡面板按每对的共同时期计算，与 plm 相同 |
| B3 | 已修 | `sp.panel(method="re")` 新增 `random_method=`（swar、amemiya、walhus、nerlove）和 `effect="twoways"`。平衡与非平衡的单向模型、平衡的双向模型，系数、SE、方差分量和 theta 与 plm 一致到 1e-12，例如 Grunfeld 非平衡 Amemiya 的截距 −40.7533611983。非平衡的双向随机效应会明确报错，plm 在这种情形的 SE 不可信（0.61，单向为 28.7）。不传 `random_method` 时仍是 Stata `xtreg, re` 的方差分量 |
| B4 | 已修 | `sp.xtabond` 新增 `iv_instruments=`、`instrumented=`、`sample=`、`iv_missing=` 和 `singular_weight=`。书中一步差分 GMM 与 pgmm `diff1` 完全相同（L.democracy .5049944614，robust SE .0904905），两步与 `diff2` 相同。例 7-6（35 个矩条件，25 个国家）用 `singular_weight="invsym"` 等于 `xtabond2`（.3605901194561，Hansen 23.41134），用 `"pinv"` 等于 pgmm（.4066085207，Sargan 18.27909199） |
| C1 | 不改 | `convention="plm"` 等于 `purtest(p.approx="MacKinnon1994")`，已写进文档。plm 默认的 MacKinnon (1996) p 值要用 MacKinnon 的响应面表，手头只有 plm 的 GPL 源码里有，按规定不能读也不能移植。剩下的差别只在一个单位，统计量超出近似范围时我们把 p 截为 1，plm 继续外推，这是取舍而不是错误 |
| C2 | 不改（2026-12-08 决定） | `fixef(type="level")` 和 `"dmean"` 已有，`"level"` 即 plm `fixef` 的默认口径。剩下的只有 `method="be"` 的 `nobs`。`model_info["n_rows"]` 和 `model_info["n_groups"]` 都已有，`nobs` 报行数还是组数需要负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| C3 | 已修 | `sp.xtnbreg` 的公式和 `x=` 列表都接受 `C()`。x 0.37635484、1.g 0.50681717，与 Stata `xtnbreg, fe` 一致到 1e-6 |
| C4 | 已修 | `sp.xthtaylor(method="am")` 是 `"amacurdy"` 的别名，与 Stata `xthtaylor, amacurdy` 一致。R plm 的 `inst.method="am"` 工具集不同（0.4616），docstring 已写明 |
| C5 | 此前已修 | `sp.sem(..., vce="oim")` 已可用，se(prec) 0.153455 |
| C6 | 部分修复 | 新增 `sp.pggls`（pooling、within、fd），平衡面板上与 plm 一致到 1e-10（within 0.756285455997，SE 0.0506492758595）。非平衡面板会拒绝，因为在 RDSpillovers 上对不上 plm；单位数少于时期数时也拒绝，Ω 奇异，plm 的结果取决于怎么求逆。其余不做。EC2SLS 分组工具、EC3SLS 和随机效应方程组只有 plm 有，工作量大，分组工具的语义只能从 plm 输出猜；Honoré 固定效应 tobit 是半参数截尾估计量，这一轮放不下；`spreml` 属于空间模块；`rwtest` 只给置换 p 值，没有统计量可对 |
| D | 无需改动 | Stata 与 R 包一侧的问题 |

## 一览

| 编号 | 问题（一句话） | 严重程度 |
|---|---|---|
| A1 | `sp.clogit` 默默丢掉结果为 1 的观测不止一个的组，条件 logit 的系数完全不同 | 算错的数值 |
| A2 | `sp.iv` 的公式写 `C(t) - 1` 时，去掉截距的同时又丢掉一个年份虚拟变量，斜率改变 | 算错的数值 |
| A3 | `sp.xtabond(method="system", time_dummies=True)` 漏掉第 2 期的年份虚拟变量（已在 Baum 文件 A2 报告） | 算错的数值 |
| B1 | 缺少 `plm` 的异质面板估计量：Swamy 随机系数（`pvcm`）、均值组（`pmg`）、CCE（`pcce`）、CIPS（`cipstest`） | 中 |
| B2 | 缺少 `pcdtest`（CD 统计量、局部 CD、平均相关系数）和 `cortab` | 中 |
| B3 | 缺少单向随机效应的 Amemiya、Nerlove 方差分量，以及双向随机效应（含 Wallace–Hussain） | 中 |
| B4 | `sp.xtabond`：内生变量不能用 IV 式工具变量；没有与工具变量数据分开的估计样本；矩条件多于组数时拒绝两步估计 | 中 |
| C1 | `sp.panel_unitroot(test="fisher", convention="plm")` 与 `purtest(test="madwu")` 差 0.12 | 低 |
| C2 | `sp.panel(method="fe")` 没有 `fixef()`；`method="be"` 的 N 是组数（已在 POE5 文件 C10 报告） | 低 |
| C3 | `sp.xtnbreg` 的公式不认 `C()` | 低 |
| C4 | `sp.xthtaylor` 只认 `method="amacurdy"`，`"am"` 报错 | 低 |
| C5 | `sp.sem` 没有 `vce="oim"`（观测 Hessian）选项 | 低 |
| C6 | 缺少的函数：`pggls`、随机效应方程组、EC2SLS 分组工具变量、EC3SLS、固定效应 tobit（Honoré）、空间随机效应和序列相关误差（`spreml`）、`rwtest` | 低 |
| D | 不是 StatsPAI 的问题：Stata `xthtaylor, amacurdy`、`plm` 非平衡 Swamy–Arora、`xtrc`、非平衡 `pcce` 标准误、CIPS 的数值噪声、空间误差模型的标准误 | — |

## A1 `sp.clogit` 丢掉有多个 1 的组（算错的数值）

例 8-3：杂志价格是否变动，按杂志（`id`，每组 3 个价格区间）做条件 logit。342 组中 161 组全是 0，149 组有一个 1，32 组有两个 1。

```python
import statspai as sp
from cm_data import read_data
mp = read_data("MagazinePrices")
inc = mp[mp.included == 1]
sp.clogit(data=inc, y="change", x=["length", "cuminf", "cumsales"], group="id").params
# length 5.691519  cuminf -10.719758  cumsales 21.765729   (N = 1026)
```

```stata
use MagazinePrices, clear
keep if included == 1
clogit change length cuminf cumsales, group(id)
* length 1.017714 (se .2766711)  cuminf 19.20387 (7.512728)  cumsales 7.601652 (3.462849)   N = 543
```

- R `survival::clogit(change ~ length + cuminf + cumsales + strata(id))` 与 Stata 一致（length 1.017714，se 0.276671），这也是书上的数。
- StatsPAI 的结果等于只用「恰好一个 1」的 149 组时的估计：把数据先限制到这 149 组，R `survival::clogit` 也给出 5.691519。
- 原因：`regression/multinomial.py` 第 1415 行 `valid_rows = chosen_per_group[codes_all] == 1`，注释写「groups without exactly one chosen alternative carry no information」。这对选择模型（McFadden，每个选择集只选一个）成立，但 `clogit` 也是固定效应 logit（Chamberlain），组内有 k 个 1 时，条件似然是对所有 C(n, k) 种组合求和。全 0 和全 1 的组才没有信息。
- 而且没有任何警告：32 组、96 个观测被丢掉，`nobs` 仍报 1026。
- 建议：条件似然对组内 k 个 1 的所有组合求和（Stata `clogit`、R `survival::clogit(method="exact")` 的做法），只丢 k = 0 或 k = n 的组；至少在丢掉 1 < k < n 的组时报错或警告。

## A2 `sp.iv` 的 `C(t) - 1` 丢掉一个年份（算错的数值）

例 7-4：Anderson–Hsiao 估计量。差分方程含全部年份虚拟变量、不含截距（`ddem ~ lag(ddem) + lag(dinc) + year - 1`）。

```python
ah1 = sp.iv("ddem ~ C(t) - 1 + (Lddem + Ldinc ~ L2dem + L2inc)", data=est)
# 年份项 C(t)[T.4] ... C(t)[T.11]：8 个，缺第 3 期。Lddem 0.576297  Ldinc 0.169428
ah2 = sp.iv("ddem ~ C(t) + (Lddem + Ldinc ~ L2dem + L2inc)", data=est)
# Intercept + C(t)[T.4] ... C(t)[T.11]。Lddem 0.468659  Ldinc -0.103579
```

```stata
ivregress 2sls ddem i.year (Lddem Ldinc = L2dem L2inc) if sample == 1, small
* Lddem .4686593 (se .1181956)  Ldinc -.1035793 (.3048546)
```

- 估计样本有第 3–11 期共 9 期。`- 1` 应当让 patsy 给出 9 个年份虚拟变量、没有截距（与「截距 + 8 个」是同一个模型）。StatsPAI 给出 8 个、没有截距，少了一个期效应，斜率随之改变。
- `sp.regress` 写同样的 `C(t) - 1` 是对的（9 个虚拟变量），所以问题在 `sp.iv` 的公式解析：大概是先去掉截距、再按「有截距」的规则丢掉第一个水平。
- 建议：`- 1`（或 `+ 0`）时保留因子的全部水平，与 patsy、`sp.regress` 一致。

## A3 `sp.xtabond(method="system", time_dummies=True)` 漏掉第 2 期（算错的数值，已报告）

例 7-7 两步系统 GMM：StatsPAI 的期虚拟变量是第 3–10 期（回归元）和第 3–11 期（工具变量），第 2 期在差分方程中被滞后项去掉了，但在水平方程中仍有观测。`xtabond2 democracy L.democracy L.income yr*, gmm(...) iv(yr*) robust twostep` 保留第 2 期：L.democracy 0.5999、L.income 0.1115；StatsPAI 0.6142、0.1005。do-file 中按 StatsPAI 的虚拟变量集合跑 `xtabond2`，结果一致。

这一条已在 [StatsPAI问题汇总-baum-modern-econometrics-stata-done.md](StatsPAI问题汇总-baum-modern-econometrics-stata-done.md) 的 A2 报告，`main` 上仍存在。

## B1 缺少异质面板估计量（中）

第 9 章的估计量 StatsPAI 都没有，本书用 `sp.regress` 逐个单位回归后自己组合（`cmfit.py`），并用 Stata 的命令核对：

| `plm` | 本书的替代 | Stata | 结果 |
|---|---|---|---|
| `pvcm(model="random")`（Swamy） | `cmfit.swamy` | `xtrc`（只用 Δ 的第一项，见 D3）、本书的 `swamy.ado` | 例 9-1：trend 0.340445（se 0.025977） |
| `pvcm(model="within")` + `pooltest` | `cmfit.unit_ols` | 逐个 `regress` | F = 25.778（96, 1323） |
| `pmg(model="mg")` | `cmfit.mean_group` | `xtmg` | 例 9-2：0.301812（0.093326） |
| `pmg(model="cmg")`、`pcce(model="mg")` | `cmfit.cce` | `xtmg, cce` | 1.135405（0.195457） |
| `pcce(model="p")` | `cmfit.cce` | `xtdcce2, pooled()` | 1.199407（0.207281） |
| `cipstest` | `cmfit.cips` | `pescadf`、手写 | log price：−2.034152 |

另外 `sp.fama_macbeth` 是按时期的均值组，不能用来按单位做。建议加 `sp.xtrc` / `sp.xtmg`（含 `cce`、`trend`）/ `sp.cips`。

## B2 缺少 `pcdtest` 和 `cortab`（中）

例 4-10、4-11、9-9、10-2 都用 `pcdtest`：Pesaran CD、平均相关系数 `rho`、平均绝对相关系数 `absrho`，可以作用于一个序列、模型残差或逐个单位回归的残差，可以给空间权重矩阵（局部 CD，`w = usaw49`）。非平衡面板时每对单位只用共同时期。本书的 `cmfit.cd_stats` 与 Stata 的手写 `pcd.ado` 一致，例如 RDSpillovers 逐单位回归残差 CD = 28.611677，HousePricesUS 价格的局部 CD = 37.288436。`cortab`（按地区分组的平均相关矩阵）也没有。

## B3 缺少 Amemiya、Nerlove 方差分量和双向随机效应（中）

`sp.panel(method="re")` 只有 Swamy–Arora（与 Stata `xtreg, re` 一致，非平衡面板也一致）。`plm(random.method="amemiya"/"nerlove"/"walhus")` 和 `effect="twoways"` 的随机效应没有对应。本书用 `cmfit.re_variant`（拟去均值后 `sp.regress`）实现前两种，Stata 用 `revariant.ado` 核对，TobinQ 上一致。双向随机效应（例 2-8、3-1）未比较。

## B4 `sp.xtabond` 的三个限制（中）

1. 内生或前定回归元只能用 GMM 式工具变量。`pgmm` 的 `lag(income, 2)` 作为一列 IV 式工具变量（`xtabond2 ..., iv(L2.income)`）写不出来。
2. 没有单独的估计样本：`plm` 先在整个面板上取滞后，再用 `subset = sample == 1`，工具变量可以来自估计样本之外的时期；`sp.xtabond` 只能传入 `sample == 1` 的行。
3. 例 7-6（DemocracyIncome25，25 国）：全部滞后有 35 个矩条件，StatsPAI 拒绝两步估计（矩条件多于组数，权重矩阵奇异）。`pgmm` 和 `xtabond2` 用广义逆照算。这是有意的设计，但 `pgmm` 的书上结果因此无法复现，只能比较一步估计。

由于 1 和 2，书中的 GMM 数字（一步差分 GMM 0.505、−0.090）无法用 StatsPAI 复现。本书比较的是 StatsPAI 能写出的模型，Stata 跑同一个模型，13 项全部一致。

## C1 `panel_unitroot(convention="plm")` 的 Maddala–Wu 与 `purtest` 不同（低）

例 9-8，log price，两阶滞后，含趋势：

- `purtest(test="madwu")`：χ² = 99.843064；StatsPAI `convention="plm"`：99.722569。
- 第 1 个州 ADF 的 p 值：`plm` 0.767613（`p.approx = "MacKinnon1996"`），StatsPAI 0.766760。t 统计量相同，差在 p 值的近似公式。
- Stata 约定（`convention="stata"`，`xtunitroot fisher, dfuller`）一致：71.446650。LLC（−1.257343）和 IPS（0.766217）的 plm 约定也与 `purtest` 一致。

## C2 `sp.panel` 的 `fixef()` 和 between 的 N（低）

- `sp.panel(method="fe")` 的结果没有 `fixef()`；例 2-1 的固定效应（level / dmean / dfirst）改用 `sp.feols("ikn ~ qn | cusip").fixef()`。
- `sp.panel(method="be")` 的 `nobs` 是 188（组数），Stata `xtreg, be` 是 6580；系数和标准误一致。已在 [POE5 文件](StatsPAI问题汇总-principles-of-econometrics-done.md) C10 报告。

## C3 `sp.xtnbreg` 的公式不认 `C()`（低）

```python
sp.xtnbreg("citations ~ brcd + window + post_brc + C(age) + C(year)", data=gs, entity="pair", model="fe")
# ColumnNotFound: xtnbreg formula references missing column(s): ['C', 'C'].
```

`sp.regress`、`sp.logit` 都接受 `C()`。本书先用 `pd.get_dummies` 做虚拟变量，再用 `x=` 传入；结果与 Stata `xtnbreg ..., fe` 一致。

## C4 `sp.xthtaylor(method="am")` 报错（低）

Stata 的选项是 `amacurdy`，`plm` 是 `inst.method = "am"`。StatsPAI 只认 `"amacurdy"`，写 `"am"` 会报错（提示 `Use 'ht' or 'amacurdy'`）。建议接受 `"am"` 作为别名。

## C5 `sp.sem` 没有 `vce="oim"`（低）

例 10-14 的混合空间误差模型（W = I₅ ⊗ etw）：估计值与 Stata `spregress, ml errorlag()`、`splm::spreml(errors="sem")` 一致（λ = 0.8614642）。StatsPAI 的标准误来自期望信息矩阵，Stata 来自观测 Hessian，最大相差 0.25%（prec 0.153350 vs 0.153456）。`sp.spatial_panel` 有 `vce="oim"`，`sp.sem` 没有。

## C6 缺少的函数（低）

`pggls`（例 5-15）、带跨方程约束的随机效应方程组（例 3-2）、按类型分组工具变量的 EC2SLS（例 6-2 的 `r1b`）与 EC3SLS（例 6-4）、`pldv(model="fd")` 的 Honoré 固定效应 tobit（例 8-4）、`spreml` 的随机效应与序列相关误差（例 10-14、10-17）、`rwtest`（例 10-2）。Stata 也没有其中多数，本书都没有比较。

## D 不是 StatsPAI 的问题

- **D1 Stata `xthtaylor, amacurdy` 与 `plm` 不同**（例 6-3）：StatsPAI 与 `plm` 完全一致（_cons −13.99526，se 1.132913；lan 0.429520，se 0.238585），Stata 给出 −13.98622（1.139292）和 0.423113（0.251144）。
- **D2 `plm` 的非平衡 Swamy–Arora**（例 2-6，TurkishBanks）：σ²ᵤ 在 `plm` 中是 0.21555，Stata `xtreg, re sa` 是 0.21559，Stata 默认和 StatsPAI 都是 0.21439。本书与 Stata 默认比较，一致。
- **D3 `xtrc` 的 Δ**：`xtrc.ado` 只用单位系数的协方差（Swamy 的第一项），不减去 OLS 协方差的均值；`plm` 两项都用（不正定时才只用第一项）。HousePricesUS：`plm` 0.286701，`xtrc` 0.288923。两者 `cmfit.swamy` 都能算，各自一致。`xtrc` 还拒绝有共线变量的单位（Dialysis 中 21 个州 `regulation` 不变）。
- **D4 非平衡面板上 `pcce` 的标准误**（例 9-7）：`plm` 用 1/N_obs 缩放 ΣX'MX、用 1/min(Tᵢ)² 缩放离散项，二者不抵消（lnl 0.08808）；`xtdcce2` 按各单位自己的 Tᵢ 缩放（0.04281）。系数相同。平衡面板上两者一致。
- **D5 CIPS 的数值噪声**（例 9-9）：在平衡面板上，pooled CCE 残差每期的截面均值恒为 0，CIPS 回归中的 4 个均值变量只是 1e-14 量级的舍入噪声。`sp.regress` 和 Stata `regress` 都把它们当共线变量去掉，得 −2.861906；R 的 `lm` 保留它们，书上是 −2.234187，这个数由噪声决定。
- **D6 空间误差模型的标准误**：见 C5，Stata 用观测 Hessian，`splm` 的系数标准误与 StatsPAI 相同、λ 的标准误与 Stata 相同。
