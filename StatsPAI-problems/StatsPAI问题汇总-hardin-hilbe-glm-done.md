# StatsPAI 问题汇总 — Hardin & Hilbe《Generalized Linear Models and Extensions》（第 4 版，2018）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：A2（gamma 频数权重）
  和 A4（`sp.gologit` 标准误）在主分支上已修，下面注明；其余各条在主分支上仍然存在（逐条用
  `PYTHONPATH=~/Documents/GitHub/StatsPAI/src` 重跑过）。
- 范围：Stata Press 随书 do-file（`glm.do`、`gof.do`、`gauss.do`、`gamma.do`、`igauss.do`、`logit.do`、
  `nonlogit.do`、`overdis.do`、`poisson.do`、`negbin.do`、`alternate.do`、`unordered.do`、`ordered.do`、
  `quasi.do`、`cluster.do`、`bivariate.do`、`bayes.do`、`syn.do`），对应第 2、4–7、9–20、22 章。
  脚本在 [`books/hardin-hilbe-glm/`](../books/hardin-hilbe-glm/)，逐例报告见
  [`parity/PARITY.md`](../books/hardin-hilbe-glm/parity/PARITY.md)（156 ✅ · 5 ⚠️ · 7 ❌ · 3 🎲）。
- 复现数据：`read(...)` 来自 `books/hardin-hilbe-glm/glm4_data.py`（下载 `glme4.zip` 到
  `~/.cache/glm4-data`）；`data(...)` 来自 `hhsim.py`（书中模拟数据在 Python 中按书的设计重新抽取，
  Stata 读同一份 CSV）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.glm(family="inverse_gaussian")` 默认连接是 1/μ，不是典型连接 1/μ²；`link="power"` 又不能给指数，所以书中逆高斯典型连接模型无法拟合（x1 系数 0.1869 vs Stata 0.4825） | 算错的数值 | 7 |
| A2 | `sp.glm(..., weights_as="frequency")` 的 gamma 模型把 N 和 Pearson 离散度的自由度算成行数（123）而不是加权观测数（8,942），标准误是 Stata 的 9.1 倍（**主分支已修**） | 算错的标准误 | 6 |
| A3 | `sp.glm(family="negative_binomial")` 没有走到似然最大值：α 一致，但系数差 1.5%（white −0.127089 vs −0.129065），对数似然更低（−4797.47705 vs −4797.47660） | 优化未收敛（静默） | 13 |
| A4 | `sp.gologit` 的标准误在回归元尺度很大（price，美元）时差最多 0.2%（解析梯度的 Hessian 与 Stata 一致）（**主分支已修**） | 算错的标准误 | 16 |
| A5 | `sp.nbreg` 在高度离散的计数上（均值 57、最大 52,694）报 `LinAlgError: SVD did not converge` 直接崩溃；Stata `nbreg` 正常收敛（α 3.686） | 崩溃 | 14 |
| B1 | Gaussian GLM 的对数似然用 σ² = 离差/(N−k)，Stata 和 R `logLik` 用 离差/N（−321.467 vs −321.385）；主分支文档说"与 R glm 相同"，但 gaussian 和 gamma 都与 R 不同 | 约定差异，文档不符 | 5, 9 |
| C1 | 没有 log-log 连接（只能对 1−y 拟合 cloglog 再取负号） | 缺功能 | 10, 11 |
| C2 | GLM 负二项族不能固定 α（Stata `family(nbinomial 0.094)`），也没有负二项典型连接 | 缺功能 | 13 |
| C3 | `sp.glm` 没有 Tweedie 族，也不能自定义方差函数（书中 `binsq`）；没有线性约束 `constraints()` | 缺功能 | 12, 17 |
| C4 | 没有零截断计数模型（`tpoisson`/`tnbreg`）；`sp.hurdle` 的零部分不能用与计数部分不同的协变量 | 缺功能 | 14 |
| C5 | 没有广义 Poisson（`gpoisson`/`zigp`）、`gnbreg`、NB-P、Famoye、Waring、PIG、删失计数、heaped、`qcount`、负二项有限混合（`sp.fmm` 无 NB 族）、双变量计数模型 | 缺功能 | 14, 19, 22 |
| C6 | `sp.gee` 没有 `offset`/`exposure`（`xtpoisson, pa exposure()` 无法做）；没有 gamma 随机效应 Poisson（`xtpoisson, re`）；`sp.fepois` 需要可选的 pyfixest，`sp.ppmlhdfe` 不接受 offset | 缺功能 | 18 |
| C7 | 有序模型只有 logit/probit 连接（无 `oglm` 的 cloglog、loglog、cauchit），没有 continuation-ratio、Brant 检验 | 缺功能 | 16 |
| C8 | 小的接口限制：`sp.mlogit` 拒绝两类结果（Stata 可以，等于 logit）；`sp.mprobit` 拒绝两个备选；`sp.lrtest` 没有 `force`（ologit 对 mlogit 只能手算 2·Δll）；贝叶斯模型只有正态先验（书中 Cauchy 先验、flat 先验无法设定） | 不便 | 15, 20 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 14 条逐条处理完毕：7 条已修，1 条部分修复，3 条此前已修，3 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_glm.py`、`tests/test_book_dec08_count.py`、`tests/test_book_dec08_ldv.py` 和 `tests/test_book_dec08_multilevel_mcmc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。逆高斯族的默认连接改为典型连接 1/μ²（`"power(-2)"`），并能解析 `link="power(p)"`、`"power p"`、`"1/mu^2"`。书中数据 x1 0.48247（Stata .4825，原来 0.18688）；模拟数据与 R `inverse.gaussian()` 一致。`sp.gee`、`sp.gam` 共用同一张族表，逆高斯默认连接同样改变 |
| A2 | 此前已修 | 主分支频数权重的 gamma 模型 nobs 为 8942，_cons SE 4.6179e-5，与 Stata 一致 |
| A3 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。α 与 IRLS 交替迭代直到 α 稳定，并用解析 Newton 步细化。书中数据 white −0.129065，ll −4797.476603，与 Stata 一致。另一个原因是 NB 族把 log 标成了典型连接，导致按偏差停止并给出期望信息的 SE，现已改正；默认 SE 改为 OIM，`information="expected"` 可恢复 R `glm.nb` 的口径 |
| A4 | 此前已修 | 主分支 `sp.gologit` 的 SE 已与 Stata 一致（2:foreign SE 0.9039066） |
| A5 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nbreg` 的 NB2 内层迭代遇到使似然下降的步长就减半，α 的剖面也用上权重；仍发散时报 `NumericalInstability`，不再是 `LinAlgError`。书中数据（fmm_nb，7.5 万行）α 3.6861198159，Stata 3.68611981476 |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。对数似然改用 R 的离散度：Gaussian 用 离差/n（带先验权重时加 Σlog(w)/2），gamma 与逆高斯用 离差/Σw。书中数据 −321.385077，与 Stata 和 R 一致（原来 −321.46696）；AIC / BIC 随之改变 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `link="loglog"`，与 Stata `link(loglog)` 一致：_cons .481353003327645（SE .113749411834476），ll −216.507839708899 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `nb_alpha=`（固定 α）和 `link="nbinomial"`（负二项典型连接）。`family(nbinomial 0.5)` 的 x1 .330377261404234（SE .0719093801949338）、`link(nbinomial)` 的 _cons −.980656210651438 都与 Stata 一致 |
| C3 | 未做 | 新功能（Tweedie 族、自定义方差函数、线性约束），留待后续一轮 |
| C4 | 此前已修 | 主分支有 `sp.tpoisson` / `sp.tnbreg`，`sp.hurdle(zero=[...])` 可给零部分单独的协变量 |
| C5 | 未做 | 新功能（广义 Poisson、gnbreg、NB-P 等计数模型和 `sp.fmm` 的 NB 族），留待后续一轮 |
| C6 | 已修（StatsPAI 495cad4e2，未发布） | `sp.gee` 新增 `offset=` / `exposure=`，与 Stata `xtgee ..., exposure(e) corr(exch) vce(robust)`（b_x .34706159018）和 R `gee` 一致；`sp.ppmlhdfe` 新增 `offset=` / `exposure=`，四种 Stata `ppmlhdfe` 设定一致。gamma 随机效应 Poisson（`sp.xtpoisson`）和原生 `sp.fepois` 主分支已有 |
| C7 | 未做 | Brant 检验主分支已有（`result.brant_test()`）。有序模型的 cloglog / loglog / cauchit 连接和 continuation-ratio 是新功能，留待后续一轮 |
| C8 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.mprobit` 接受两个备选，与 Stata `mprobit` 一致（ll −44.349293372368）；`sp.lrtest(..., force=True)` 可比较不同类型的模型，ologit 对 mlogit 得 chi2 24.947504222302484、df 2，与 Stata `lrtest, force` 一致。`sp.mlogit` 两类结果和 `base_value=` 主分支已有。贝叶斯模型的非正态先验（Cauchy 等）是新功能，留待后续 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 逆高斯族的"典型连接"不是 1/μ²。** 书中 7.5 节，25,000 个逆高斯观测，典型连接 η = 1/μ²：
   ```python
   import statspai as sp
   from hhsim import data
   ig = data("igauss")
   fit = sp.glm("xig ~ x1 + x2", data=ig, family="inverse_gaussian")
   fit.model_info["link"]      # 'inverse'，即 1/μ
   fit.params["x1"]            # 0.1869
   ```
   Stata：`glm xig x1 x2, family(igaussian)` → x1 **0.4825**（默认连接 power(−2)，与 R `inverse.gaussian()` 的
   `1/mu^2` 相同）。StatsPAI 把 1/μ 当作典型连接；`link="power"` 不接受指数，也就无法手动指定 1/μ²。
   同一问题影响 7.6 节 `medpar1` 的典型连接模型（`ex7_6_canonical`）。主分支仍是 `inverse`。

2. **A2 gamma GLM 的频数权重按行计数**（主分支已修）。书中 6.2 节，汽车保险理赔：
   ```python
   claims = read("claims")
   fit = sp.glm("y ~ C(pa) + C(cg) + C(va)", data=claims, family="gamma",
                weights="number", weights_as="frequency", information="expected")
   fit.nobs   # 123；Stata e(N) = 8942
   ```
   Stata：`glm y i.pa i.cg i.va [fw=number], family(gamma) irls`。系数、离差、Pearson χ² 都一致，
   但 StatsPAI 的 N 和 Pearson 离散度的自由度用 123 行，标准误是 Stata 的 9.1 倍（常数项 SE
   4.2e-4 vs 4.62e-5）。主分支 `ffb11868d` 已修，记录备查。

3. **A3 负二项 GLM 没有走到最大值。** 书中 13.4 节：
   ```python
   medpar = read("medpar")
   g = sp.glm("los ~ hmo + white + type2 + type3", data=medpar, family="negative_binomial")
   g.diagnostics["NB alpha"]        # 0.445758（Stata 0.445757，一致）
   g.params["white"]                # -0.127089
   g.diagnostics["Log-Likelihood"]  # -4797.47705
   ```
   Stata：`glm los hmo white type2 type3, family(nbinomial ml)`（先 `nbreg` 求 α，再以 α 拟合 GLM），
   white **−0.129065**，对数似然 **−4797.47660**；`sp.nbreg` 本身与 Stata 完全一致。StatsPAI 的
   GLM 在 IRLS 轮次之间更新 α，停下时系数还没到给定 α 下的最优点（StatsPAI 的似然更低，说明不是
   约定差异）。10,000 个模拟观测上差距小一些（3e-4，`ex13_4_sim`）。主分支相同。

4. **A4 `sp.gologit` 标准误不准**（主分支已修）。书中 16.7 节：
   ```python
   auto = read("auto"); auto["headsize"] = (auto["headroom"] + .5).astype(int)
   auto.loc[auto.headsize == 5, "headsize"] = 4
   go = sp.gologit(auto, formula="headsize ~ foreign + mpg + price + displacement")
   go.std_errors["2:foreign"]   # 0.903742；Stata gologit2 0.903907
   ```
   系数一致；用解析梯度差分得到的 Hessian 给出 0.903907（与 Stata 相同）。主分支已给出 0.9039066，记录备查。
   部分比例优势模型（`npl(foreign)`）同样差 3e-4。

5. **A5 `sp.nbreg` 崩溃。** 书中 14.13 节，三个 NB2 分量混合的模拟计数（75,000 个，均值 57，最大 52,694）：
   ```python
   fnb = data("fmm_nb")
   sp.nbreg("yfmm ~ n1 + n2 + b1 + b2", data=fnb)
   # numpy.linalg.LinAlgError: SVD did not converge  (regression/count.py: pinv(info_conditional))
   ```
   Stata：`nbreg yfmm n1 n2 b1 b2` 正常收敛，α = 3.686，n1 0.3894（SE 0.00593）。statsmodels 在这组数据上
   也发散（α → ∞），但 StatsPAI 应当报告不收敛而不是抛出线性代数异常。主分支相同。

## B. 静默行为 / 约定差异

1. **B1 Gaussian 对数似然的方差。** 书中 5.9 节（对数正态，`beta` 数据）和 9.6 节（线性概率模型）：
   ```python
   fit = sp.glm("logbetap ~ ...", data=beta)    # 见 ch05_gaussian.py
   fit.diagnostics["Log-Likelihood"]           # -321.467
   ```
   Stata `glm ..., family(gaussian)`：**−321.385**，用 σ² = 离差/N（R `logLik.glm` 也是）。StatsPAI 用
   离差/(N−k)。主分支 `sp.glm` 的文档说对数似然在估计的离散度上计算"as R glm does"，但 R 的
   gaussian 和 gamma `logLik` 都用 离差/n（gamma 例子：StatsPAI −161.154，R 约定 −160.95）。
   系数、标准误、离差都一致；报告里两处 ⚠️ 即此原因，其余 Gaussian 拟合的相对差在 1e-4 以下。

## C. 缺功能

1. **C1 log-log 连接。** `link(loglog)`（第 10、11 章）：本仓库用 `link="cloglog"` 拟合 1−y 再把系数取负，
   结果与 Stata 一致，但用户需要知道这个技巧。
2. **C2 固定 α 的负二项 GLM、负二项典型连接**（`family(nbinomial 0.09414)`、`link(nbinomial)`，第 13 章 5 个模型）。
3. **C3 Tweedie 族、自定义方差函数（`binsq`，V(μ) = μ²(1−μ)²）、线性约束**（第 12 章 `constraints(1 2)` 用 offset 代替，第 17 章）。
4. **C4 零截断计数模型、hurdle 零部分的独立协变量。** 本仓库用 `sp.hurdle` 的计数部分得到 `tpoisson`
   的结果（似然可分离，数值与标准误都一致），用 `sp.hurdle` 计数部分加 `sp.logit` 得到零部分协变量
   不同的 hurdle 模型；但这需要用户知道似然可分离。
5. **C5 其他计数模型**：`gpoisson`、`zigp`、`gnbreg`、NB-P（`nbregp`）、Famoye、Waring、PIG（`pigreg`）、
   删失 Poisson/NB、heaped（`heapr`）、`qcount`、`fmm: nbreg`、Frank copula / Famoye / Marshall–Olkin
   双变量计数模型。
6. **C6 面板计数**：`sp.gee` 无 `offset`/`exposure`；无 gamma 随机效应 Poisson；`sp.fepois` 依赖可选的
   pyfixest（本仓库未装），`sp.ppmlhdfe` 不接受 offset——所以 `xtpoisson, fe exposure()` 只能用含船只
   虚拟变量的 Poisson GLM（系数和标准误与条件 FE 相同）。
7. **C7 有序模型**：无 `oglm` 的 cloglog / loglog / cauchit 连接，无 `ocratio`，无 Brant 检验。
8. **C8 小的接口限制**：
   - `sp.mlogit("death ~ ...", data=heart)` → `ValueError: mlogit requires J >= 3 categories, got 2`；Stata 允许（等于 logit）。
   - `sp.mprobit` 两个备选时拒绝并建议 `sp.probit`；Stata `mprobit` 给出 probit 系数 × √2（`probitparam` 给 probit 系数）。
   - `sp.lrtest(ologit_fit, mlogit_fit)` → `MethodIncompatibility: different models`；Stata 用 `lrtest, force`。拒绝本身合理，但没有 `force` 选项。
   - `sp.mlogit(base=)` 是排序后类别的位置（从 0 开始），不是类别的值；与 Stata `base(4)` 对应的是 `base=3`，容易用错。
   - `sp.bayes_regress` 只有正态先验：书中 flat 先验和 `logdensity()` 写的 Cauchy 先验无法设定（本仓库两边都用 N(0, 10000)）。

## 不是 StatsPAI 的问题

- **Stata `glm` 的默认收敛标准停得早**：逆高斯 log 连接的 OIM 标准误差 0.15%。Stata 端一律加
  `tolerance(1e-12) ltolerance(1e-14)`（IRLS 只能用 `ltolerance(1e-12)`；更紧会报 r(430)）。
- **Stata gamma / 逆高斯 `e(ll)` 是 φ = 1 的核**（`glim_v4.ado` todo==5 不用 φ），与 StatsPAI、R 的完整似然不可比；
  这两族只比较系数、标准误、离差、Pearson χ²。IRLS 拟合没有 `e(ll)`。
- **分数响应（`accident` 数据）的二项准似然常数**：Stata 保留 lnΓ(2) − lnΓ(y+1) − lnΓ(2−y)（−20.79），
  StatsPAI 用 Bernoulli 核（−28.58）。准似然的常数是约定，不比较；分组二项（`cbind`）同理。
- **numpy 小整数类型**：`pd.read_stata` 把 byte 列读成 int8，`np.log(int8)` 得到 float16（只有 3 位有效数字），
  一度让第 12 章 offset 模型差 2e-4。`glm4_data.read` 已把小整数列转成 int64。
- **Stata `import delimited` 默认 float、默认小写变量名**：一律加 `asdouble`、必要时 `case(preserve)`。
- **Stata 的 1M 行 Monte Carlo 循环**：`glm ... in 范围` 在 100 万行数据上每次约 18 秒；改为每次
  `use 文件 in 范围` 只读入该次的 1 万行。
