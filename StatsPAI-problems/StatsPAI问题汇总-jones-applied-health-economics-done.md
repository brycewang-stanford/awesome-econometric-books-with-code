# StatsPAI 问题汇总 — Jones, Rice, Bago d'Uva & Balia《Applied Health Economics》（第 2 版，2012）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：A3（`sp.clogit` 组内多个
  正结果）在主分支上已修，下面注明；其余各条在主分支上仍然存在（逐条用
  `PYTHONPATH=~/Documents/GitHub/StatsPAI/src` 重跑过）。
- 范围：作者的 do-file（York HEDG 网站发布）第 2、3 + 12、5、6、7、8、9、10 章；第 4 章（SHARE）和
  第 11 章（ECHP）数据不公开，不在范围内。脚本在
  [`books/jones-applied-health-economics/`](../books/jones-applied-health-economics/)，逐例报告见
  [`parity/PARITY.md`](../books/jones-applied-health-economics/parity/PARITY.md)（168 个结果：151 ✅ · 6 ⚠️ · 11 ❌）。
- 复现数据：`read(...)` 来自 `books/jones-applied-health-economics/ahe_data.py`（下载到
  `~/.cache/ahe-data`）；第 9、10 章的样本和变量由 `ahe_panel.py` 的 `panel()` 构造（与
  `stata/ah_panel_setup.do` 相同）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.glm(family="gamma", link="sqrt")` 在书中医疗费用数据上发散（截距 3.1e11），只给一个 `IRLS did not converge` 警告就返回结果；Stata `glm, link(power 0.5) f(gamma)` 收敛到 _cons 61.70 | 优化未收敛 | 3, 12 |
| A2 | `sp.panel(method="re")` 的 σ_u：组均值恒为 0 的离差回归元在 between 回归里仍计入自由度，σ_u 0.39478 vs Stata 0.39353，标准误差 1.3% | 算错的标准误 | 8 |
| A3 | `sp.clogit` 在一组内有多个 y=1 时用的是"选择模型"似然（每组只选一个），不是 Stata 的精确条件似然；面板固定效应 logit（widowed −0.633 vs Stata −0.315）全错（**主分支已修**） | 算错的数值 | 9 |
| A4 | `sp.xthtaylor(method="amacurdy")` 与 Stata `xthtaylor, amacurdy` 系数差最多 0.15%（age 0.050228 vs 0.050191），方差分量相同；原因未查明 | 数值不一致 | 8 |
| A5 | `sp.panel_probit(n_quadrature=24)` 在 BHPS 平衡面板（48,560 观测、22 个回归元）上一次拟合超过 60 分钟未结束，Stata `xtprobit, intp(24)` 几分钟；不接受公式，`sp.margins` 也就无法给因子变量模型的 `predict(pu0)` 平均偏效应 | 太慢 / 缺接口 | 9, 10 |
| B1 | `sp.nls` 的参数默认初值是 1（Stata `nl` 是 0）；指数均值模型 `exp({b1}*age + …)` 在初值 1 处溢出，报错却说"Jacobian 秩亏，某个参数不可识别" | 约定差异，报错误导 | 3 |
| C1 | 没有多元 probit（`mvprobit`，3 个以上方程，GHK 模拟似然）；只有两方程的 `sp.biprobit` 和贝叶斯 `sp.bayes_mvprobit` | 缺功能 | 5 |
| C2 | 没有广义 gamma 回归（`gengam2`、`streg, d(ggamma)`），没有扩展估计方程（EEE，`pglm`），`sp.fmm` 没有 gamma 分量 | 缺功能 | 3, 12 |
| C3 | `sp.survreg` 没有 Gompertz 分布，也没有进入时间（延迟进入，`stset …, enter()`） | 缺功能 | 6 |
| C4 | 没有随机效应 cloglog（`xtcloglog, re`），没有离散时间比例风险加 gamma / 离散混合异质性（`pgmhaz8`、`hshaz`） | 缺功能 | 7 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 10 条逐条处理完毕：5 条已修，1 条此前已修，4 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_glm.py`、`tests/test_book_dec08_frontier_panel.py`、`tests/test_book_dec08_nls_misc.py` 和 `tests/test_book_dec08_survival.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。IRLS 遇到使线性预测或均值越出有效范围、或偏差非有限的步长时减半，与 R `glm.fit` 相同；第一步向常数均值拟合回退；减半无效时报 `ConvergenceFailure`。书中数据截距 61.703285，与 Stata 61.70329 一致（原来 3.1e11） |
| A2 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.panel(method="re")` 的 Swamy–Arora 改用缩放后的秩判断，组均值恒为 0 的离差列不再计入自由度。辅助 RE 模型 M2 SE .0050642、D2 .0020880，与 Stata 一致（原来 .0051316 / .0020814） |
| A3 | 此前已修 | 主分支 `sp.clogit` 用精确条件似然，widowed −0.3154142，N 18715，与 Stata 一致 |
| A4 | 未做 | 原因还没查明，留待后续一轮。age 0.050228、covmem 0.079302 与之前相同 |
| A5 | 已修（StatsPAI 495cad4e2，未发布） | 速度主分支已解决（48,540 个观测、24 个积分点约 5.8 s，与 Stata 一致）。本轮新增 `sp.panel_probit(formula=)`（支持 `C()` 因子），`sp.margins` 在 `panel_probit` 之后就是 Stata `predict(pu0)` 的尺度：x .216891218820961（SE .0244252891503512）、1.g .126333489458437、2.g .276441817013183，与 Stata `xtprobit` + `margins, dydx(*) predict(pu0)` 一致。负责人决定（2026-12-08）：`sp.margins(predict="pu0")` 也接受，等于默认刻度（StatsPAI 63d38f67f，未发布） |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | 默认初值仍是 1（有文档）。新增标量写法 `start=0`，把所有参数设为 0（Stata `nl` 的默认）；初值处 SSR 溢出时报错改说溢出并建议 `start=0`，不再说“不可识别”。书中数据 `start=0` 时 `_cons` 9.018719 |
| C1 | 未做 | 新功能（三方程以上的多元 probit），留待后续一轮 |
| C2 | 未做 | 新功能（广义 gamma、EEE、`sp.fmm` 的 gamma 分量），留待后续一轮 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | Gompertz 主分支已有。本轮新增延迟进入：`sp.survreg(start=)` 和 `Surv(start, stop, event)` 公式，似然除以 S(start)。对 `stset ..., enter(time t0)` + `streg`：五种分布的 e(ll) 差 ≤ 1e-10，例如 weibull −40.0115856670028 |
| C4 | 未做 | 随机效应 cloglog 主分支已有 `sp.mecloglog`。`pgmhaz8`、`hshaz` 是新功能，留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值 / 未收敛

1. **A1 平方根连接的 gamma GLM 发散。** 书中 3.5 节，2,955 个正医疗费用：
   ```python
   import statspai as sp
   from ahe_data import read
   d = read("ch3"); d = d[d.totexp != 0]
   r = sp.glm("totexp ~ age + female + income + suppins + phylim + actlim + totchr", d,
              family="gamma", link="sqrt", robust="robust")
   r.params["Intercept"], r.model_info["converged"]   # 3.116e11, False
   ```
   Stata：`glm totexp $xvars, link(power 0.5) family(gamma) vce(robust)` → _cons **61.70329**
   (SE 13.91044)，age −0.16386。`information="expected"`、`link="power"`、`maxiter=1000, tol=1e-12`
   都不收敛；只有一个 `IRLS did not converge after 100 iterations. Last deviance change: 0.00e+00`
   警告，结果照常返回。同一数据上 log 连接的 gamma、Gaussian、Poisson GLM 都与 Stata 一致（到 Stata
   默认收敛容差）。原因未查（可能是 IRLS 在 √ 连接下没有步长控制）；主分支结果相同。第 12 章该模型的链接检验、Hosmer–Lemeshow 检验和 100 折交叉验证因此都无法计算。

2. **A2 随机效应 σ_u 的 between 回归自由度**（第 8 章 `hausman_alt.do` 的辅助回归）：
   ```python
   aux = sp.panel(d, "lwage ~ " + " + ".join(M + D), entity="pid", time="wavenum", method="re")
   aux.model_info["sigma_u"]   # 0.39478；Stata xtreg, re: 0.39353
   ```
   其中 D 是个体离差（组内均值为 0），在 between 回归里全为 0，Stata 去掉它们再算 between 残差方差的
   自由度；StatsPAI 仍按回归元总数扣自由度。系数一致（2e-10），标准误差最多 1.3%，以此为基础的
   稳健 Hausman 统计量也随之不同（`sec8_3_hausman_alt`）。主分支（含"between 回归里共线回归元被省略"
   的修复）结果相同。

3. **A3 `sp.clogit` 组内多个正结果**（主分支已修）。书中 9.3 节，面板固定效应 logit：
   ```python
   from ahe_panel import panel, XV
   d = panel(XV); s = d[d.insampm == 1]
   sp.clogit("y ~ " + " + ".join(XV), s, group="pid").params["widowed"]   # -0.6332
   ```
   Stata：`clogit y $xvars, group(pid)` → widowed **−0.31542**，prof −0.66929，N 18,715（7,640 个结果
   不变的组被去掉）。1.47.0 的 `sp.clogit` 按"每组选一个"的似然计算，组内有多个 y=1 时就错了，
   `nobs` 也报 63,918。主分支 `[Unreleased]` 已改为精确条件似然（CHANGELOG 第 754 行）。用主分支重跑：widowed −0.315414（SE 0.159959）、prof −0.669292，N 18,715，与 Stata 一致。

4. **A4 Amemiya–MaCurdy 估计量**（第 8 章）：
   ```python
   sp.xthtaylor(f, d, id="pid", time="wavenum", endog=[...], method="amacurdy")
   ```
   与 Stata `xthtaylor …, endog(...) amacurdy` 方差分量相同（σ_u 0.86751），系数差最多 0.15%
   （age 0.050228 vs 0.050191，covmem 0.079302 vs 0.079359）。用 numpy 按几种工具变量集合（每期的外生
   时变变量、它们的离差，去掉年份虚拟变量）重算都复现 StatsPAI 而不是 Stata；CHANGELOG 也提到
   `method="am"` 的工具集与 plm 不同。原因未查明，记录备查。主分支结果相同。

5. **A5 随机效应 probit 太慢，且无法求 pu0 边际效应。** 书中第 9 章 9 个、第 10 章 6 个 `xtprobit`：
   ```python
   bal = d[d.allwavesm == 1]   # 48,560 观测，6,070 人
   sp.panel_probit(bal, "y", XV, id="pid", time="wavenum", n_quadrature=24)
   ```
   1.47.0 上这一次拟合运行 67 分钟（32 CPU 分钟；机器同时有别的任务）仍未结束，只好中止。
   Stata `xtprobit y $xvars if allwavesm==1, intp(24)` 只需几分钟（male −0.13753，_cons −2.74173；
   `intmethod(ghermite)`：male −0.12163，_cons −2.58417）。另外 `sp.panel_probit` 只接受 `y`/`x` 列表，
   不接受公式，所以 `i.male … c.age#c.age` 的因子变量模型和 `margins, dydx(*) predict(pu0)` 都做不了。
   这两章的随机效应 probit 因此没有移植（Stata 命令保留在 do-file 中注释掉）。主分支把默认积分改成了
   自适应 Gauss–Hermite（与 Stata 默认一致），速度问题未见改动。

## B. 静默行为 / 约定差异

1. **B1 `sp.nls` 默认初值 1。** 书中 3.4 节指数条件均值的非线性最小二乘：
   ```python
   sp.nls("y ~ exp({age}*age + {female}*female + ... + {_cons})", d, vce="robust")
   # NumericalInstability: the Jacobian is rank deficient at the estimate: some parameter is not identified
   ```
   Stata `nl (y = exp({xb: $xvars one}))` 从 0 出发收敛。StatsPAI 的参数没给初值时取 1.0
   （`nls.py` 第 676 行），`exp(age + income + …)` 溢出，报错却说参数不可识别。传 `start=dict.fromkeys(names, 0.0)`
   后系数和稳健标准误与 Stata 一致（`vce="robust"` = HC1）。建议默认 0（与 Stata 相同），或在溢出时给出
   "换初值"的提示。

## C. 缺功能

1. **C1 多元 probit。** 第 5 章表 5.3–5.4：死亡、健康自评、吸烟、饮酒四个方程的 `mvprobit`（GHK 模拟
   似然）及其似然比检验、`APE_mvprobit.do`。StatsPAI 只有两方程 `sp.biprobit`。
2. **C2 费用模型。** 第 3 / 12 章：`gengam2`（同方差、异方差广义 gamma）、`pglm`（扩展估计方程）、
   `fmm …, mixtureof(gamma)`（两分量 gamma 混合）都没有对应。
3. **C3 参数生存模型。** 第 6 章：Gompertz（表 6.7–6.9）；寿命模型需要延迟进入
   （`stset lifespan, failure(death) enter(age)`），`sp.survreg` 没有进入时间参数（`sp.kaplan_meier` 有
   `start=`）。
4. **C4 离散时间风险模型。** 第 7 章：`xtcloglog, re`、Jenkins 的 `pgmhaz8`（gamma 异质性）和 `hshaz`
   （离散混合异质性）。

## 不是 StatsPAI 的问题

- 书第 10 章第一个 Verbeek–Nijman 检验（`probit y $xvard Ti`）用了动态模型的回归元 `$xvard`，其余静态
  检验用 `$xvars`。照书复现，两边一致。
- 书第 3 章 GLM 的链接检验 `lnktglm` 对 Gaussian 族的模型也按书中写法重拟合；Stata `glm` 默认收敛容差
  较松（`ltolerance(1e-6)`），所以 log-gamma、log-normal GLM 的第 12 章统计量差到 6e-4：用
  `ltolerance(1e-14) tolerance(1e-12)` 重跑，Stata 的 _cons（8.37466、9.018719）就与 `sp.glm` 相同。
  `nl` 的交叉验证同理（差 2e-4）。均值预测误差按构造为 0（OLS、Poisson 得分），两边都是 1e-7 以下的
  数值噪声，PARITY 中记为 ❌ 但不是问题。
- `dprobit`（书中第 9 章）自 Stata 11 起已废弃，改用 `margins, dydx(*)`；`gengam2`、`pglm`、`fmm`
  （旧版）、`mvprobit`、`pgmhaz8`、`hshaz` 是用户写的 Stata 命令。
- 第 7 章书中变量名 `civlocgov` 在数据里叫 `civlocgov0`，Stata 靠变量名缩写接受了它。
- 平衡面板里 `armed != 0` 完美预测 y=0：Stata 去掉 armed 和 20 个观测，Python 端照做。
- 仓库 `tools/compare.py` 只收 `sec<章>_<节>…` 形式的编号，第 12 章的结果因此记为 `sec12_1_*`（样本内）和
  `sec12_2_*`（交叉验证）。
