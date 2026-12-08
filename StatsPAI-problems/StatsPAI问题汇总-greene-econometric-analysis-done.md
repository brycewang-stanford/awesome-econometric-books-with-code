# StatsPAI 问题汇总 — Greene《Econometric Analysis》（第 8 版，2018）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新发行版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`5f4db8efc`），并用
  `PYTHONPATH=~/Documents/GitHub/StatsPAI/src` 在主分支上重跑有疑问的条目：A2 在主分支上已与 Stata 一致，
  B4、B6 主分支有了新参数 / 新字段（待发布），其余各条主分支上仍在。
- 范围：第 1–11、13、14、16–21 章（第 12、15 章没有单独脚本：第 12 章没有自己的数据例题，第 15 章能比较的自助法和随机效应 probit 分别在第 4、17 章）。Greene 不公开代码（书中计算用 NLOGIT），第 1、2、3、5 章对照
  Solomon Negash 的 R 复现，其余章节的设定按书中例题用 Greene 网页上的数据表自己写。脚本在
  [`books/greene-econometric-analysis/`](../books/greene-econometric-analysis/)，逐例报告见
  [`parity/PARITY.md`](../books/greene-econometric-analysis/parity/PARITY.md)（174 ✅ · 4 ⚠️ · 2 ❌ · 2 🎲，共 182 个结果）。
- 复现数据：`read(...)` 来自 `books/greene-econometric-analysis/gr_data.py`（Greene 网页上的 CSV，
  缓存在 `~/.cache/greene-data`），Stata 读 `gr_data.py` 写出的同一批 CSV。
- 结论：**算错的数值有 1 处还在**：`sp.xtfrontier(model="ti")` 的标准误（A1，最多差 27%）。
  `sp.heckman(method="mle")` 的标准误差 0.2%（A2），主分支已修好。其余是默认值 / 约定与 Stata 不同
  （都能在脚本里换算或改参数对上）和缺功能。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.xtfrontier(model="ti")` 的 OIM 标准误错：估计值、对数似然与 Stata 一致，标准误是 Stata 的 0.73–1.14 倍 | 算错的数值 | 19 |
| A2 | `sp.heckman(method="mle")` 的标准误差最多 0.2%（主分支已与 Stata 一致，待发布） | 算错的数值（已修待发布） | 19 |
| B1 | `sp.fepois(vcov="iid")` 乘了 fixest 的小样本因子 (n−1)/(n−G−k)，比 `xtpoisson, fe` 大 13%；关掉它的 `ssc=` 要装 pyfixest | 默认值不同 | 18 |
| B2 | `sp.iv`（2SLS、LIML、GMM）默认用 n−K（= `ivregress ..., small`），Stata 默认用 n；能切换的 `small=False` 不在函数签名和 docstring 里 | 默认值不同 / 文档 | 8、13 |
| B3 | `sp.estat(r, "hettest")` 默认用全部回归元、Koenker 版本，Stata `estat hettest` 默认用拟合值、正态版本；`rhs=True` 对 hettest 被静默忽略 | 默认值不同 | 9 |
| B4 | `sp.mlogit(base=)` 是位置（从 0 数），不是 Stata `baseoutcome()` 的取值（主分支加了 `base_value=`） | 接口不一致 | 18 |
| B5 | between 估计（`sp.panel(method="be")`）的 `nobs` 是组数 595，Stata `e(N)` 是 4,165 个观测 | 接口不一致 | 11 |
| B6 | `sp.nlogit` 的 `nobs` 是决策者数 210，Stata `e(N)` 是 840 行（主分支 `model_info` 加了 `n_cases`、`n_rows`） | 接口不一致 | 18 |
| C1 | `sp.sureg` 不能加跨方程约束，Greene 10.3 节的超越对数成本份额方程组做不了 | 缺功能 | 10 |
| C2 | `sp.xtabond` 的差分 GMM 不能带常数项（`constant=True` 报 `NotImplementedError`），Stata `xtabond` 默认带 | 缺功能 | 13 |
| C3 | `sp.heckman(method="twostep")` 不报告第一步 probit 的系数和标准误 | 缺功能 | 19 |
| C4 | 没有非嵌套检验（Davidson–MacKinnon J 检验、Cox 检验，Stata `nnest`）和偏相关系数（Stata `pcorr`） | 缺功能 | 3、5 |
| D1 | `sp.panel_probit(method="re")` 很慢：27,326 个观测、12 个积分点约 15 分钟，Stata `xtprobit, re` 7.2 秒；结果的 `params` 里没有 σ_u / ρ | 性能 / 不便 | 17 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 17 条逐条处理完毕：5 条已修，3 条已补文档，7 条此前已修，1 条不是问题，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_frontier_panel.py`、`tests/test_book_dec08_nls_misc.py`、`tests/test_book_dec08_infer_misc.py` 和 `tests/test_book_dec08_ts_var.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.frontier` / `sp.xtfrontier` 的 Hessian 改为按曲率缩放的 Richardson 差分，Newton 收尾改用 4 点梯度。railroad 的 ti 成本模型 SE _cons .483058、LNQP .021435、LNQF .005418、LNPL .035339、LNPK .017879，与 Stata `xtfrontier ..., ti cost` 一致（原来 .551572 / .017387 / .005635 / .025691 / .016263） |
| A2 | 此前已修 | 主分支 `sp.heckman(method="mle")` 的 SE 已与 Stata 一致（select:WA2 SE 6.680452e-04） |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | 原生 `sp.fepois` 现在自己实现 fixest 的 ssc 规则，不装 pyfixest 也能用 `ssc=`，10 种参数组合与 R fixest 0.14 一致。新增预设 `sp.ssc("xtpoisson")`，等于 Stata `xtpoisson, fe` 的口径。默认因子不变 |
| B2 | 已补文档（StatsPAI 495cad4e2，未发布） | `sp.iv` 的模块 docstring 和 `_dispatch` 的 docstring 写明了 `small=`、`robust` / `vce`、`cluster` 和 `weights_as`。`small` 进函数签名属代码改动，留待后续 |
| B3 | 已修（StatsPAI 495cad4e2，未发布） | `rhs=True` 配 hettest 时等于 `variables="rhs"`，与其他 `variables=` 同用或用在 reset / hettest / all 以外的检验时报错。默认不变；Stata 默认写法是 `variables="fitted", version="normal"`，得 1.81247465570246。`estat hettest, rhs` 的 5.19776293159003、`, rhs iid` 的 3.89255838665916 也一致 |
| B4 | 此前已修 | 主分支有 `base_value=`，按取值指定基准类；`base=` 给了不合适的值时报错并指向 `base_value=` |
| B5 | 已补文档（StatsPAI 495cad4e2，未发布） | `nobs` 不变。`method="be"` 的 `summary()` 现在注明 nobs 是组数、Stata `e(N)` 是观测数，并指向 `model_info["n_rows"]` / `["n_groups"]`，docstring 同样写明。是否改 `nobs` 留给负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| B6 | 此前已修 | 主分支 `model_info` 有 `n_cases`（210）和 `n_rows`（840）。`nobs` 保持决策者数，不改 |
| C1 | 此前已修 | 主分支 `sp.sureg(constraints=["[eq1]x = [eq2]x"])` 可加跨方程约束，Hayashi 份额方程组的 gamma33 .15938749（SE .02318041），与 Stata 一致 |
| C2 | 未做 | 新功能，留待后续。差分 GMM 带常数项需要额外的水平矩条件，目前 `constant=True` 只能配 `method="system"` |
| C3 | 不是问题 | 1.39.0 起 `model_info["selection_equation"]` 就有第一步 probit 的系数、SE、z、p，`summary()` 也会打印；只是不在 `params` 里 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | 非嵌套检验 `sp.nnest`（J 与 Cox）主分支已有。本轮新增 `sp.pcorr`，与 Stata 18 `pcorr y a b c` 一致到 1e-10：偏相关 .565230644390707，半偏相关 .557071470096172 |
| D1 | 此前已修 | 主分支 27,326 个观测、12 个积分点约 1.5 s（ghermite）/ 2.5 s（mvaghermite），AGE .02015161。`/lnsig2u` 和 SE 在 `model_info`，不放进 `params` |
| D2 | 已补文档（StatsPAI 495cad4e2，未发布） | 各模型辅助参数的名称已核对（tobit `sigma`、truncreg `ln_sigma`、biprobit `rho`、survreg weibull `log(sigma)`），与 Stata `/athrho`、`/sigma`、`/ln_p` 的换算表已写进 `docs/guides/stata_defaults.md` |
| D3 | 此前已修 | 主分支 `sp.zinb` 在该极大值处 converged 为 True（ll −9576.22486），`xtlogit, fe` 的 HHNINC SE 1.58878e-05，与 Stata 相对差 1e-12 |
| D4 | 此前已修 | 主分支 `sp.johansen` 的 docstring 已写明 `lags=` 等于 Stata `vecrank, lags(p)` 减 1、`ca.jo(K = lags + 1)` |
| D5 | 已修（StatsPAI 495cad4e2，未发布） | `CointegrationResult.statistic` 可用，Engle–Granger 返回一个数，Johansen 返回数组 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.xtfrontier(model="ti")` 的标准误错（1.47.0 和主分支都在）。** Greene 第 19 章，瑞士铁路
   50 家公司 605 个观测的成本前沿，时间不变的半正态无效率（Pitt–Lee）：
   ```python
   import statspai as sp
   from gr_data import read            # books/greene-econometric-analysis/gr_data.py
   rail = read("F19.1")
   fr = sp.xtfrontier(rail, "LNCT", ["LNQP", "LNQF", "LNPL", "LNPK"], id="RAILROAD", time="YEAR",
                      model="ti", cost=True)
   fr.std_errors
   ```
   Stata：
   ```stata
   xtset RAILROAD YEAR
   constraint 2 [mu]_cons = 0          // 半正态：截断正态的 mu 固定为 0
   xtfrontier LNCT LNQP LNQF LNPL LNPK, ti cost constraints(2)
   ```
   两边的估计值一致到 3e-6，对数似然都是 524.79109，标准误却差很多：

   | 项 | StatsPAI | Stata | 比值 |
   |---|--:|--:|--:|
   | LNQP | 0.017387 | 0.021435 | 0.81 |
   | LNQF | 0.005635 | 0.005418 | 1.04 |
   | LNPL | 0.025691 | 0.035339 | 0.73 |
   | LNPK | 0.016263 | 0.017879 | 0.91 |
   | _cons | 0.551572 | 0.483058 | 1.14 |

   谁对：我在 Python 里独立写了同一个 Pitt–Lee 对数似然（对数似然 524.7910857400，与两边相同），
   用相对步长 1e-4·max(|θ|, 1) 的中心差分算 Hessian，标准误是 0.021435、0.005418、0.035339、0.017878、
   0.483030，与 Stata 一致；步长放大到 1e-3 时就偏到 0.020466、0.005336、0.034082、0.017825、0.427581。
   疑似原因：`frontier/_core.py` 的 `richardson_hessian` 用绝对步长 1e-3（另一半用 2e-3），对这个模型太大
   （σ_v = 0.079，对数似然在 β 方向上的曲率很大），Richardson 外推消不掉这么大的截断误差。建议用与参数
   尺度相关的小步长（如 1e-4·max(|θ|, 1)），或者解析梯度 + 复步长 / 中心差分的 Hessian（`sp.heckman` 主分支
   那条路径）。截面 `sp.frontier` 和其他面板模型（`tvd`、`bc95` 等）用同一个函数，值得一并检查。

2. **A2 `sp.heckman(method="mle")` 的标准误差 0.2%（主分支已修）。** Mroz 数据的工资方程加参与方程：
   ```python
   hm = sp.heckman(mroz, "lnw", ["AX", "AX2", "WE", "CIT"], select="LFP",
                   z=["WA", "WA2", "FAMINC10", "WE", "KIDS"], method="mle")
   hm.std_errors["select:WA2"]          # 1.47.0：6.69219e-04
   ```
   Stata：`heckman lnw AX AX2 WE CIT, select(LFP = WA WA2 FAMINC10 WE KIDS)`，WA2 的标准误 6.68045e-04；
   最大相对差 1.8e-3（/athrho：0.127076 对 0.126868）。估计值和对数似然（−911.6669）一致到 2e-7。
   独立的有限差分 Hessian 给 6.68066e-04，与 Stata 一致。用主分支重跑得 6.680451e-04，与 Stata 相同，
   发布后这个 ⚠️ 会变 ✅。

## B. 默认值 / 约定与 Stata 不同

1. **B1 `sp.fepois(vcov="iid")` 的小样本因子。** 德国健康数据的条件（固定效应）Poisson：
   ```python
   fe = sp.fepois("DOCVIS ~ AGE + HHNINC + HHKIDS | ID", data=gh, vcov="iid")
   ```
   Stata：`xtset ID YEAR`，`xtpoisson DOCVIS AGE HHNINC HHKIDS, fe`。系数一致到 6e-11，三个标准误都是
   Stata 的 1.131589 倍（AGE：0.0016262 对 0.0014371）。1.131589² = (n−1)/(n−G−k)，n = 23,653、
   G = 5,179（去掉单例和全零个体后）、k = 3：这是 fixest 默认的 `ssc`，固定效应计入自由度。条件 Poisson
   的 MLE（`xtpoisson, fe`、R `pglm`、Stata `ppmlhdfe` 的 `vce(ols)`）都不做这个调整。
   想关掉时 `ssc={"k_adj": False}` 或 `sp.ssc(...)` 都报 `MissingDependencyError: pyfixest is required`，
   哪怕估计走的是 StatsPAI 自己的 native 后端。本书在脚本里乘回 √((n−G−k)/(n−1))。
   建议 native 后端自己支持 `ssc=`，或者 Poisson 的 `iid` 不乘这个因子（与 `xtpoisson` 一致），至少在
   文档里写明。

2. **B2 IV 标准误的默认约定。** `sp.iv`（2SLS、LIML、GMM）的标准误默认用 n−K、t 分布，等于 Stata
   `ivregress ..., small`；Stata 默认（不加 `small`）用 n、z 分布。`sp.iv(..., small=False)` 能得到 Stata 默认的
   数字（`regression/iv.py` 的 `_apply_small`），但这个参数从 `**kwargs` 传进去，`inspect.signature(sp.iv)`
   只有 `formula, data, method, augmented_diagnostics, missing, kwargs`，`sp.iv.__doc__` 里也没有 "small"；
   本书没发现它，是在 Stata 端加 `small` 对上的。建议把 `small=` 写进签名和 docstring，并在迁移表里写明
   默认与 `ivregress` 不同。

3. **B3 `estat hettest` 的默认值。** Stata `estat hettest` 默认用拟合值、正态（非 Koenker）版本；
   `sp.estat(r, "hettest")` 默认用全部回归元、Koenker（iid）版本，数字完全不同。要对上得写
   `sp.estat(r, "hettest", variables="fitted", version="normal")`。另外 `rhs=True`（Stata `estat hettest, rhs`
   的写法）对 hettest 不起作用也不报错。建议默认值与 Stata 一致，或者至少对未知参数报错。

4. **B4 `sp.mlogit(base=)` 是位置。** 出行方式 1–4（4 = 汽车）：Stata `mlogit mode HINC PSIZE, baseoutcome(4)`；
   StatsPAI 要写 `base=3`（第 4 个类别，从 0 数），`base=4` 报错。主分支加了 `base_value=4`，待发布。

5. **B5 between 估计的 `nobs`。** Cornwell–Rupert 工资数据，595 人 × 7 年：`sp.panel(..., method="be")`
   的系数和标准误与 `xtreg, be` 一致，`nobs` 却是 595（个体均值的个数）；Stata `e(N)` = 4,165、
   `e(N_g)` = 595。建议 `nobs` 报告观测数，组数另放 `n_groups`，与 `fe` / `re` 一致。

6. **B6 `sp.nlogit` 的 `nobs`。** 出行方式数据 210 人 × 4 种方式：`sp.nlogit(...).nobs` 是 210，Stata
   `nlogit` 的 `e(N)` 是 840（长数据行数），`e(N_case)` 才是 210。主分支 `model_info` 有了 `n_cases`、`n_rows`。
   估计值、标准误、对数似然在 Stata 收紧收敛标准后一致到 1e-7（见"不是 StatsPAI 的问题"）。

## C. 缺功能

1. **C1 `sp.sureg` 不能加约束。** Greene 10.3 节的超越对数成本函数：三个份额方程要施加对称性和跨方程
   约束（Stata `constraint` + `sureg ..., constraints()`；R `systemfit(restrict.matrix=)`）。`sp.sureg` 没有
   `constraints=` 参数（主分支也没有），本书没做这个例子。

2. **C2 差分 GMM 不能带常数项。** Stata `xtabond y x, lags(1)` 默认在差分方程里带一个常数（对应水平方程的
   线性时间趋势）；`sp.xtabond(..., constant=True)` 在差分 GMM 下报 `NotImplementedError`。本书只能在 Stata
   端加 `noconstant`，加了以后两边一致（一步、稳健、两步三种都 ✅）。

3. **C3 Heckman 两步法不报告第一步。** Stata `heckman ..., twostep` 同时报告选择方程（probit）的系数和标准误；
   `sp.heckman(method="twostep")` 只有结果方程和 λ（IMR），第一步要另跑 `sp.probit`。

4. **C4 非嵌套检验和偏相关。** Greene 第 5 章用 Davidson–MacKinnon J 检验比较两个不嵌套的消费函数；
   StatsPAI 没有 `nnest` / J 检验 / Cox 检验，本书把对方模型的拟合值加进回归手工做。第 3 章的偏相关系数
   （Stata `pcorr`）也只能用 t/√(t² + df) 手算（StatsPAI 只有 `partial_corr_pvalue`）。

## D. 性能和不便（不影响数值）

1. **D1 随机效应 probit 慢。** 德国健康数据 27,326 个观测、7,293 个人：
   ```python
   sp.panel_probit(gh, "DOCTOR", ["AGE", "EDUC", "HHNINC", "HHKIDS", "MARRIED"], id="ID", time="YEAR",
                   method="re", n_quadrature=12)
   ```
   在本机（8 核，同时有其他任务）约 15 分钟；Stata `xtprobit DOCTOR ..., re intmethod(ghermite) intpoints(12)`
   在同一台机器上 7.2 秒。系数与 Stata 一致（AGE 0.0201516）；但两次运行同一脚本，一次与 Stata 一致到 1e-8，另一次估计值差 3e-6、标准误差 1.1e-4（⚠️），停止点随运行略有不同（机器负载不同，疑似多线程求和顺序或收敛判据偏松）。另外结果的 `params` 里没有 Stata 报告的
   `/lnsig2u`（σ_u、ρ 只在 `model_info` 里），与 Stata 逐项对照时要另取。
2. `sp.biprobit` 报告 ρ，Stata 估计的是 atanh(ρ)（`/athrho`），对照时要自己换算 atanh(ρ) 和 se/(1−ρ²)。
   `sp.tobit` 报告 σ（Stata 报告 σ²）、`sp.truncreg` 报告 ln σ（Stata 报告 σ）、`sp.streg` 的 Weibull 报告
   σ = 1/p（Stata 报告 ln p），都要换算，各模型不统一。
3. `sp.zinb` 在与 Stata 相同的极大值处（对数似然 −9576.2249，估计值一致到 3e-5）报
   `model_info["converged"] = False`；收入（HHNINC，以马克计，系数 1e-4 量级）的标准误差 2.6e-4。
   可能是收敛判据没有按参数尺度缩放。
   `sp.panel_logit(method="fe")`（条件 logit，16,312 个观测）也一样：估计值一致到 2e-10，其他标准误一致到 4e-5，
   只有 HHNINC（系数 −5e-6）的标准误比 Stata `xtlogit, fe` 大 2.9e-4。两处都是量纲很小的系数，
   疑似数值 Hessian 的步长没有按参数尺度取。
4. `sp.johansen(lags=)` 数的是误差修正形式里滞后差分的阶数，等于 Stata `vecrank, lags()` 减 1
   （`lags=1` ↔ `lags(2)`）；两边一致，但 Stata 用户很容易写错，文档里值得写一句。
5. `sp.engle_granger` 的结果没有 `statistic` 属性（统计量在 `test_stats`），而 `sp.unitroot` 的结果用
   `statistic`；同一类检验的字段名不统一。

## 不是 StatsPAI 的问题

- **NIST Filippelli 数据（第 4 章，表 F4.5）**：Stata `regress Y X X2 ... X10` 认为 X2、X4 共线并删掉；StatsPAI 给出
  NIST 认证的 15 位数值（b0 = −1467.48961422980）。本书的 Stata 参照改用 Mata 的 QR 分解求最小二乘解。
- **嵌套 logit**：Stata `nlogit` 用默认收敛标准时停得早（对数似然 −194.94394418，GC 系数 −0.0150720）；
  StatsPAI 达到 −194.94393944（GC −0.0150637）。Stata 加 `tolerance(1e-10) nrtolerance(1e-9)` 后与
  StatsPAI 一致到 1e-7。FLY 巢只有一个选项，它的 τ 不可识别，Stata 端约束为 1。
- **Cochrane–Orcutt**：Stata `prais ..., corc` 迭代版在这批数据上不收敛，本书用 `twostep`。
- **Arellano–Bond 的 Sargan 统计量**：Stata `estat sargan` 不留 `r()`，只能从 `e(sargan)` 取。
- **零膨胀负二项**：膨胀方程里放教育、子女或性别时，某个膨胀系数在 Stata 和 StatsPAI 里都跑向 ±∞
  （停在不同的地方），这是数据的问题；本书的膨胀方程只用年龄和收入。
- 仓库工具 `tools/compare.py` 把名为 `rho` 的项当作辅助参数跳过；CES 生产函数的参数因此改用 Stata 的名字
  （`b0__cons` 等）。
- 混合 logit（第 18 章，表 F18.4）：`sp.mixlogit` 与 Stata 的模拟抽样不同，模拟似然的结果不能逐位比较，
  本书没有比较。
