# StatsPAI 问题汇总 — Baltagi《Econometric Analysis of Panel Data》（第 6 版，2021）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  另用 StatsPAI 主分支源码（`5f4db8efc`，2026-12-08）在临时环境里重跑了全部章节：
  `CHANGELOG.md` `[Unreleased]` 中“`sp.panel_fgls` correlation names and `panels="correlated"`”与
  “random-effects logit / probit use adaptive quadrature”两条已经修好下面的 A1、B4；`sp.xtivreg` 的
  A2 在主分支上也已能拟合并与 Stata 一致；B6（FE 不报 sigma_u 等）、B7（`sp.panel` 必须给 `time`）在主分支上
  也已解决。其余各条在主分支上仍然存在。
- 范围：Solomon Negash 的 Stata 配套代码（第 2–5、7–11 章，一个 Stata 日志）。脚本在
  [`books/baltagi-panel-data/`](../books/baltagi-panel-data/)，逐例报告见
  [`parity/PARITY.md`](../books/baltagi-panel-data/parity/PARITY.md)。
- 复现数据：`books/baltagi-panel-data/bal_data.py`。书中六个数据集取自 R 包 plm 2.6-7（与 Springer 的文件相同）；
  犯罪数据、工会面板取自 `wooldridge` 包（`crime4`、`wagepan`）；专利数据取自 Cameron–Trivedi
  《Regression Analysis of Count Data》网站的 `racd09data.dta`。下面的复现代码都在该目录下运行
  （`import bal_data as bd`）。

| 编号 | 问题（一句话） | 类别 | 章节 | 主分支 |
|---|---|---|---|---|
| A1 | `sp.panel_fgls` 的 `corr="ar1"` / `"psar1"` 与 Stata 含义相反，方差估计方式也不同，`panels="correlated"` 被接受但被忽略；表 5.5–5.7 全部给出错误数值且无警告 | 算错的数值（静默） | 5 | 已修 |
| A2 | `sp.xtivreg(method="re")`（EC2SLS、G2SLS）和 `method="be"` 在平衡面板上带年份虚拟变量时拒绝拟合（“fewer independent instruments than regressors (21 < 27)”），Stata 正常估计 | 拒绝可估计的模型 | 7 | 已修 |
| B1 | `sp.xtabond(twostep=True)` 在矩条件数（53/55）多于个体数（46）时拒绝估计，Stata `xtabond2` 给出警告后用广义逆照常估计；书中表 8.2、8.3 就是这种两步估计 | 拒绝（设计取舍） | 8 | 仍存在 |
| B2 | `sp.xtabond` 的 Sargan 统计量用 N−K 估计误差方差，`xtabond2` 用 N：66.537 vs 67.907（差分 GMM）、81.264 vs 83.004（系统 GMM） | 约定差异，未说明 | 8 | 仍存在 |
| B3 | `sp.fepois(vcov="iid")` 的标准误带 fixest 的 (n−1)/(n−K) 因子（K 含 324 个企业效应），是 `xtpoisson, fe` 的 1.122 倍；`ssc=sp.ssc(...)` 需要 pyfixest，原生后端无法关掉 | 约定差异 / 不便 | 10 | 仍存在 |
| B4 | `sp.panel_probit(method="re")` 用非自适应 Gauss–Hermite 积分，σ_u≈1.1 时 12 个点不够：对数似然 −1287.475 vs Stata 默认（自适应）−1288.083，系数差最多 2% | 数值近似不足 | 11 | 已修 |
| B5 | `sp.panel(method="be")` 的 `nobs` 是个体数（10），Stata `e(N)` 是观测数（200） | 约定差异 | 2 | 仍存在 |
| B6 | `sp.panel(method="fe")` 不报 sigma_u、sigma_e、rho 和 `xtreg, fe` 的平均截距 `_cons` | 输出不全 | 2, 3 | 已修（sigma_u/sigma_e/rho） |
| B7 | `sp.panel` 一定要 `time=`，而 Stata 一维面板只需 `xtset townid`（表 9.1–9.2 的普查区没有时间维） | 不便 | 9 | 已修 |
| C1 | 随机效应方差分量只有 Swamy–Arora：没有 Wallace–Hussain、Amemiya、Nerlove 及其迭代版本（书中表 2.1–2.10 都列了），也没有非平衡面板的 `xtreg, sa`（Baltagi–Chang 公式，表 9.3） | 缺功能 | 2, 9 | 仍存在 |
| C2 | 没有双向随机效应模型（表 3.1 的双向 WALHUS/AMEMIYA/SWAR/MLE） | 缺功能 | 3 | 仍存在 |
| C3 | 面板 LM 检验只有单向 Breusch–Pagan：没有 King–Wu、SLM、GHM、双向 BP，也没有 Sosa-Escudero–Bera 的稳健 ALM 检验与随机效应 + AR(1) 联合 LM 检验（`xttest1`，表 4.2、5.3） | 缺功能 | 4, 5 | 仍存在 |
| C4 | 没有 Keane–Runkle（前向滤波 2SLS，`xtkr`）估计量（表 8.4、8.5） | 缺功能 | 8 | 仍存在 |
| C5 | 没有 gamma 随机效应 Poisson（`xtpoisson, re`，表 10.3）；`sp.mepoisson` 是正态随机效应 | 缺功能 | 10 | 仍存在 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 14 条逐条处理完毕：1 条已修，1 条部分修复，1 条已补文档，8 条此前已修，1 条不是问题，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_frontier_panel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 此前已修 | 主分支的 `sp.panel_fgls` 已按 Stata `xtgls` 的含义处理 `corr="ar1"` / `"psar1"` 和 `panels="correlated"`。例如 ar1 + het 的 value .071531、cap .140565、_cons −1.979683，psar1 + corr 为 .084619 / .245775 / −8.819493 |
| A2 | 此前已修 | 主分支 `sp.xtivreg` 的 RE 和 BE 在带年份虚拟变量的平衡面板上可以估计：EC2SLS 的 lprbarr −.4129264（SE .0974020），BE −.5029430 |
| B1 | 此前已修 | 主分支有 `singular_weight="invsym"`，用广义逆做两步估计，L.lnc .6229846（SE .0899458），与 `xtabond2` 一致。默认仍拒绝，并提示这个选项 |
| B2 | 不是问题 | 有意为之。`sp.xtabond` 的 Sargan 跟 Stata 官方 `xtabond` / `estat sargan` 一样用 N−K，docstring 已写明 `xtabond2` 用 N 以及两者的换算因子 |
| B3 | 已修（StatsPAI 495cad4e2，未发布） | 原生 `sp.fepois` 现在自己实现 fixest 的 ssc 规则，不装 pyfixest 也能用 `ssc=`，10 种参数组合与 R fixest 0.14 一致。新增预设 `sp.ssc("xtpoisson")`，等于 Stata `xtpoisson, fe` 的口径（测试数据 SE .0524795087823824、.0508600210243088）。默认因子不变 |
| B4 | 此前已修 | 主分支 `sp.panel_probit(method="re")` 用自适应积分，对数似然 −1288.083439，union_1 .8929075，与 Stata 默认一致 |
| B5 | 已补文档（StatsPAI 495cad4e2，未发布） | `nobs` 不变。`method="be"` 的 `summary()` 现在注明 nobs 是个体数、Stata `e(N)` 是观测数，并指向 `model_info["n_rows"]` / `["n_groups"]`，docstring 同样写明。是否改 `nobs` 留给负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| B6 | 此前已修 | 主分支 FE 结果已有 sigma_u 85.7325、sigma_e 52.7680、rho .72525，平均截距在 `model_info["constant"]`（−58.7439，带 SE） |
| B7 | 此前已修 | 主分支 `sp.panel(h, fh, entity="townid", method="re")` 不给 `time=` 也能估计，crim −.0076173 |
| C1 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `random_method="sa"`，在非平衡的 Hedonic 数据上与 Stata `xtreg, re sa` 完全一致：crim −.00723384382969819（SE .00103456899074057），sigma_u .129738006924366；平衡面板上等于 swar。Wallace–Hussain、Amemiya、Nerlove 主分支已有（与 plm 一致）。迭代版本没有做，属新功能，留待后续 |
| C2 | 此前已修 | 主分支 `effect="twoways"` 可配 swar / amemiya / walhus / nerlove，平衡 Grunfeld 上与 plm 一致。双向 MLE 仍没有，优先级低，留待后续 |
| C3 | 未做 | 新功能，留待后续一轮。目前只有单向 Breusch–Pagan（`sp.xttest0`） |
| C4 | 未做 | 新功能（Keane–Runkle），留待后续一轮 |
| C5 | 此前已修 | 主分支有 `sp.xtpoisson`（gamma 随机效应），LOGR .47657494（SE .04226299），ll −5263.6112 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值 / 拒绝可估计的模型

1. **A1 `sp.panel_fgls` 与 `xtgls` 不一致（1.47.0）。** 书中表 5.5–5.7（Grunfeld）：
   ```python
   import statspai as sp, bal_data as bd
   g = bd.grunfeld()
   sp.panel_fgls(g, y="invest", x=["value", "cap"], id="firm", time="year",
                 panels="heteroskedastic", corr="ar1").params
   # value 0.080809, cap 0.227022, _cons -22.539
   ```
   Stata：
   ```stata
   xtgls invest value cap, corr(ar1) panels(heteroskedastic)   // value .0715306  cap .1405652  _cons -1.979683
   xtgls invest value cap, corr(psar1) panels(heteroskedastic) // value .0715770  cap .1657130  _cons 5.663741
   xtgls invest value cap, corr(psar1) panels(correlated)      // value .0846195  cap .2457750  _cons -8.819493
   xtgls invest value cap, panels(correlated)                  // value .1127515  cap .2231176  _cons -39.84382
   ```
   StatsPAI 1.47.0 在 `corr="psar1"` 时 `panels="heteroskedastic"` 与 `"correlated"` 给出完全相同的结果
   （value .076866, cap .179924），`corr="independent"` 时也一样（value .111633），即 `panels="correlated"`
   被静默忽略。原因（读源码）：`corr="ar1"` 估计每个面板各自的 ρ、`"psar1"` 取各 ρ 的平均——与 Stata 正好相反；
   方差用原始 OLS 残差而不是 Prais–Winsten 变换后的残差估计；没有截面协方差矩阵的代码。
   **主分支已修**（`CHANGELOG [Unreleased]`：“`sp.panel_fgls` correlation names and `panels="correlated"`”），
   五个模型都与 Stata 一致到 1e-4 以内。

2. **A2 `sp.xtivreg` 在带年份虚拟变量的平衡面板上拒绝 RE/BE（1.47.0）。** 表 7.1–7.3（Cornwell–Trumbull 犯罪数据）：
   ```python
   c = bd.crime()
   x = ("lprbconv lprbpris lavgsen ldensity lwcon lwtuc lwtrd lwfir lwser lwmfg lwfed lwsta lwloc "
        "lpctymle lpctmin west central urban d82 d83 d84 d85 d86 d87").split()
   sp.xtivreg(c, y="lcrmrte", x=x, endog=["lprbarr", "lpolpc"], instruments=["ltaxpc", "lmix"],
              id="county", method="re", ec2sls=True)
   # MethodIncompatibility: xtivreg: fewer independent instruments than regressors (21 < 27)
   ```
   Stata `xtivreg lcrmrte `x' (lprbarr lpolpc = ltaxpc lmix), ec2sls` 给出 lprbarr −.4129264（SE .0974020），
   `, re` 给出 −.4141381（SE .2210499），`, be` 给出 −.5029430。原因：平衡面板上 d82–d87 的个体均值在每个县都是
   1/7，组间 2SLS（估计 σ_μ 的那一步，以及 `method="be"` 本身）里它们与常数项共线；Stata 把共线列标为 omitted 后
   继续，StatsPAI 的 `_tsls` 直接报错。`method="fe"` 不受影响（与 Stata 一致）。**主分支已能拟合，三者都与 Stata 一致。**

## B. 拒绝、约定差异与数值近似

1. **B1 两步 GMM 在“工具多于个体”时被拒绝。** 表 8.2–8.3（香烟需求，46 个州，折叠后 53/55 个工具）：
   ```python
   cg = bd.cigarettes()
   xs = ["lnrp", "lnrpn", "lnrdi", "dum3", "dum8"] + [f"dum{k}" for k in range(10, 30)]
   sp.xtabond(cg, y="lnc", x=xs, id="state", time="yr", lags=1, collapse=True, robust=True, twostep=True)
   # Multi-step GMM with cluster=None has 46 clusters for 53 moment conditions ... (拒绝)
   ```
   Stata：`xtabond2 lnc L.lnc lnrp lnrpn lnrdi dum3 dum8 dum10-dum29, gmm(L.lnc, collapse) iv(...) noleveleq robust twostep`
   提示“Two-step estimated covariance matrix of moment conditions is singular … Using a generalized inverse”，
   给出 L.lnc .6229846（Windmeijer SE .0899458）；系统 GMM .6097922（SE .1075885）。
   StatsPAI 的拒绝有道理（这时两步权重矩阵依赖于广义逆的选取），但书和 `xtabond2` 的用户都会碰到这种情形。
   建议：给一个显式开关（如 `allow_singular_weight=True`，用 Moore–Penrose 逆，与 `xtabond2` 相同）并保留警告。
   一步稳健估计与 Stata 完全一致（差分 GMM L.lnc .6335245，系统 GMM .6743455，AR(1)/AR(2) 检验一致）。

2. **B2 Sargan 统计量的方差除数。** 同上的一步估计：
   ```python
   r = sp.xtabond(cg, y="lnc", x=xs, id="state", time="yr", lags=1, collapse=True, robust=True)
   r.model_info["sargan_stat"]     # 66.53656 ；系统 GMM 81.26443
   ```
   Stata `xtabond2`：67.90736；系统 GMM 83.00443。StatsPAI × 1288/(1288−K)（K = 26，系统 GMM 为 27）后与 Stata
   一致到 1e-11：StatsPAI 用 N−K 估计 σ²，`xtabond2` 用 N（1288 个差分观测）。建议默认跟 `xtabond2`，或在文档里写明。

3. **B3 `sp.fepois(vcov="iid")` 的小样本因子。** 表 10.1（专利数据）：
   ```python
   pat = bd.patents()
   f = "PAT ~ LOGR + LOGR1 + LOGR2 + LOGR3 + LOGR4 + LOGR5 + dyear2 + dyear3 + dyear4 + dyear5 | OBSNO"
   sp.fepois(f, data=pat, vcov="iid").std_errors["LOGR"]    # 0.051547
   ```
   Stata `xtpoisson pat logr ... dyear5, fe`：.0459412。两者之比 1.1220 = sqrt(1619/1286)，即 fixest 的
   (n−1)/(n−K)，K 把 324 个企业固定效应也算上。系数一致到 1e-10。`sp.poisson("PAT ~ ... + C(OBSNO)")`
   （去掉全零企业）的标准误与 Stata 完全相同，说明只是因子问题。想关掉因子时 `sp.ssc(adj=False)` 报
   “pyfixest is required”，原生后端没有办法。建议：原生后端支持 `ssc`，或提供 `vcov="iid", ssc="stata"`。

4. **B4 随机效应 probit 的积分（1.47.0）。** 表 11.3（Vella–Verbeek 工会面板，Wooldridge 初始条件修正）：
   ```python
   u = bd.union()
   x = ["married", "union_1", "union80"] + [f"marr{y}" for y in range(81, 88)] + [f"d8{k}" for k in range(1, 7)]
   r = sp.panel_probit(u, y="union", x=x, id="nr", time="year", method="re", n_quadrature=12)
   r.model_info["log_likelihood"]   # -1287.4755 ；union_1 0.874694
   ```
   Stata `xtprobit union ..., re`（默认自适应 12 点）：−1288.0834，union_1 .8929075；
   `intmethod(ghermite) intpoints(12)`：−1287.4755，与 StatsPAI 完全相同。说明 1.47.0 用普通 GH 积分，
   σ_u≈1.09 时 12 点误差可观（而且对数似然“更高”只是积分误差）。**主分支已改为自适应积分**，
   与 Stata 默认一致（union_1 .89290749，ll −1288.083439）。

5. **B5 组间估计的 `nobs`。** `sp.panel(g, "invest ~ value + cap", entity="firm", time="year", method="be").nobs`
   为 10；Stata `xtreg, be` 的 `e(N)` 为 200（`e(N_g)` 为 10）。系数、标准误一致。`fitted_values` 却有 200 个，
   与 `nobs` 不一致。主分支仍为 10。

6. **B6 固定效应结果缺 sigma_u、sigma_e、rho、`_cons`（1.47.0）。** `xtreg, fe` 报告这些量（表 2.1 等）；
   `sp.panel(method="fe").model_info` 里没有。主分支已有 sigma_u、sigma_e、rho；平均截距 `_cons` 仍没有。

7. **B7 `sp.panel` 必须给 `time`（1.47.0）。** 表 9.1–9.2 的 506 个普查区只按 92 个镇分组，没有时间维：
   `sp.panel(h, "mv ~ crim + ...", entity="townid", method="re")` 报
   “Classical panel methods require formula, entity, and time; missing: time”。只好在镇内编号充当 time。
   结果本身与 Stata `xtset townid; xtreg ..., re / mle / fe` 一致。主分支已不要求 `time`。

## C. 缺功能

1. **C1 随机效应方差分量的其他估计量。** Baltagi 书中第 2 章每张表都并列 Wallace–Hussain、Amemiya、Swamy–Arora、
   Nerlove、IMLE 以及迭代版本；R plm 用 `random.method = "walhus" / "amemiya" / "nerlove"` 实现。
   `sp.panel(method="re")` 只有 Swamy–Arora。非平衡面板上 Stata `xtreg, sa`（Baltagi–Chang 的 Swamy–Arora，
   表 9.3：crim −.0072338，σ_u .1297380）也没有对应选项，StatsPAI 只有 Stata 默认的 `xtreg, re`。
2. **C2 双向随机效应。** 表 3.1 的双向 WALHUS/AMEMIYA/SWAR/MLE（plm `effect = "twoways"`）。Stata `xtreg` 也没有，
   但可用 `mixed ... || _all: R.year || firm:`；`sp.mixed` 只支持嵌套分组。
3. **C3 面板 LM 检验。** 只有 `PanelResults.bp_lm_test()`（单向 BP，与 `xttest0` 一致）。缺：Honda 单侧
   （可由 BP 开方，但没有函数）、King–Wu、标准化 Honda/King–Wu、Gourieroux–Holly–Monfort、双向 BP（表 4.2，
   plm `plmtest(type = ...)`），以及 Sosa-Escudero–Bera 的稳健 ALM 检验和随机效应 + AR(1) 联合 LM 检验
   （`xttest1`，表 5.3：LM(Var(u)=0)=798.16，ALM=664.95，LM(λ=0)=143.52，ALM=10.31，联合 808.47）。
4. **C4 Keane–Runkle 估计量。** 表 8.4–8.5（`xtkr`，SSC）：前向滤波 2SLS，水平式 L.lnc .6655751、差分式 LD.lnc .4038734。
5. **C5 gamma 随机效应 Poisson。** 表 10.3（`xtpoisson, re`）。`sp.xtnbreg(model="re")` 已有（与 Stata 一致），
   Poisson 的 gamma 随机效应没有。

## 不是 StatsPAI 的问题

- 没有发现 Stata 算错的情形。Negash 的第 3 章代码在“双向模型”标题下重复了第 2 章的单向随机效应估计，第 4 章代码
  里又放了第 5 章的 `xtregar`、`xtgls`；本仓库按书的章节归位，没有重复计入。
- 表 9.6（REML 嵌套随机效应）的 region 方差差 1.3e-4（⚠️）：限制似然在 region 方差方向非常平（只有 9 个区域），
  两边的限制对数似然相差 2e-8，属于优化器停止点的差别，不是错误。
