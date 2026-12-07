# StatsPAI 问题汇总 — Arthur Turrell《Coding for Economists》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：书（`aeturrell/coding-for-economists` @ `7133319`）中产生统计 / 计量数字的 8 章：概率、统计检验、回归（pyfixest）、
  广义模型、回归诊断、时间序列、预测环境、监督学习。脚本在 `books/turrell-coding-for-economists/`。
- 结果：**99 ✅ · 1 ⚠️ · 2 ❌**。两个 ❌ 和一个 ⚠️ 都来自 A1、A2 两条约定差异；StatsPAI 没有算错的估计量。
- **更正（同日）**：初稿用 `dir(sp)` 查函数，漏掉了延迟加载的函数，误把 `sp.mixed`、`sp.adjust_pvalues`、`sp.ets` 记成缺失。B2、B3 已撤销，B5 已改写；其余"缺失"各条用属性访问和 `sp.search_functions` 逐一复查过（见各条）。混合模型（第 4 章，4/4 ✅）、p 值校正（第 2 章，✅）和不可观测成分模型（第 6 章，2/2 ✅）都已补上移植。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`（回归族常数项统一命名、MCP ledger、`dgp_*` 违背开关、`hdfe_ols` 的
  recovery_hint 等）：下列各条都不在其中。

按严重程度排序。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 11 条逐条处理完毕：7 条已修，1 条不改，3 条无需改动（其中两条已撤销）；C 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_spatialfx.py`、`tests/test_book_dec05_stats.py`、`tests/test_book_dec05_tsmisc.py`、`tests/test_book_dec05_var.py` 和 `tests/test_book_dec05_mlsel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 不改 | 核对后报告的判断不成立：R binsreg 2.2 用右闭区间，正是我们现在的做法，改成左闭会破坏 5 个 binsreg parity 测试；Stata binsreg 2.2 没有固定规则（7 箱均匀数据上是右闭，与我们相同），看起来是舍入造成的。`_binsreg.py` 的模块文档已记下这一点 |
| A2 | 已修 | 只改文档。我们的 p 值是 Stata 的 `r(p_tdist)`（6.99316495321057e-06）；Stata 18 默认的 `r(p)` 是 beta 拟合（.000101），我们没有实现，docstring 已写明 |
| B1 | 已修 | 没有 pyfixest（或 `backend="native"`）时，`sp.feols` 自己计算整项的 `np.<f>()`、`numpy.<f>()` 和 `I()`，沿用 pyfixest 的项名。其他仍需 pyfixest 的部分报 `MissingDependencyError` 并说明原因，HC2 / HC3 指向 `sp.regress(..., robust="hc2")`。`reghdfe lmpg lhp, absorb(st)` 的 b −0.208854221850498 一致 |
| B2、B3 | 无需改动 | 报告已撤销 |
| B4 | 已修 | `sp.unitroot(test="kpss", lags="hobijn")` 用 Hobijn–Franses–Ooms 规则，与 statsmodels `nlags="auto"` 相同（8 阶，统计量 1.3235954264538323）。Stata 社区命令 `kpss, auto` 选 9 阶，差别来自其 ado 的缩放写法，Notes 已说明；没有加复刻它的选项 |
| B5 | 已修 | 新增 `sp.ucm`（惰性导入 statsmodels），模型名与 Stata `ucm` 相同。与 Stata 18 `ucm` 的 ll 差约 1e-10、参数差约 1e-5，例如 `ucm y, model(strend) seasonal(4)` 的 ll −225.949945867035。cycle 选项去掉了，在 Stata 的估计值处 statsmodels 的似然与 Stata 对不上（−159.42 对 −159.84），已写进 Notes |
| B6 | 已修 | `sp.ancova` 在 3 组及以上、未给 `group_value` 时返回联合 F 检验。F .045259531770945（2, 20），与 Stata `anova w i.g c.c` 一致；稳健版本与 `regress, vce(robust)` 加 `testparm` 一致 |
| B7 | 已修 | `sp.granger_causality` 新增 `se_df=`，默认不变（与 Stata `vargranger` 一致）。`se_df="r"` 时 F 6.2373789894003355、df2 53，与 Stata `var, small dfk` 和 statsmodels `ssr_ftest` 一致 |
| B8 | 已修 | `ShrinkageResult` 新增 `params_original` 和 `intercept_original`，与 scikit-learn 一致；`sp.spec_curve` 的控制变量接受 `C(col)`，与 Stata `regress y x i.g` 一致；`sp.pwcorr` 的 docstring 已写明 `attrs["pvalues"]` 和 `attrs["nobs"]`。`sp.tab` 的 Returns 段已写明 `output='dataframe'` 时检验结果在 `df.attrs["test"]`，并列出全部键（`chi2`、`pvalue`、`chi2_lr`、`cramers_v`、`gamma`、`taub`、`fisher_pvalue` 等） |
| B9 | 无需改动 | 有意沿用 R glmnet 的约定。`sp.glmnet` 的 Notes 现在给出换算到 scikit-learn `ElasticNet` / `Ridge` 的写法，测试做了数值核对 |
| C | 无需改动 | 记录备查 |

## A. 与 Stata 不一致的数值

### A1. `sp.binscatter(method="binsreg")`：落在分位数节点上的观测分箱方向与 `binsreg` 相反 · 严重：中低

- **最小复现**：
  ```python
  import statspai as sp, tc_data          # books/turrell-coding-for-economists
  m = tc_data.load("marketplace")         # 10,000 行模拟数据（种子 78557）
  fig, ax, d = sp.binscatter(m, "sales", "age", method="binsreg")
  d["n"].head(4).tolist()                 # [304, 303, 303, 303]
  ```
- **Stata 命令**：`binsreg sales age, randcut(1) savedata(f)`。两边都选 33 个箱（IMSE 最优，一致），节点都是
  `_pctile age, nq(33)` 的分位数（第一个节点 = 第 304 小的观测）。
- **两边数字**：Stata 各箱样本量 `dots_n` = 303, 303, 304, 302, …；StatsPAI 304, 303, 303, 303, …。第 1 箱均值 Stata
  1471.0038，StatsPAI 1467.8653（相差 0.2%），最大相对差 1.5%。加控制变量 `products` 的版本（30 箱）差 5e-4。
- **疑似原因**：`binsreg` 的箱是左闭右开 `[k_{j-1}, k_j)`：Stata 中 `count if age < k1` = 303，正好等于第 1 箱。StatsPAI 用
  `x <= k_j`（右闭），等于节点的那一行被放进下面一箱。
- **建议**：`method="binsreg"` 时按 `binsreg` 的左闭右开分箱（R / Python 版 binsreg 也是这样），或者加一个参数，并在
  docstring 写明。

### A2. `sp.spearman` 的 p 值是 Stata 17 及以前的 t 近似，docstring 却说"as Stata's spearman" · 严重：低

- **最小复现**：书中二元正态 30 个样本（`stat_draws.csv` 的 `spearman` 块）：`sp.spearman(df, "x", "y")`，rho = 0.53726，
  p = 0.0022024。
- **Stata 命令**：`spearman x y`（Stata 18）：rho 相同，`r(p)` = 0.0025489。Stata 18 改用四阶矩拟合 beta 分布的 p 值，
  旧的 t 近似留在隐藏的 `r(p_tdist)` 里（= 0.0022024，与 StatsPAI 一致）。
- **疑似原因**：实现照 Stata 17 写的；Stata 18 的 `spearman.ado`（version 5.0.0, 06apr2023）换了默认方法。
- **建议**：docstring 改为"Stata ≤ 17 / `r(p_tdist)`、SciPy、R `cor.test(exact=FALSE)`"；如果要对齐 Stata 18，可以加
  `method="beta"`。

## B. 缺失的功能 / 接口问题

### B1. `sp.feols` 遇到公式变换或 `vcov="HC2"` 就交给 pyfixest，而 pyfixest 不是依赖 · 严重：中

- **最小复现**：
  ```python
  sp.feols("mpg ~ hp + C(cyl)", mtcars)            # MissingDependencyError: pyfixest is required ...
  sp.feols("mass ~ height", starwars, vcov="HC2")  # 同上
  sp.feols("np.log(packs) ~ lrprice | year + state", d, backend="native")
  # ValueError: could not parse formula ... Expected 'y ~ x1 + x2 | fe1 + fe2'
  ```
- **Stata / 书**：书里所有回归都是 `pf.feols(...)`，包括 `C(cyl)`、`np.log(hp)`、`np.arcsinh`、`np.power(hp, 2)`、
  `vcov="HC2"` 以及 IV 公式里的 `np.log(packs)`。
- **复查**：已用 `backend="native"` 确认，原生内核不解析变换项。
- **现状**：同样的模型 `sp.regress` 都能跑，数字与 Stata 一致（第 3 章 21/21 ✅）；`sp.feols` 只用纯列名时，原生内核也一致
  （含 100 万行双向 HDFE 和带 FE 的 IV）。但 `sp.feols` 的 docstring 自称 pyfixest / fixest 的替代品，用户照抄书上的公式
  就会因为缺 pyfixest 而报错，错误信息里没有提 `sp.regress`。
- **建议**：原生内核支持 patsy / formulaic 的变换项（至少 `C()`、`np.log()`、`I()`），以及没有 FE 时的 HC2 / HC3；
  做不到的话，在 `MissingDependencyError` 的 recovery_hint 中提示"无 FE 时可用 `sp.regress(formula, robust='hc2')`"。

### B2. ~~没有频率学派的混合效应模型~~ · **撤销**

- **撤销原因**：判断错误。`sp.mixed`（REML / ML，`cov_type="unstructured"`）在 1.47.0 中存在，只是 `dir(sp)` 看不到延迟加载的函数。
  书第 4 章的猪体重模型 `sp.mixed(dietox, "Weight", ["Time"], "Pig", x_random=["Time"], cov_type="unstructured",
  method="reml")` 与 Stata `mixed weight time || pig: time, covariance(unstructured) reml` 一致：固定效应及标准误、
  四个方差成分及标准误、72 头猪的 BLUP（截距、斜率）全部 ✅。

### B3. ~~没有多重检验的 p 值校正~~ · **撤销**

- **撤销原因**：判断错误。`sp.adjust_pvalues(p, method="bonferroni"|"holm"|"bh"|...)`（以及 `sp.mht`、`sp.bonferroni`、
  `sp.romano_wolf`）存在。书第 2 章的 `padjust="fdr_bh"` 改用 `sp.adjust_pvalues(p, "bh")`，并补充比较了 Bonferroni 和
  Holm，都与 Stata（Mata 按公式计算）一致 ✅。

### B4. KPSS 没有自动带宽（Hobijn–Franses–Ooms） · 严重：低

- 书第 6 章用 `arch.unitroot.KPSS(default)`，默认滞后阶由 Hobijn et al. (1998) 的自动带宽决定；Stata SSC `kpss y, auto`
  也有这一选项（这里选出 22 阶，统计量 1.01）。
- `sp.unitroot(test="kpss")` 只有固定的 `floor(4 (T/100)^(1/4))` = 7 阶（2.5613，与 `kpss, maxlag(7)` 一致 ✅），或者
  用户自己给整数。
- **复查**：`sp.search_functions("kpss bandwidth")` 只返回 `unitroot`；docstring 写明 `lags="auto"` 就是 l4 规则，确实没有自动带宽。
- **建议**：`lags="hobijn"`（或 `"auto"` 指向自动带宽），与 arch / Stata `kpss, auto` 对齐。

### B5. ~~没有指数平滑（ETS）和不可观测成分（UCM）模型~~ · **改写：只缺一个 `ucm` 包装** · 严重：很低

- **更正**：`sp.ets`（ETS 状态空间模型，ML 估计）存在，书的 `ExponentialSmoothing(trend=True, seasonal=7)` 用
  `sp.ets(y, model="AAA", period=7)` 展示（Stata 没有 ETS，无法比较）。不可观测成分模型可以用通用的 `sp.statespace`
  手写系统矩阵（水平、斜率、6 个季节状态，精确扩散初始化）：三个方差及标准误、对数似然 180.3858 与 Stata
  `ucm y, model(strend) seasonal(7)` 全部一致 ✅。
- **仍然缺的**：没有 `sp.ucm(y, trend="smooth", seasonal=7, exog=...)` 这样的包装，用户要自己写 F、G、Q、R。
- **建议**：提供 `sp.ucm`，对齐 Stata `ucm` / statsmodels `UnobservedComponents` 的模型名。

### B6. `sp.ancova` 只接受两组 · 严重：低

- 书第 2 章 `pg.ancova(dv="Scores", covar="Income", between="Method")`，`Method` 有 4 个水平。
  `sp.ancova(an, "Scores", "Method", ["Income"])` 报 `group column 'Method' has 4 levels. Pass group_value=...`。
- **复查**：`sp.search_functions("ancova")` 只有 `ancova`，`sp.anova` 不存在，确实没有多水平 ANCOVA。
- 用 `sp.regress("Scores ~ C(Method) + Income")` 加 `sp.test(...)` 可以得到 pingouin 的 Type II F（与 Stata `testparm`
  一致 ✅）。
- **建议**：多水平时给出各因子的 F 表（Stata `anova Scores i.Method c.Income`），或者在错误信息里指向 `sp.regress` +
  `sp.test`。

### B7. `sp.granger_causality(data=...)` 无法选残差方差的自由度 · 严重：低

- 书的 `grangercausalitytests` 打印的 `ssr_ftest` F = 28.7248（= Stata `var, small dfk` + `vargranger`，也等于 `regress` +
  `test`）。`sp.granger_causality(data=...)` 的默认 `F_stat` = 29.1600（= Stata `var, small` + `vargranger`，docstring 写了）。
- 要得到书上的数，必须先 `sp.var(..., se_df="r")`，再传 `var_result=`（这样一致 ✅）。`data=` 这条路没有 `se_df=` 参数。
- **建议**：`granger_causality` 加 `se_df=` 并直接传给内部的 `sp.var`；docstring 加一句"statsmodels 的 `ssr_ftest` 对应
  `se_df='r'`"。

### B8. 若干"数字藏在 attrs 或私有字段里"的接口 · 严重：低

- `sp.tab(..., output="dataframe")` 的卡方、似然比、Fisher 检验只在 `df.attrs["test"]` 里；`sp.pwcorr(output="dataframe")`
  的 p 值只在 `attrs["pvalues"]` 里。数字都与 Stata 一致，但文档没说放在哪里。
- `sp.shrinkage(..., standardize=False)` 的 `intercept` 是 y 的均值（中心化预测变量的截距），不是原始尺度的截距
  ȳ − x̄'b。docstring 写了，但 `standardize=False` 时容易误用；本书脚本用 `predict` 在 x = 0 处取截距（与 Stata 一致 ✅）。
- `sp.spec_curve(controls=...)` 只接受列名，不能写 `C(cyl)`；书的 `cat_expand="cyl"` 要先手工做哑变量。
- **建议**：返回结果对象（或者在 docstring 写明 attrs 的键）；`ShrinkageResult` 加 `intercept_original`；
  `spec_curve` 接受因子项。

### B9. `sp.glmnet` 的弹性网约定与 scikit-learn 不同，没有切换选项 · 严重：低（已在 docstring 说明）

- scikit-learn `ElasticNet(alpha=0.1, l1_ratio=0.7)` 最小化 RSS/(2n) + 0.07‖b‖₁ + 0.015‖b‖²。`sp.glmnet(alpha=0.7,
  lambda_=0.1)` 按 R glmnet 的约定先把 y 标准化，原始尺度下的岭项是 λ(1−α)/(2 s_y)‖b‖²，所以结果不同（x0：43.06 对
  42.05）。
- 本书脚本换算成 λ = 0.07 + 0.03 s_y、α = 0.07/λ（s_y 用除以 n 的标准差，`intercept=False` 时也是中心化的 s_y），
  与 Mata 坐标下降的精确解一致（✅）。
- **建议**：加 `scale_y=False`（或 `convention="sklearn"`），省去手工换算。

## C. 不是 StatsPAI 的问题（记录备查）

- **互相关的滞后符号**：Stata `xcorr x y` 的 lag k 是 corr(x_t, y_{t+k})；书的 `ccf_stats`、R `ccf` 和 `sp.xcorr` 的 lag k
  是 corr(x_{t+k}, y_t)。do 文件按书的方向重排后，35 个值全部一致。
- **香烟需求按年份聚类的标准误为 0**：只有 1985、1995 两个年份，且吸收了年份固定效应，每个聚类的得分之和恒为 0，
  pyfixest / StatsPAI / Stata 都给出 1e-15 量级的数。这是书中设定的问题，只比较系数。
- **pingouin 的 `correction="true"`**：书传的是字符串，现在的 pingouin 只接受 `True` / `False` / `"auto"`，会报错；按书的文字理解为
  Welch 检验。
- **binsreg 默认用随机子样本选箱数**：Stata / Python 版 binsreg 在 n > 5000 时只用大约 5,000 行的随机子样本选箱数
  （本例选出 32 箱），StatsPAI 用全样本（33 箱）。do 文件加 `randcut(1)` 后箱数一致。
- **ADF 的最大滞后**：arch 用 ceil(12 (T/100)^{1/4}) = 23，StatsPAI 用 floor = 22（Schwert 原文）；本例 AIC 选出的阶数相同。
- **秩检验、正态性检验与书（SciPy）的数字不同**：`sp.signrank` / `sp.ranksum` 是 Stata 的正态近似（无连续性校正），
  `sp.sktest` 是 Stata 的偏度–峰度检验（不是 SciPy 的 D'Agostino–Pearson `normaltest`），`sp.tab` 的卡方不做 Yates 校正。
  都与 Stata 一致，属于工具之间的约定差别。
