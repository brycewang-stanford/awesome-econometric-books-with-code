# StatsPAI 问题汇总 — McNulty《Handbook of Regression Modeling in People Analytics》（第 2 版）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新发行版），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：A2（`brant_test`）、D2（零膨胀模型的
  `C()` 项）主分支已修，待发布；C3（`dispersiontest`）主分支已加，待发布；其余各条主分支上仍在。
- 范围：第 2–15 章（描述统计、假设检验、线性 / logistic / 多项 / 有序 / 计数模型、混合模型、CFA/SEM、生存分析、
  功效分析、贝叶斯推断与贝叶斯回归、因果推断）。书的代码是 R（及少量 Python），见
  [`books/mcnulty-people-analytics/original/`](../books/mcnulty-people-analytics/original/)；脚本在
  [`books/mcnulty-people-analytics/`](../books/mcnulty-people-analytics/)，逐例报告见
  [`parity/PARITY.md`](../books/mcnulty-people-analytics/parity/PARITY.md)（75 ✅ · 5 ⚠️ · 6 ❌ · 13 🎲，共 99 个结果；6 个 ❌ 中 4 个是 StatsPAI 的问题，2 个是 Stata MCMC 链不收敛）。
- 复现数据：`python hrpa_data.py` 下载数据（缓存在 `~/.cache/hrpa-data`），并把数据和贝叶斯章节用的子样本
  （NumPy 抽取，`hrpa_data.DRAWS`）写成 CSV 给 Stata 读。
- 结论：两处算错——`sp.zinb` 停在较低的局部极大值（A1，主分支仍在），1.47.0 的 `brant_test` 不是 Brant 检验
  （A2，主分支已修）。`sp.power_ols` 用正态近似（B1）。其余可比结果全部一致；缺的主要是伪 R² 全套、有序模型
  拟合优度检验、相关 / logistic 功效设计、Bayes 因子检验和几种贝叶斯模型。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.zinb` 停在较低的局部极大值：对数似然 −2811.6132（膨胀方程截距 −0.95），Stata `zinb` −2811.3288（截距 2.48） | 算错 | 8 |
| A2 | 1.47.0 的 `OrderedResult.brant_test` 不是 Brant 检验：总体 χ² 5.30，Stata / R `brant` 14.16（主分支已修，待发布） | 算错（已修待发布） | 7 |
| B1 | `sp.power_ols` 用正态近似（z 临界值，非中心参数 √(n−k−1)·效应），不是 WebPower / Stata `power rsquared` 的精确非中心 F；差约 2e-4 | 与 Stata 不一致 | 11 |
| C1 | 伪 R² 只有 McFadden；没有 Cox–Snell、Nagelkerke、Tjur（`DescTools::PseudoR2`） | 缺功能 | 5、6、7 |
| C2 | 没有有序模型的拟合优度检验（Lipsitz、Pulkstenis–Robinson，`generalhoslem`） | 缺功能 | 7 |
| C3 | 1.47.0 没有过度离散检验（`AER::dispersiontest`）（主分支已加 `sp.dispersiontest`，待发布）；没有零膨胀检查（`performance::check_zeroinflation`） | 缺功能 | 8 |
| C4 | `glm` / logit / Poisson 没有剖面似然置信区间（R `confint()` 的默认） | 缺功能 | 5、8 |
| C5 | 功效分析没有相关系数检验（`wp.correlation`、Stata `power onecorrelation`）和 logistic 回归（`wp.logistic`）的设计 | 缺功能 | 11 |
| C6 | 没有 Bayes 因子检验：JZS t 检验（`ttestBF`，含单侧）、`correlationBF`、`contingencyTableBF` | 缺功能 | 12 |
| C7 | 贝叶斯模型缺：多项 logit（`brms` `categorical()`；`sp.bayes_mnprobit` 是 probit）、相邻类别有序模型（`acat()`）、贝叶斯 Cox | 缺功能 | 14 |
| C8 | `sp.tab` 的 χ² 只在文本里；`sp.pwcorr` 没有相关检验的 t、p 和 Fisher-z 置信区间（`cor.test`） | 缺功能 | 3 |
| D1 | 各模型 `.diagnostics` 的键名不统一：logit `"Log-Lik. (null)"`、ologit / mlogit `"Log-Likelihood_0"`、nbreg `"Log-Lik (null)"`、zinb `"ll"`；常数项也有 `Intercept` / `_cons` / `const` 三种 | 不便 | 5–9 |
| D2 | 1.47.0 的 `sp.zip_model` / `sp.zinb` 不接受 `C()` 项（报 MethodIncompatibility）（主分支已修，待发布） | 报错（已修待发布） | 8 |
| D3 | 结果对象接口不一致：`MEGLMResult` 用 `.bse` 而无 `.std_errors`；`PathAnalysisResult.tidy()` 报错；`brant_test` 是属性而 `ph_test` 是方法 | 不便 | 7、9、10 |
| D4 | `sp.bayes_regress(model="ologit")` 的切点先验（截距 −cut1 用 `prior_var`，log(cut2−cut1) 用 `cut_prior_var`）文档只在 oprobit 下写了，ologit 没写 | 文档 | 14 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 15 条逐条处理完毕：4 条已修，3 条部分修复，3 条此前已修，1 条不是问题，4 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_count.py`、`tests/test_book_dec08_expt.py`、`tests/test_book_dec08_ldv.py`、`tests/test_book_dec08_ts_state.py` 和 `tests/test_book_dec08_multilevel_mcmc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.zinb` 另从 NB2 拟合出发再试两组初值（带零膨胀、或零的 logit），取最好的；`sp.zip_model` 同样从 Poisson 拟合出发。书中数据 ll −2811.328781763（Stata −2811.32878179），[inflate]_cons 2.4845（Stata 2.4843，SE 2.43，是平坦方向），lnalpha −0.46968（Stata −0.469686） |
| A2 | 此前已修 | 主分支 `brant_test` 已是 Brant 检验：总体 χ² 14.161823，df 8，p .0776，与 Stata / R `brant` 一致 |
| B1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.power_ols` 默认改用精确非中心 F，`test="z"` 保留旧的正态近似。n=100、1 个协变量时 0.600239，等于 Stata `power rsquared` 的 0.600238902390（原来 0.600124）。负责人决定（2026-12-08）：认可默认改为精确 F |
| C1 | 此前已修 | 主分支有 `sp.fitstat(result)`，给出 Cox–Snell（r2_ml）、Nagelkerke（r2_cu）、Tjur 等伪 R²（上一轮加入，尚未发布） |
| C2 | 未做 | 新功能（有序模型的拟合优度检验），留待后续一轮 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | 过度离散检验 `sp.dispersiontest` 主分支已有。本轮新增 `sp.check_zeroinflation`：Poisson 与 R performance 0.16.0 一致（观测 106，预测 63），NB2 与 MASS 一致（94.7075844453），NB1 与 Stata `predict pr(0)` 一致（93.6061361） |
| C4 | 未做 | 新功能（剖面似然置信区间），留待后续一轮。目前只有 Wald 区间 |
| C5 | 部分修复（StatsPAI 495cad4e2，未发布） | 新增 `sp.power_onecorrelation`（Fisher z），`sp.power("onecorrelation")` 也可用，与 Stata 18 `power onecorrelation` 差 ≤ 1e-11（n=50、ra=.3 时 0.564367638964；求 N 得 85）。logistic 回归的功效设计（`wp.logistic`）是新功能，留待后续 |
| C6 | 未做 | 新功能（Bayes 因子检验），留待后续一轮 |
| C7 | 未做 | 报告的说法有一处不对：贝叶斯多项 logit 已有，即 `sp.bayes_regress(model="mlogit")`。相邻类别有序模型和贝叶斯 Cox 是新功能，留待后续一轮 |
| C8 | 不是问题 | 1.47.0 已有：`sp.tab(output="dataframe").attrs["test"]` 含 chi2、pvalue、df、LR；`sp.pwcorr(output="dataframe").attrs["pvalues"]`；`sp.cor_test` 给出 t、p 和 Fisher-z 区间 |
| D1 | 部分修复（StatsPAI 495cad4e2，未发布） | ologit、oprobit、mlogit、clogit 的 `diagnostics` 键名改为与 `sp.logit` 相同（`Pseudo R-squared`、`Log-Lik. (null)`，另加 `LR chi2`、`Prob > chi2`），旧键名仍可读，带 `DeprecationWarning`。nbreg、zinb 的键名和常数项名（`Intercept` / `_cons` / `const`）还没统一，改名要走弃用流程，留给负责人决定 |
| D2 | 此前已修 | 主分支 `sp.zip_model` / `sp.zinb` 接受 `C()` 项 |
| D3 | 部分修复（StatsPAI 495cad4e2，未发布） | `MEGLMResult.std_errors` 主分支已有，本轮加测试确认等于 `.bse`；`PathAnalysisResult.tidy()` 现在可用（项名如 "m ~ x"、"ind := a*b"）。`brant_test` 是属性、`ph_test` 是方法的命名差别没有改，改名要走弃用流程，这一轮不动 |
| D4 | 已修（StatsPAI 495cad4e2，未发布） | `cut_prior_var` 的文档改为覆盖 oprobit 和 ologit，并写明 −cut1 用 `prior_mean` / `prior_var` 中 Intercept 那一项 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.zinb` 停在较低的局部极大值（1.47.0 和主分支都在）。** 第 8 章 ZINB，`absenteeism` 865 行。
   ```python
   import statspai as sp
   from hrpa_data import read                      # books/mcnulty-people-analytics/hrpa_data.py
   d = read("absenteeism")
   x = ["tenure", "is_manager", "performance_rating"]
   r = sp.zinb("days_absent ~ tenure + is_manager + performance_rating", data=d, inflate=x)
   r.diagnostics["Log-Likelihood"]   # -2811.6132
   r.params["inflate_const"]         # -0.9499；ln_alpha -0.5118
   ```
   Stata：
   ```stata
   zinb days_absent tenure is_manager performance_rating, inflate(tenure is_manager performance_rating)
   * e(ll) = -2811.3288；[inflate]_cons = 2.4843；/lnalpha = -0.4697
   matrix b0 = (<StatsPAI 的估计>)
   zinb ..., inflate(...) from(b0, copy)      // 1 次迭代就收敛在 -2811.6132
   ```
   两个点都是局部极大值，Stata 的对数似然高 0.284，是 MLE。计数方程的系数相差 1e-3 量级，膨胀方程完全不同
   （截距 −0.95 对 2.48，`performance_rating` −0.83 对 −1.65），α 0.599 对 0.625。原因：`zeroinflated.py`
   只从一个起点（log(y+1) 的 OLS、膨胀系数全 0、α = 1）跑 BFGS，然后做 Newton 修正；Stata 先拟合 NB 和
   膨胀方程的 logit 作为起点。建议加 Stata 式起点（或多起点取对数似然最大者），并在结果里报告。ZIP 一致（✅）。

2. **A2 1.47.0 的 `OrderedResult.brant_test` 不是 Brant 检验（主分支已修，待发布）。** 第 7 章，`soccer` 2,291 行。
   ```python
   m = sp.ologit("discipline ~ n_yellow_25 + n_red_25 + C(position) + C(country) + C(level) + C(result)", data=s)
   m.brant_test["_omnibus"]   # chi2 5.30, df 8；n_red_25 1.07
   ```
   Stata（spost13）：`ologit ...; brant, detail` → 总体 χ²(8) = 14.16（p = 0.078），`n_red_25` 1.83。
   CHANGELOG `[Unreleased]` 已记录"现按 spost13 `brant` 的做法计算"，发布后本例应变为 ✅。

## B. 与 Stata 不一致 / 默认值不同

1. **B1 `sp.power_ols` 是正态近似（1.47.0 和主分支都在）。** 第 11 章 `wp.regression(n = 100:300, p1 = 2, p2 = 1, f2 = 0.05)`。
   ```python
   sp.power_ols(n=[100, 200, 300], effect_size=0.05**0.5, n_covariates=1).power
   # 0.600124, 0.882280, 0.971289
   ```
   ```stata
   power rsquared 0 `=0.05/1.05', ncontrol(1) n(100 200 300)
   * 0.600239, 0.882359, 0.971314（= 非中心 F(1, n−3)，λ = n f²，WebPower 同此）
   ```
   `power.py` 里 `se = sigma*sqrt(1-r2_other)/sqrt(n-k-1)`，再用 z 临界值算功效。小样本时差得更多。建议用
   精确的非中心 t / F（`sp.power_ttest` 已经这样做，且与 Stata 一致）。

## C. 缺功能

- **C1** 伪 R²：`DescTools::PseudoR2` 的 Cox–Snell、Nagelkerke、Tjur 只能从 `.diagnostics` 的对数似然和拟合概率手算
  （本书 `mpfit.pseudo_r2`；与 Stata 由 `e(ll)`、`e(ll_0)` 算的一致）。
- **C2** Lipsitz、Pulkstenis–Robinson 检验（有序 logistic 的拟合优度）。Stata 也没有内置，本书未覆盖。
- **C3** `AER::dispersiontest`：主分支已加 `sp.dispersiontest`，待发布。`check_zeroinflation`（观测零个数与预测零个数之比）没有。
- **C4** 剖面似然置信区间：书里 `exp(confint(full_model))` 是剖面似然区间（如 `customer_rate` 的 OR 0.11–0.78），
  StatsPAI 只有 Wald（0.13–0.85）。Stata 也只有 Wald，本书比较 Wald 并在 markdown 说明。
- **C5** 功效：`sp.power` 没有相关系数和 logistic 回归的设计。
- **C6** Bayes 因子：`sp.bayes_factor` 只比较已拟合的模型；没有 JZS t 检验、相关、列联表的 Bayes 因子
  （书用 `BayesFactor` 包）。
- **C7** 贝叶斯：没有多项 logit、相邻类别模型和 Cox 模型（Stata `bayes:` 有 `mlogit`，没有后两者）。
- **C8** `sp.tab(..., chi2=True)` 的 χ² 只能从文本里解析（本书用正则）；`sp.pwcorr` 不给相关检验的统计量和置信区间。

## D. 文档和不便（不影响数值）

- **D1** `.diagnostics` 键名和常数项名不统一（见上表），写通用代码要逐个模型判断。
- **D2** `sp.zip_model(..., inflate=["C(is_manager)"])` 在 1.47.0 报"not found among the columns"；主分支已接受 `C()` / `I()`。
- **D3** `MEGLMResult` 没有 `.std_errors`（只有 `.bse`）；`PathAnalysisResult.tidy()` 报 MethodIncompatibility，参数表在 `.params`；
  `OrderedResult.brant_test` 是属性、`CoxResult.ph_test()` 是方法。
- **D4** `cut_prior_var` 的文档写"ordered probit"，但 `model="ologit"` 同样用它（log 切点间距的正态先验），
  而 `-cut1` 的先验来自 `prior_mean` / `prior_var`；为在 Stata 里写出同样的先验，要读源码（`mcmc/_models.py`）。
- 另见其他书已报的：`sp.pwcorr(output="numeric")` 返回文本；Kendall 的 `estimates` 只有 tau_a（本书用
  `.statistic` 即 tau_b）；`sp.sumstats(stats=["var"])` 要写 `"variance"`，`output="dataframe"` 返回字符串。

## 不是 StatsPAI 的问题

- **ex14_7_var（❌）是 Stata 的链没有收敛。** `bayes: melogit` 在 1,000 次约会、446 人的子样本上，随机截距方差的
  链停在 0.04 附近（效率 0.004；从初值 3 出发也一样，2 万次抽样），而同一样本的 ML 估计是 3.25（`melogit`，
  自适应积分）。StatsPAI `sp.bayes_mixed` 的后验均值 3.30 与似然一致；固定效应两边在 MC 误差内一致（🎲）。
- **ex14_3（❌）是 Stata `bayes: ologit` 的链混合很差。** 即使系数和切点分块、抽 5 万次，效率仍约 0.002，
  MCSE 被低估：`n_red_25` 的后验均值 0.010，ML 估计 0.085（后验标准差 0.21）；StatsPAI 0.103、`n_yellow_25`
  0.124（ML 0.122），都在 ML 旁边（平坦先验、100 行时理应如此）。
- **Stata `bayes, gibbs`** 不允许同一方程的系数用不同的正态先验（信息先验的模型改用默认 MH，2 万次）。
- **RMSEA**：StatsPAI（与 lavaan 相同）用 N，Stata 用 N−1，比值 √(N/(N−1)) = 1.000237（⚠️，定义不同）。
- **`power onemean ..., power(0.8)` 之后的 `r(power)` 是目标功效 0.8**，不是 n = 34 时的实际功效；本书再算一次。
  `wp.t` 报实数 n = 33.367（StatsPAI 的 `params["n_exact"]` 相同），StatsPAI 和 Stata 取整为 34。
- **`cox.zph`**（survival ≥ 3.0）是得分检验，按项合并因子的哑变量；Stata `estat phtest` 是旧的近似检验。
  StatsPAI 两种都有（`ph_test()` / `ph_test(method="approx")`），近似检验与 Stata 一致（✅）。
- **贝叶斯章节的样本**：书用 R 的 `set.seed(123)` 抽 100 行，Python 无法复现，改用 NumPy 抽样并以 CSV 共享，
  所以后验与书上印的不同；`brms` 的平坦 / Student-t 默认先验改成两边都用 N(0, 10,000)。
- **`glm.nb` 的标准误**（固定 θ 的 IRLS）和 **`nnet::multinom` 的收敛容差**与 ML 解略有差别，本书比的是 StatsPAI 和 Stata。
- **Stata `sem`** 在观测变量名大写开头时要加 `latent()`；默认标准误用观测信息阵，本书加 `vce(eim)` 以对上 lavaan。
