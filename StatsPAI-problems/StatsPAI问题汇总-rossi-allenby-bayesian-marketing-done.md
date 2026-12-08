# StatsPAI 问题汇总 — Rossi, Allenby & McCulloch《Bayesian Statistics and Marketing》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：下面各条在主分支上仍然
  存在（`src/statspai/mcmc/mixed.py` 的 `_FAMILIES = ("normal", "logit", "poisson")`；
  `bayes_mnprobit` 仍只收决策者变量；`bayes_mixture` 仍是单变量回归混合；`[Unreleased]` 没有相关条目）。
- 范围：书没有逐章脚本，代码就是作者的 R 包 bayesm 3.1-7（第 2 版对应的发行版）各函数帮助页里的
  例子和两篇 vignette。脚本在
  [`books/rossi-allenby-bayesian-marketing/`](../books/rossi-allenby-bayesian-marketing/)，逐例报告见
  [`parity/PARITY.md`](../books/rossi-allenby-bayesian-marketing/parity/PARITY.md)
  （34 项：27 ✅ · 7 🎲 · 0 ⚠️ · 0 ❌）。🎲 是 MCMC 后验均值，在三倍蒙特卡洛标准误内一致。
- 复现数据：`read(...)` 来自 `books/rossi-allenby-bayesian-marketing/bsm_data.py`（从 CRAN 的 GitHub
  镜像下载 bayesm 3.1-7 的 `data/` 到 `~/.cache/bsm-data`）。帮助页中用 `set.seed(66)` 模拟的数据
  （`runireg`、`rbprobitGibbs`、`rsurGibbs`、`rivGibbs`）在脚本里用 NumPy 按同一设计抽一次，
  Stata 读同一份 CSV。
- **所有对照了的数字都一致**：没有数值差异类问题。共轭后验（`runireg`）和对数边际似然是闭式，
  与 Stata Mata 相差 1e-12 以内；`bayes_regress`（共轭、probit、负二项）、`bayes_mixed`、`bayes_sur`、
  `bayes_ivreg` 的后验均值与 Stata `bayesmh` / `bayes:` 都在三倍蒙特卡洛标准误内（最大
  |Δ|/MCSE 1.82）。下面是接口、文档问题和缺功能。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | 逆 Wishart 先验的两种写法：`bayes_mixed(re_prior=(df, scale))` 是 IW(df, df·scale)，`bayes_sur` / `bayes_ivreg(sigma_prior=(df, scale))` 是 IW(df, scale)（与 chan-koop 文件 B3 同一问题，这里 `bayes_ivreg` 也属后一种） | 接口不一致 | 3, 5, 7 |
| B2 | `bayes_ivreg` 文档说 bayesm `rivGibbs` 的默认先验是 `sigma_prior=(3, 1.0)`，而 `rivGibbs.Rd` 写的是 ν = 5、V = ν I | 文档 | 7 |
| C1 | 没有贝叶斯条件 logit（选项属性变量，`rmnlIndepMetrop`）；`bayes_regress(model="mlogit")` 只收决策者变量 | 缺功能 | 3 |
| C2 | `bayes_mnprobit` 只收决策者变量，书中 `rmnpGibbs` 的例子是选项属性变量（价格对基准选项差分） | 缺功能 | 4 |
| C3 | 没有分层贝叶斯多项 logit（`rhierMnlRwMixture`：正态混合异质性分布、系数符号约束；`rhierMnlDP`） | 缺功能 | 5 |
| C4 | `bayes_mixed` 没有负二项族（`rhierNegbinRw`；Stata 有 `bayes: menbreg`） | 缺功能 | 5 |
| C5 | `bayes_mixed` 只有一个共同误差方差，不能给每组各自的 τᵢ（`rhierLinearModel` / `rhierLinearMixture`），Δ 的先验也不能按 V_β 缩放 | 缺功能 | 3, 5 |
| C6 | 没有多元正态混合（`rnmixGibbs`、`rDPGibbs`；`bayes_mixture` 只做单变量回归混合）、量表使用模型（`rscaleUsage`）、非位似 logit（`llnhlogit`）、Dirichlet 过程误差的 IV（`rivDP`） | 缺功能 | 3, 4, 5, 7 |


## 处理结果（StatsPAI main，2026-12-08）

本报告的 8 条逐条处理完毕：1 条已修，1 条已补文档，1 条不是问题，5 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_multilevel_mcmc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已补文档（StatsPAI 495cad4e2，未发布） | `bayes_mixed` 的 `re_prior` 与 `bayes_sur` / `bayes_ivreg` 的 `sigma_prior` 三处 docstring 互相引用，写明各自与 Stata `iwishart(d, df, S)` 的对应关系和换算：`sigma_prior=(df, S)` 等于 `re_prior=(df, S/df)`。数值不变 |
| B2 | 不是问题 | StatsPAI 的文档与 bayesm 的代码一致：bayesm 3.1-7 `rivGibbs_rcpp.R` 在不给 `Prior` 时用 ν = 3、V = I。写 ν = 5、V = νI 的是 `rivGibbs.Rd`，与它自己的代码不符 |
| C1 | 未做 | 新功能（贝叶斯条件 logit），留待后续一轮 |
| C2 | 未做 | 新功能（`bayes_mnprobit` 的选项属性变量），留待后续一轮 |
| C3 | 未做 | 新功能（分层贝叶斯多项 logit），留待后续一轮 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `bayes_mixed(family="negbin")`（别名 nbreg / negative_binomial / nb）：NB2 似然，对 log(1/α) 做随机游走，`size_prior` 的约定与 `bayes_regress` 相同，支持 `inits` 和 `continue_from`。用 3 维网格的精确后验检验，sd 误差在 5% 以内；模拟数据上与 `sp.menbreg` 的 ML 结果接近 |
| C5 | 未做 | 新功能（分组误差方差、按 V_β 缩放的 Δ 先验），留待后续一轮 |
| C6 | 未做 | 新功能（多元正态混合、量表使用模型、非位似 logit、DP 误差 IV），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 接口和文档问题

1. **B1 逆 Wishart 先验的两种约定。** 三个函数的文档：
   - `bayes_mixed`：`re_prior : (df, scale)` — "``D ~ InvWishart(df, df * scale)``"
   - `bayes_sur`：`sigma_prior : (df, scale)` — "``Sigma ~ InvWishart(df, scale)``"
   - `bayes_ivreg`：`sigma_prior : (df, scale)` — "``Sigma ~ InvWishart(df, scale)``"

   bayesm 的默认先验在三处都是 IW(ν, ν I)：`rhierLinearModel` 的 V_β ~ IW(nvar + 3, (nvar + 3) I)、
   `rsurGibbs` 的 Σ ~ IW(nreg + 3, (nreg + 3) I)、`rivGibbs` 的 Σ ~ IW(5, 5 I)。照此写出的 StatsPAI 代码：
   ```python
   sp.bayes_mixed(..., re_prior=(6, 1.0))      # cheese：IW(6, 6 I)
   sp.bayes_sur(..., sigma_prior=(5, 5.0))     # IW(5, 5 I)
   sp.bayes_ivreg(..., sigma_prior=(5, 5.0))   # IW(5, 5 I)
   ```
   同样形状的元组，第二个数在 `bayes_mixed` 里要除以 df，在另两个里不除；写错不会报错，只是先验
   尺度放大或缩小 df 倍。三处与 Stata（`iwishart(d, df, S)`，S 即尺度矩阵）对照后后验均值都一致，
   说明文档描述的就是实现，问题只在约定不统一。
   建议：统一成一种（Stata 的 S 约定更常见），或者在 `bayes_mixed` 改用不同的参数名。

2. **B2 `bayes_ivreg` 文档里的 bayesm 默认值。** 文档：
   "R ``bayesm::rivGibbs`` defaults to an identity scale, ``sigma_prior=(3, 1.0)``"。
   bayesm 3.1-7 的 `man/rivGibbs.Rd`（Argument Details）写的是
   "`nu`: d.f. parameter for Inverted Wishart prior on Sigma (def: 5)"、
   "`V`: 2 x 2 location matrix for Inverted Wishart prior on Sigma (def: nu*I)"，即 IW(5, 5 I)，对应
   `sigma_prior=(5, 5.0)`。本机没有装 R 的 bayesm，未能核对其 R 源码；若源码与帮助页一致，
   StatsPAI 的文档需要改。本书第 7 章按帮助页用 `(5, 5.0)`，Stata `iwishart(2, 5, 5*I(2))`，两边一致。

## C. 缺功能

1. **C1 贝叶斯条件 logit。** 概览 vignette 的 margarine 例子（4,470 次购买、10 个选项、价格 +
   9 个选项截距 + 收入、家庭人数与选项哑变量的交互，共 28 个系数）用 `rmnlIndepMetrop`。StatsPAI
   的极大似然 `sp.clogit` 与 Stata `clogit` 完全一致（✅），但没有贝叶斯版本：
   `bayes_regress(model="mlogit")` 只收决策者变量（case-specific），不能放随选项变化的价格。
   Stata 有 `bayes: clogit`。
2. **C2 多项 probit 的选项属性变量。** `rmnpGibbs.Rd` 的例子：p = 3，两个选项属性变量
   （`createX(..., DIFF=TRUE, base=p)`），β = (−1, 1, 1, 2)。`sp.bayes_mnprobit("choice ~ x1 + x2")`
   的文档："The regressors describe the decision maker; every non-base category gets its own
   coefficients."，无法写这个模型。
3. **C3 分层贝叶斯 MNL。** `rhierMnlRwMixture` 在 margarine（6 个品牌、≥5 次购买的家庭）和 camera
   （332 人 × 16 次选择）上运行，异质性分布是正态混合，Constrained MNL vignette 还对价格系数加符号
   约束；`rhierMnlDP` 用 Dirichlet 过程。StatsPAI 没有对应函数（Stata `cmmixlogit` 是经典估计）。
4. **C4 分层负二项。** `detailing.Rd` 的 `rhierNegbinRw`（1,000 名医生、23,000 个月度处方数）。
   `sp.bayes_mixed(family="negbin")` 报 `Unknown family 'negbin'. Available: normal, logit, poisson.`
   这里只对照了混合（pooled）负二项：`sp.nbreg` 与 Stata `nbreg`（✅），`bayes_regress(model="negbin")`
   与 `bayes: nbreg`（🎲）。
5. **C5 分层线性模型的组别误差方差。** `rhierLinearModel`（cheese 88 个零售商；orangeJuice 83 家
   门店）给每个单位一个误差方差 τᵢ ~ ν s²ᵢ/χ²_ν，Δ 的先验是 N(Δ̄, A⁻¹ ⊗ V_β)。`bayes_mixed` 只有
   一个共同的 `sigma2`，固定效应先验是独立正态。这里两边（StatsPAI、Stata `bayes: mixed`）都拟合
   共同方差模型对照，与 bayesm 的结果不是同一模型。
6. **C6 其它 bayesm 模型。** `rnmixGibbs` / `rDPGibbs`（多元正态混合；`bayes_mixture` 是单变量回归
   混合）；`rscaleUsage`（customerSat 的量表使用模型）；`llnhlogit`（非位似 logit 的似然）；
   `rivDP`（误差为 Dirichlet 过程混合的 IV）。Stata 也没有这些模型。

## 不是 StatsPAI 的问题

- **Stata `bayes: mixed` 混合很慢。** cheese 分层线性模型（88 个零售商、3 个随机系数）：Stata 把
  固定效应和随机效应放在不同的 Gibbs 块里，10,000 次抽样后 lprice 的后验均值 −2.254（MCSE .013），
  与 StatsPAI 的 −2.199（MCSE .001）相差 4.3 个 MCSE；REML 估计是 −2.195。改为 50,000 次每 5 次取
  一次后 Stata 是 −2.175，一致（🎲，最大 1.82）。StatsPAI 从积分掉随机效应的条件分布抽固定效应，
  有效样本数接近抽样数。
- **两个分层模型没有对照成。**
  - bank 的简化 `rhierBinLogit`（14 个固定属性、两个利率属性的随机系数，IW(5, 5 I)）：Stata
    `bayes: melogit` 10,000 次抽样约 15 分钟，最小效率 0.0018，后验均值与 StatsPAI 相差 5–7 个 Stata
    自报的 MCSE（Med_FInt 1.593 / 1.657，Low_FInt 3.216 / 3.349，var(Low_FInt) 1.730 / 2.043），但
    Stata 链的有效样本只有约 20，MCSE 不可信；用作裁判的极大似然 `melogit ..., intmethod(laplace)` 迭代
    100 多步仍 "not concave"，没收敛。`sp.melogit` 的文档写明固定部分总会加常数项（"intercept added automatically"），不能拟合这个无常数模型，
    所以也没法用它做锚点。StatsPAI 自己的链 ESS 约 90–430（已有 ConvergenceWarning）。结论：
    **未判定**，只展示 StatsPAI 的后验；不能据此说 StatsPAI 有错。
  - orangeJuice 的 `rhierLinearModel`（14 个随机系数、14 × 14 无结构协方差）：Stata `bayes: mixed`
    跑了 80 分钟没结束，已终止。逐店 OLS（83 × 14 个系数）对照一致（✅）。StatsPAI 提示 bayesm 的
    IW(17, 17 I) 先验占各方差分量平方和的 46–94%——这是书中先验本身的性质，提示是有用的。
- **Stata 的其它细节**（记录备查）：`bayesmh` 在 `mvnormal` 似然下 SUR 系数块不能用 Gibbs
  （"Gibbs sampling not supported"），改为 MH；`rivGibbs` 的联合模型可以直接写成
  `bayesmh (y lprice ...) (lprice lwhprice ...), likelihood(mvnormal(...))`，因为 (e₁, e₂) → (x, y) 的
  雅可比为 1；`bayes: mixed` 的随机效应顺序是 `{U0}` 截距在前；`import delimited` 默认把变量名改成
  小写，要加 `case(preserve)`；Stata 没有贝叶斯多元 probit / 多项 probit，Scotch 只对照了 21 个单变量
  probit（截距 = Φ⁻¹(份额)）。
- **原书代码本身**：例子都在 `if(0) { ... }` 里，`R CMD check` 不运行；`tuna.Rd`、`orangeJuice.Rd`
  没有设定 `R`（移植用 20,000 和 5,000 次）；`set.seed(66)` 的 R 随机数无法在 NumPy / Stata 复现，
  模拟例子用 NumPy 重抽、两边读同一份 CSV。帮助页只写章号不写版次（与第 1 版章号一致）。
