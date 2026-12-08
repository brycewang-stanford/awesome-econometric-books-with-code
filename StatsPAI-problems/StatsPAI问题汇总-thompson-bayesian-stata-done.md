# StatsPAI 问题汇总 — Thompson《Bayesian Analysis with Stata》（2014）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP（`bayes:`、`bayesmh`）
  和书中作者自己的 Mata 抽样器（第 12 章 `BLASSO`）。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：没有贝叶斯 / MCMC 方面的条目，下面各条都不在里面。
  也查了 StatsPAI 主分支源码（`fc0722aeb`）：`bayes_mixed` 仍对“每组一个观测”一律报错、仍没有
  `trials=`；`statspai.mcmc` 仍没有公开的“自定义对数后验”抽样器（`_core.random_walk_metropolis` 是私有的）。
- 范围：作者的 do 文件 `chapter2.do`–`chapter12.do`（第 1 章只有两张图）。脚本在
  [`books/thompson-bayesian-stata/`](../books/thompson-bayesian-stata/)，逐例报告见
  [`parity/PARITY.md`](../books/thompson-bayesian-stata/parity/PARITY.md)（41 ✅ · 0 ⚠️ · 0 ❌ · 8 🎲）。
  🎲 是 MCMC 后验均值，两边随机数不同，按 3 × √(MCSE_StatsPAI² + MCSE_Stata²) 判断。
- 复现数据：`read(...)` 来自 `books/thompson-bayesian-stata/bas_data.py`（下载 Stata Press 的
  `bas.zip` 到 `~/.cache/bas-data`）。

**结论**：凡是两边都能表达的模型，数值全部一致（确定性的 41 项到 1e-4 以内，8 个 MCMC 后验均值都在
蒙特卡洛误差内）。本书的问题都是 **缺功能 / 拒绝了可以拟合的模型**，没有发现算错的数。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.bayes_mixed` 对“每组只有一个观测”一律报 `DataInsufficient`，包括 Poisson / logit：观测层随机效应（过度离散）是可识别的，`sp.multilevel.mepoisson` 和 Stata `bayes: mepoisson ... \|\| obs:` 都能拟合 | 不必要的拒绝 | 9 |
| B2 | `sp.nbreg` 在 α → 0（数据欠离散）时抛出 numpy 原始警告 `RuntimeWarning: invalid value encountered in sqrt`，没有说明是 α 落在边界 | 提示信息 | 3 |
| C1 | `sp.bayes_mixed` 没有 `trials=`（分组二项数据），只能把 21 行展开成 831 行 0/1 数据；`sp.bayes_regress` 和 `sp.multilevel.melogit` 都有 `trials=` | 缺功能 / 不一致 | 7 |
| C2 | 没有对“用户自己写的对数似然 / 对数后验”抽样的公开函数（Stata `bayesmh, likelihood(llf())` / `llevaluator()`，书中的 `mcmcrun`） | 缺功能 | 3, 5, 8 |
| C3 | 没有贝叶斯非线性回归（书中儒艮生长曲线 y = α − β γˣ） | 缺功能 | 8 |
| C4 | `sp.bayes_regress(model="ologit")` 的切点先验只能是“首切点 + 对数间距 ~ N(0, `cut_prior_var`)”，不能像 Stata 那样给切点本身设先验，也不能给间距设 gamma 先验（书中的设定） | 缺功能（先验不够灵活） | 6 |
| C5 | Poisson 模型只能给 log λ 正态先验，没有 Poisson–gamma 共轭（gamma 先验放在 λ 上），书中第 3 章的先验无法表达 | 缺功能 | 3 |
| C6 | 没有贝叶斯多元正态（非结构协方差）、年龄–时期–队列（随机游走先验）、测量误差、两成分混合、复发事件模型 | 缺功能 | 8, 11 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 8 条逐条处理完毕：4 条已修，4 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_multilevel_mcmc.py` 和 `tests/test_book_dec08_count.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | 每组只有一行时，`sp.bayes_mixed` 对 Poisson 和带 `trials` 的二项 logit 放行（观测层随机效应可识别）；normal、Bernoulli logit、negbin 和带随机斜率的情形仍拒绝，并各自说明原因。用观测层 Poisson 的网格积分精确后验检验 |
| B2 | 已修（StatsPAI 495cad4e2，未发布） | α 落在边界时，系数方差取 Poisson 极限，ln_alpha 行为 NaN，不再抛 numpy 的 sqrt 警告；改发一条说明模型退化为 Poisson 的 `RuntimeWarning`，并设 `model_info["dispersion_at_boundary"]`。与 Stata `nbreg y [fw=f]` 一致：_cons .598939022653（SE .0215866445888），ll −1840.12564904 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.bayes_mixed` 新增 `trials=`，用二项似然。`trials` 全为 1 时与 Bernoulli 链逐位相同；另有精确后验网格检验 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | 新增 `sp.bayes_custom(logpost, init, ...)`，对应 Stata `bayesmh, llf()` / `llevaluator()`：多元正态随机游走 Metropolis，提议协方差取后验众数处的负 Hessian 逆，burn-in 期间自适应调整，支持多链和续跑。两参数 logit 的网格积分精确后验检验：均值在 4 个 MCSE 以内，sd 误差在 5% 以内 |
| C3 | 未做 | 专门的贝叶斯非线性回归函数是新功能，留待后续一轮。现在可以用本轮新增的 `sp.bayes_custom` 自己写儒艮生长曲线的对数后验 |
| C4 | 未做 | 新功能（切点本身的先验、间距的 gamma 先验），留待后续一轮 |
| C5 | 未做 | 新功能（Poisson–gamma 共轭先验），留待后续一轮 |
| C6 | 未做 | 新功能（贝叶斯多元正态、APC、测量误差、两成分混合、复发事件模型），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 静默行为 / 提示信息

1. **B1 观测层随机效应被拒绝。** 书中 9.3 节（沙门氏菌数据，18 个观测）：
   ```python
   import numpy as np, statspai as sp
   from bas_data import read
   salm = read("salm")
   salm["x1"] = np.log(salm["x"] + 10); salm["x2"] = salm["x"] / 100
   salm["obs"] = np.arange(1, 19)
   sp.multilevel.mepoisson(salm, y="y", x_fixed=["x1", "x2"], group="obs", nAGQ=7)
   # x1 .3125, x2 -.0978, _cons 2.1722, var(_cons) .04909  —— 与 Stata mepoisson 一致
   sp.bayes_mixed("y ~ x1 + x2", data=salm, group="obs", family="poisson",
                  prior_var=1e6, re_prior=(0.002, 1.0))
   # DataInsufficient: Every group has a single observation; the random effects
   # are not separable from the errors.
   ```
   Stata：
   ```stata
   bayes, prior({y:}, normal(0,1e6)) prior({U0:sigma2}, igamma(0.001,0.001)): mepoisson y x1 x2 || obs:
   ```
   可以运行。报错信息只对 `family="normal"` 成立（正态误差与正态随机效应不可分）；Poisson、logit
   （二项分组）没有单独的误差项，观测层随机效应正是 WinBUGS / Stata 处理过度离散的标准写法。
   源码 `mcmc/mixed.py` 第 705 行的 `if n_groups == n` 检查不区分 `family`。建议只在
   `family="normal"` 时拒绝。

2. **B2 `sp.nbreg` 的原始 numpy 警告。** 书中 3.8 节，息肉计数（均值 1.820，方差 1.783，欠离散）：
   ```python
   sp.nbreg("y ~ 1", data=d)   # d：polyp 按频数 f 展开，1,179 行
   # .../statspai/regression/count.py:1982: RuntimeWarning: invalid value encountered in sqrt
   #   se_ln_dispersion = float(np.sqrt(vcov_joint[k, k]))
   ```
   `_cons` .598939（SE .0215866）与 Stata 一致；Stata 也报 `/lnalpha` −22.67、标准误缺失。问题只是
   提示方式：建议捕获这种情况，给出“α 在边界 0 上，数据没有过度离散，NB 退化为 Poisson”的说明。

## C. 缺功能

1. **C1 `bayes_mixed` 没有 `trials=`。** 书中 7.4 节列联试验（broomrape，21 个培养皿，每皿 n 粒种子、
   y 粒发芽）。`sp.multilevel.melogit(..., trials="n")` 与 `sp.bayes_regress(..., trials="n")` 都接受
   分组二项数据，`sp.bayes_mixed` 不接受，只能用 `expand` 把数据展开为 831 行 0/1 观测（似然相同，
   但每次迭代多 40 倍计算）。

2. **C2 没有通用的自定义后验抽样器。** 书的主线是“自己写 `logpost`，交给 `mcmcrun`”：第 3 章
   gamma 先验下的 Poisson 率、第 5 章 β 受体阻滞剂荟萃分析（22 个试验风险 + 一个比值比的手写
   后验）、第 8 章非线性回归。Stata 18 用 `bayesmh, likelihood(llf(...))` 或 `llevaluator()` 都能做，
   本书第 4.6 节的拉普拉斯似然就是这样在 Stata 端写的。StatsPAI 内部已有
   `statspai.mcmc._core.random_walk_metropolis`，建议公开一个 `sp.bayes_custom(logpost, init, ...)`
   之类的接口，返回与 `bayes_regress` 同样的结果对象（`tidy()`、`mcse`、诊断）。

3. **C3 没有贝叶斯非线性回归。** 儒艮数据 y = α − β γˣ，书中先验 α, β ~ N(0, 10⁶)、γ ~ U(0.5, 1)、
   τ ~ gamma(0.001, 0.001)。目前只能比对最小二乘 `sp.nls`（与 Stata `nl` 完全一致）。

4. **C4 有序 logit 的切点先验。** `sp.bayes_regress(model="ologit")` 的先验是首切点与对数间距
   ~ N(0, `cut_prior_var`)。书中是首切点 N(0, 1)、间距 gamma(5, 0.2)；Stata `bayes: ologit` 的先验
   直接放在 `{cut1}`…`{cutK}` 上。三方没有两方能写成同一个模型，所以本书的贝叶斯有序 logit 只打印、
   不比对（最大似然 `sp.ologit` 与 Stata `ologit` 一致）。建议允许 `cut_prior="normal" | "gaps_gamma"`
   或直接接受每个切点的均值 / 方差。

5. **C5 没有 Poisson–gamma 共轭。** `model="conjugate"` 只覆盖正态回归。书中 3.2 节的闭式后验
   （λ ~ Gamma(3, scale 0.3)）只能手算；3.4 节的 MH 抽样也因此两边都改用 log λ ~ N(0, 100)。

6. **C6 没有的贝叶斯模型。** 第 8.4 节颌骨生长（4 个时点的多元正态，Wishart 先验）；第 11 章喉癌
   年龄–时期–队列模型（随机游走先验）、肌酐清除率测量误差模型、4,360 个基因的两成分混合、哮喘
   复发事件模型。这些在书中都靠 WinBUGS 运行。

## 不是 StatsPAI 的问题

- **Stata 的 `expand f` 会保留 f = 0 的行**（`expand` 对小于 1 的倍数保留原观测），息肉数据因此多出
  3 行（1,182 对 1,179）。do 文件先 `drop if f == 0`。
- **Stata `bayesmh` 的 `llf()` 里 `{xb: x}` 只有一个变量时被当成单个参数 `{xb:x}`**，常数项
  `{xb:_cons}` 不进似然、只剩先验（模型摘要把它列为 “Hyperprior”）。do 文件把线性预测写成
  `{xb:_cons} + {xb:x}*x`。
- **本机 Stata 18 没有 `bayesselect`**，第 12 章贝叶斯 lasso 的 Stata 参照用的是书中作者自己的 Mata
  抽样器 `BLASSO`（原样拷入 `stata/ch12.do`），其蒙特卡洛标准误用 50 批均值法计算。
- **作者的 `mcmcstats` 用 Stata `centile` 求分位数、用 AR(1)（`prais`）估计均值标准误**；
  `sp.mcmc_summary` 用 coda 的定义（R type-7 分位数、谱密度标准误）。同一条链上两边用同一定义
  （`pchain.ado` 的 type-7 分位数）比对，全部一致；`mcmcgeweke`（AR(1) 标准误）与 `sp.geweke_diag`
  （谱密度）定义不同，只打印。`sp.gelman_rubin` 是 coda 的 `gelman.diag`（含 Brooks–Gelman 自由度
  校正），在 Mata 里按同一公式计算，一致到 1e-15；书中的 `mcmcbgr` 是 Brooks–Gelman 区间版本的图。
- **第 10 章直接模拟的边际似然有蒙特卡洛误差**：M1 的闭式值 −1222.5330，两边 50 万次模拟分别为
  −1222.5270（StatsPAI 侧 NumPy）和 −1222.5445（Stata），都在 2 个标准误内。这是书中方法本身的
  误差。
- **1.47.0 的 `MEGLMResult.std_errors` 是 `None`**（只有 `bse`），本书用 `bse` 包了一层；
  `[Unreleased]` 已经补上 `MEGLMResult.vcov()` 和 `.std_errors`，不再报告。
- **书中数字与本移植不同的原因**：第 5、7、10 章的模拟数据和链由 NumPy 抽取（两边读同一份 CSV），
  与书中 Stata 随机数不同；书中的 MCMC 结果本身也有蒙特卡洛误差。
