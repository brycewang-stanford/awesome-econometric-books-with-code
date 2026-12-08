# StatsPAI 问题汇总 — Ramírez-Hassan《Introduction to Bayesian Econometrics: A GUIded Toolkit using R》（在线版）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：下面各条都没有出现在
  `[Unreleased]` 里；主分支上 `sp.bvar` 仍只有 Minnesota 先验（`lambda1`–`lambda4`、`sigma`），`sp.stochvol`
  仍不接受回归元，`sp.bayes_mnprobit` / `bayes_regress(model="mlogit")` 仍只接受个体特征变量。
- 范围：作者在线书的 R 代码 `original/chapters/*.R`（第 1–4、6–14 章；第 5 章是 GUI，没有代码）。脚本在
  [`books/ramirez-hassan-bayesian-econometrics/`](../books/ramirez-hassan-bayesian-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/ramirez-hassan-bayesian-econometrics/parity/PARITY.md)（74 项：59 ✅ · 1 ⚠️ · 1 ❌ · 13 🎲；唯一的 ❌ 来自 Stata 一侧，见末节）。
- 复现数据：`read(...)` 来自 `bst_data.py`（作者 BSTApp 仓库固定提交 `349106c`，下载到 `~/.cache/bst-data`）；
  模拟数据用 NumPy 固定种子生成（`bhfit.py`），同一份 CSV 给 Stata 读。
- MCMC 结果按 🎲 比较：后验均值之差不超过两边 MCSE 合成标准误的 3 倍；从来不记为 ✅。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.bma(method="gprior")` 截距的后验标准差比 Stata `bmaregress` 大 3.6e-4（相对），斜率一致到 1e-11；文档没有说明截距方差的自由度约定 | 约定差异，未说明 | 10 |
| B2 | `sp.nbreg` 的离散参数 α 不在 `params` / `std_errors` 里（只在 `model_info["dispersion"]`，其标准误是 `se_lnalpha`），与 Stata `e(b)` 中的 `/lnalpha` 不对应 | 不便 | 6 |
| B3 | `sp.biprobit` 的参数名用 `eq1.` / `eq2.` 前缀，不用因变量名（Stata、`sp.sureg`、`sp.bayes_sur` 都用因变量名） | 命名不一致 | 7 |
| C1 | 贝叶斯多项 logit / probit 不能用备选项特定变量（条件 logit 形式的长数据）：`bayes_regress(model="mlogit")`、`bayes_mnprobit` 只接受个体特征 | 缺功能 | 6.5 |
| C2 | `sp.bvar` 只有 Minnesota 先验且 Σ 固定；没有独立 Normal–Wishart / 共轭 Normal–Wishart 先验，也不能设先验均值（书中 `bvartools` 例子在差分数据上取 0） | 缺功能 | 8.4 |
| C3 | `sp.stochvol` 不接受回归元（R `stochvol::svsample(designmatrix=)`），只能先做 OLS 再对残差拟合 | 缺功能 | 8.3 |
| C4 | `sp.bayes_mixed` 的 logit / Poisson 没有观测层正态误差（MCMCpack `MCMChlogit` / `MCMChpoisson` 的模型），正态族也没有 t 误差 | 缺功能 | 9 |
| C5 | 没有共轭多元回归（矩阵正态–逆 Wishart）的闭式后验和边际似然（`bayes_sur` 只有 Gibbs） | 缺功能 | 7.1 |
| C6 | 没有 Dirichlet–多项共轭模型，也没有 Dirichlet 分布的极大似然（R `sirt::dirichlet.mle`） | 缺功能 | 3.2 |
| C7 | 没有贝叶斯样本选择（Heckman）模型；没有贝叶斯/广义贝叶斯 IV 分位数回归、BETEL、贝叶斯合成 DID、贝叶斯模糊 RD、双稳健贝叶斯 | 缺功能 | 13 |
| C8 | 没有用户自定义模型的通用采样器（Gibbs / MH / HMC），也没有重要性抽样、粒子滤波、Poisson 变点模型 | 缺功能 | 4 |
| C9 | 没有 INLA、正态以外模型的变分贝叶斯、子抽样 MCMC（共识蒙特卡罗、SGLD） | 缺功能 | 12.5, 14.2 |
| C10 | `sp.bayes_bootstrap` 不能传入外部 Dirichlet 权重，无法与另一软件共用同一组权重做逐位对比 | 不便 | 6.10 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 13 条逐条处理完毕：7 条已修，1 条部分修复，4 条未做，1 条不改（2026-12-08 决定）；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_ramirez.py` 和 `tests/reference_parity/test_ramirez_bayes_conjugate_parity.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | 不只是约定差异：截距方差漏乘了经斜率传过来的收缩因子 g/(1+g)。修后与 Stata `bmaregress` 的 `e(V_bma)` 一致到 1e-9，书中截距 post_sd 由 0.033854 变为 0.033842。顺带修了 `always=` 列顺序与公式不同时后验均值互换的问题。Stata 对 always 项也加 g-prior，StatsPAI 用平坦先验，已写进 docstring，是否加选项留给负责人决定。负责人决定（2026-12-08）：always 项暂不加 g 先验选项，差异已写入文档 |
| B2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nbreg(...).model_info["ancillary"]` 给出 `/lnalpha` 与 `alpha`（NB1 为 `/lndelta`、`delta`）的系数、标准误和区间，summary 也打印。NB2：/lnalpha −0.45875538，SE 0.34669335，与 Stata 一致到 1e-6。`params` 不变，是否把 alpha 放进 `params` 留给负责人决定。顺带修了「LR test vs Poisson」：原来用 NB 的均值算 Poisson 似然，现为 24.697284901，等于 Stata `e(chi2_c)`。负责人决定（2026-12-08）：alpha 不放进 `params`，在 `model_info["ancillary"]` |
| B3 | 不改（2026-12-08 决定） | 参数名 `eq1.` / `eq2.` 改成因变量名会改变现有输出的键，需要走弃用流程，留给负责人决定。负责人决定（2026-12-08）：保持 `eq1.` / `eq2.`，改名会改变现有输出的键（Track A 91 号模块依赖） |
| C1 | 未做 | 备选项特定变量的贝叶斯多项 logit / probit 是较大的新功能，推迟到以后的轮次 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.bvar(prior="conjugate")` 给出闭式共轭 Normal–Wishart 后验（matrix-t 区间、边际似然），`prior="normal-wishart"` 用 Gibbs 做独立 Normal–Wishart 先验；先验均值用已有的 `prior_mean=`。与 R bvartools 同数据 10 万次抽样相比，后验均值在合成 MCSE 的 4 倍以内（L1.gdp 0.56260 对 0.56216）。Minnesota 默认逐位不变 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.stochvol(covariates=, beta_prior=)`，对应 R `stochvol::svsample(designmatrix=)`。书中 §8.3 的设计（T = 1250）上与 stochvol 3.2.9 的后验均值差 ≤ 0.06 个后验 sd，差距来自 7 分量与 10 分量混合近似的不同 |
| C4 | 未做 | 带观测层误差的分层 logit / Poisson 和 t 误差面板是新模型，推迟到以后的轮次 |
| C5 | 已修（StatsPAI 495cad4e2，未发布） | 新函数 `sp.conjugate_mvreg`：矩阵正态–逆 Wishart 共轭多元回归的闭式后验和对数边际似然，用 scipy 的 matrix_normal / invwishart 密度验证 Chib 恒等式，误差 < 1e-9 |
| C6 | 已修（StatsPAI 495cad4e2，未发布） | 新函数 `sp.dirichlet_multinomial`（共轭后验）和 `sp.dirichlet_mle`（Minka 不动点，可加权）。α 与 R `sirt::dirichlet.mle` 一致到 1e-11：(1.870326912624, 2.921321147796, 4.537253294033) |
| C7 | 未做 | 贝叶斯 Heckman、IV 分位数回归、BETEL、贝叶斯合成 DID、模糊 RD、双稳健贝叶斯都是新估计量，推迟到以后的轮次 |
| C8 | 部分修复（StatsPAI 495cad4e2，未发布） | 通用采样器已有：本轮新增的 `sp.bayes_custom(logpost, init, ...)` 对用户写的任意对数后验做随机游走 Metropolis（Stata `bayesmh llf()` 的对应物），有精确后验检验。重要性抽样、粒子滤波和 Poisson 变点模型没有做，推迟到以后的轮次 |
| C9 | 未做 | INLA、正态以外模型的变分贝叶斯和子抽样 MCMC 超出本轮范围，暂不做 |
| C10 | 已修（StatsPAI 495cad4e2，未发布） | `sp.bayes_bootstrap(weight_draws=)` 接受外部 Dirichlet 权重（draws × n，每行归一化），每次抽样的结果等于该组权重下的加权估计，误差 ≤ 1e-15 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 静默行为 / 约定差异

### B1 `sp.bma` 截距后验标准差的约定

- 复现：§10.2 模拟数据（N = 1000，10 个候选变量），
  `sp.bma("y ~ x1 + ... + x10", data, method="gprior", g=1000, search="enumerate")`；
  Stata `bmaregress y x1-x10, gprior(fixed 1000) mprior(uniform)`（全枚举 1024 个模型）。
- 结果：后验均值、PIP 全部一致到 1e-12；斜率后验标准差一致到 1e-11；截距后验标准差
  StatsPAI 0.033854，Stata 0.033842（`e(V_bma)`），相对差 3.6e-4。
- 推测：截距在中心化回归元下取无信息先验，其后验方差为 E(σ²)/N 一类的量，两边对 σ² 的自由度
  （N − 1 与 N − 1 − k 之类）取法不同。文档只写了 `post_sd² = Σ p_m (se_m² + b_m²) − mean²`，没有说明 `se_m`
  对截距怎样计算。建议在文档里写明，或与 Stata / R `BMS` 的约定对齐。

### B2 `sp.nbreg` 的 α 不在参数向量里

- `sp.nbreg("y ~ x1 + x2", data)` 的 `params` 只有回归系数；α = 0.32302 在 `model_info["dispersion"]`，
  标准误只给了 `se_lnalpha`。Stata 的 `e(b)` 含 `/lnalpha`，`nbreg` 的输出也显示 α 及其区间。
  α 与 Stata `e(alpha)` 一致到 2.4e-9。

### B3 `sp.biprobit` 的方程名

- `sp.biprobit(d, y1="y1", y2="y2", x1=[...])` 的参数名是 `eq1._cons`、`eq2.Female`……；
  Stata 是 `y1:`、`y2:`，`sp.sureg` 是 `ly1:_cons`，`sp.bayes_sur` 是 `ly1:Intercept`。同一库内三种写法。

## C. 缺功能

- C1：§6.5 的多项 logit（三种备选项，备选项特定属性 + 个体特征）只能用 `sp.clogit` 做极大似然（与 Stata
  `clogit` 一致到 2e-7）；书中的 MH 采样无法移植。Stata 有 `bayes: clogit`。
- C2：§8.4 的 BVAR（独立 Normal–Wishart 先验，以及 κ₀ = 2、κ₁ = 0.5、κ₃ = 5 的 Minnesota 先验）。
  `sp.bvar(dfis, lags=1)` 在差分数据上自身滞后的后验均值 0.268，OLS 是 −0.059，书中先验均值为 0。
- C3：§8.3 随机波动率回归（T = 1250，两个回归元）。
- C4：§9.2（`MCMChlogit`，`FixOD = 1`）、§9.3（带观测层误差的分层 Poisson）、§9.1 的 t 误差面板。
  本书只能在“无观测层误差”的模型上与 Stata `bayes: mepoisson` 对比。
- C5–C9：见表。C10：§6.10 只好在 Python 里用 NumPy 重写加权最小二乘来共享权重。

## 不是 StatsPAI 的问题

- **Stata 的自适应 MH 混合太慢。** `bayes: probit`（§6.3）在 5 万次抽样下效率只有 0.0015；`bayesmh` 的
  三方程 SUR（§7.2）报 "invalid initial state"，效率 0.001，链几乎不动；§13.4 的两方程 IV 效率 0.003；§9.1 的 `bayes: mixed` 常数项效率约 0.003（其 `gibbs` 选项只支持 `regress` / `mvreg`）。
  这几处 Stata 一侧改用 Mata 写的 Gibbs 采样（与书中 bayesm 的采样器相同；`stata/bh_gibbs.do`），
  比较结果均为 🎲。
- **ex6_6（有序 probit）❌**：Stata `bayes: oprobit` 效率同样只有 0.0015，且切点先验不同（StatsPAI 与书中
  bayesm 一样把 N(0, 1) 放在切点对数间距上，Stata 只能放在切点本身，这里用 flat）。最大的差为 8.7 个 MCSE；
  极大似然（`oprobit`）的系数和切点都一致到 ✅。这不能说明 StatsPAI 有错。
- **§1.2、§3.2.1 的经验贝叶斯超参数不适定。** 共同率 Poisson 样本的边际似然、以及 y = (2, 2, 1) 的
  Dirichlet–多项边际似然，都在先验坍缩到样本均值 / 比例时趋于上确界，没有极大值；书中数字是 R `optim`
  停下来的位置。PORTING.md 原计划用 `sp.nbreg` 做 ex1_2_eb 也不对（共同 λ 的边际不是独立负二项）。
- **Stata `arima` 用 `technique(nr)` 时报告 OIM 标准误**（不是默认的 OPG），所以 StatsPAI 一侧用
  `vce="oim"`；两边一致到 1e-6。
- **`sp.ivreg` 默认小样本标准误**（除以 N − k），Stata `ivregress 2sls` 需加 `small` 才一致。
- **Stata `sspace` 不能把数据乘在状态上**，时变系数 DLM（§8.1）没有 Stata 参照。
- **仓库工具**：`tools/compare.py` 静默跳过名为 `rho`、`alpha`、`sigma`、`lnsigma` 的项（本书改名为
  `rho_errors`、`sigma_e`、`athrho_e`、`lnsigma_e`）；带章节参数运行时不写 `PARITY.md`。
