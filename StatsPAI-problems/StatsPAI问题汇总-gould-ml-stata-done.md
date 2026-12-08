# StatsPAI 问题汇总 — Pitblado、Poi、Gould《Maximum Likelihood Estimation with Stata》（第 5 版，2024）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：主分支只给
  `sp.poisson` / `sp.nbreg` 加了 `robust="opg"`，`sp.probit`、`sp.logit`、`sp.survreg`、`sp.glm`
  仍没有 OPG；`sp.survreg` 仍不识别 `C()`（`sp.cox` 在 1.47.0 已经识别）；仍没有通用最大似然
  接口、异方差线性回归和二元 Poisson 回归。
- 范围：本书 `original/` 中的似然函数评估程序（`mynormal*`、`myprobit*`、`mylogit*`、`myweibull*`、
  `mycox*`、`myrereg*`、`mysureg*`、`mybipoisson`）所定义的模型。本书讲的是如何为 Stata 的 `ml`
  编写似然函数；StatsPAI 没有用户自定义似然的接口，所以每个模型用 StatsPAI 对应的估计函数拟合，
  再与 Stata 中运行本书评估程序得到的最大值比较。脚本在
  [`books/gould-ml-stata/`](../books/gould-ml-stata/)，逐例报告见
  [`parity/PARITY.md`](../books/gould-ml-stata/parity/PARITY.md)（21 ✅ · 0 ⚠️ · 0 ❌）。
- 复现数据：`read(...)` 来自 `books/gould-ml-stata/ml5_data.py`（Stata Press 的 `ml5.zip`，以及
  `https://www.stata-press.com/data/r18/` 的 `auto`、`cancer`）。

没有发现算错的数值或标准误：所有比较的结果都与 Stata 一致到 1e-6 以内。下面是缺的功能和不便之处，
其中 C1–C3 使本书的一部分模型完全无法移植。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.survreg("studytime ~ C(drug) + age", ...)` 报裸的 `KeyError: ['C(drug)']`，不识别因子项；同样的公式 `sp.cox` 可以用 | 不便 / 报错信息差 | 2、5–6 |
| B2 | `sp.logit(..., cluster="rep78")`（5 个聚类）在结果报告里尝试 wild cluster bootstrap 并发出多条 `WorkflowDegradedWarning`，用户并没有要求 bootstrap | 多余的警告 | 5 |
| C1 | 没有通用的最大似然接口（Stata `ml` / `mlexp`）：用户不能提供自己的对数似然函数。`statspai.regression._optim_helpers` 里有内部的 ML 工具，但不公开 | 缺功能（本书主题） | 全书 |
| C2 | 没有异方差线性回归（Stata `hetregress`，正态模型 ln σ = zγ）；本书第 2 章的 `(lnsigma: price)` 例子无法移植 | 缺功能 | 2 |
| C3 | 没有二元 Poisson 回归（本书 `mybipoisson`，共同冲击 ξ₀） | 缺功能 | 11 |
| C4 | `sp.probit`、`sp.logit`、`sp.survreg`、`sp.glm` 没有 OPG 方差（Stata `vce(opg)`）；主分支只有 `sp.poisson` / `sp.nbreg` 有 | 缺功能 | 5 |
| C5 | `sp.glm(family="gaussian")` 不报告 ML 的 σ（或 ln σ）及其（稳健）标准误；正态模型的 `/lnsigma` 只能从残差手算，稳健标准误无法得到 | 缺功能 | 2、5 |
| C6 | `sp.panel(method="mle")` 的随机效应 ML 不能给方差建模（本书 `myrereghet_d0`，异方差随机效应） | 缺功能 | 15 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 8 条逐条处理完毕：3 条已修，1 条已补文档，2 条此前已修，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_survival.py`、`tests/test_book_dec08_ldv.py` 和 `tests/test_book_dec08_glm.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.survreg` 遇到 `C()`、`a*b`、`I()` 和文本列时改走与 `sp.cox` 相同的公式回退。`streg i.drug age, dist(weibull) time` 系数差 ≤ 1e-8，例如 drug=2 为 1.01296587565888 |
| B2 | 已修（StatsPAI 495cad4e2，未发布） | 非最小二乘拟合的少聚类报告只向 bootstrap 要 p 值，不要置信集，存在 `alternatives["wild_cluster_bootstrap_p"]` 并加说明。`logit(cluster=)` 5 个聚类时 `summary()` 不再发 `WorkflowDegradedWarning`，p 值等于直接调用 `sp.wild_cluster_boot` 的结果 |
| C1 | 此前已修 | 主分支有 `sp.mle(loglik, start, data, vce="oim"/"opg"/"robust"/"cluster", gradient=)`（上一轮加入，尚未发布） |
| C2 | 此前已修 | 主分支有 `sp.hetregress`，`sp.hetregress("mpg ~ weight + displacement", het="price")` 给出 lnsigma2:price 2.58e-05、_cons 2.2773538 |
| C3 | 未做 | 新功能（二元 Poisson），留待后续一轮 |
| C4 | 已修（StatsPAI 495cad4e2，未发布） | `sp.logit` / `sp.probit` 的 `vce="opg"` 主分支已有，本轮加了测试固定（logit SE .211572629662 等）。`sp.survreg` 新增 `robust="opg"`，weibull AFT 全协方差阵与 Stata 差 1e-7；`sp.glm` 新增 `robust="opg"`，按实验 Stata glm 的 OPG 带 (N−1)/N 因子，Poisson SE .0364492150036212 等与 Stata 一致。与 `cluster=`、`weights=` 等同用时拒绝 |
| C5 | 已补文档（StatsPAI 495cad4e2，未发布） | `sp.glm` 的 docstring 加了 Notes：Gaussian 的尺度按讨厌参数处理；要 ML 的 σ 及其稳健 SE，用 `sp.mle(vce="robust")` 写带 ln σ 参数的正态似然 |
| C6 | 未做 | 新功能（异方差随机效应的面板 ML），留待后续一轮 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 不便之处

1. **B1 `sp.survreg` 不识别 `C()`。**
   ```python
   import statspai as sp
   from ml5_data import read
   cancer = read("cancer")
   sp.survreg("studytime ~ C(drug) + age", data=cancer, event="died", dist="weibull")
   # KeyError: ['C(drug)']   （来自 data.dropna(subset=cols_needed)）
   sp.cox("studytime ~ C(drug) + age", data=cancer, event="died", ties="breslow")
   # 可以：C(drug)[T.2.0] -1.711560, C(drug)[T.3.0] -2.956384
   ```
   Stata：`streg i.drug age, distribution(weibull) time`。原因：`survreg` 的公式解析
   （`survival/models.py` 的 `_parse_formula`）把 `C(drug)` 当成列名；`cox` 在同一文件里已经
   用 `formula_to_columns` 处理因子、交互项和 `I()`，`survreg` 没有。本书用手工构造的
   `drug2`、`drug3` 两列绕过。

2. **B2 少量聚类时的多余警告。**
   ```python
   sp.logit("foreign ~ mpg + weight", data=read("auto"), cluster="rep78")
   # WorkflowDegradedWarning: Workflow sub-step 'report.wild_cluster_boot[mpg]' was skipped:
   #   MethodIncompatibility: wild_cluster_boot: the score wild bootstrap is implemented for
   #   H0: beta = 0 without a test-inversion confidence set.   （每个系数一条）
   ```
   估计和标准误与 Stata `logit ..., vce(cluster rep78)` 一致（系数差 1e-9）。警告来自结果报告的
   自动子步骤，用户没有要求 bootstrap；建议在少量聚类时只提示，或不尝试做不了的子步骤。

## C. 缺功能

1. **C1 通用最大似然。** 本书每一章都在写 `ml model lf/lf0–lf2/d0–d2 evaluator (...)`。
   StatsPAI 有各个模型的估计函数，但用户不能传入一个对数似然函数（逐观测或整体）、方程结构
   和可选的解析导数，得到 OIM / OPG / 稳健方差。若有公开的 `sp.ml` / `sp.mlexp`，本书的大部分
   评估程序都可以照原样移植（包括 C2、C3 的模型）。

2. **C2 异方差线性回归。** Stata：
   ```stata
   sysuse auto
   ml model lf mynormal_lf (mpg = weight displacement) (lnsigma: price)
   hetregress mpg weight displacement, het(price)        // 同一模型
   ```
   StatsPAI 没有对应函数（只有 `sp.het_test` 一类检验）。

3. **C3 二元 Poisson。** Stata（本书 `make_lmybipoisson_mlib.do` + `mybipoisson.ado`）：
   ```stata
   use donuts
   mybipoisson (donuts miles cubicle bike gym n_stops) (coffee miles cubicle bike gym n_stops)
   // ξ0 = 1.3956037，log likelihood −5369.5553
   ```
   StatsPAI 只能分别拟合两个单变量 Poisson（即 `mybipoisson` 的初始值，已与 Stata 一致）。

4. **C4 OPG 方差。**
   ```python
   sp.probit("foreign ~ mpg + weight", data=read("auto"), robust="opg")
   # MethodIncompatibility: probit: Unknown robust option: 'opg'.
   ```
   Stata：`ml model lf2 myprobit_lf2 (foreign = mpg weight), vce(opg)` 或
   `probit foreign mpg weight, vce(opg)`。主分支 `[Unreleased]` 只给 `sp.poisson` 和 `sp.nbreg`
   加了 `robust="opg"`。

5. **C5 正态模型的 σ。** `ml model lf mynormal_lf (...) /lnsigma` 同时估计 ln σ（ML，除以 N），
   并给出它的 OIM 或稳健标准误（`vce(robust)` 时 `_se[/lnsigma]` = 0.1342357）。
   `sp.glm(family="gaussian")` 不报告离散参数（默认拟合后 `model_info["scale"]` 为 `None`，
   标准误按除以 N − k 的方差计算），没有 ln σ 这一参数。
   本书用残差平方和 / N 手算 ln σ（与 Stata 一致到 1e-9），稳健标准误没有比较。

6. **C6 异方差随机效应。** 本书 `myrereghet_d0` 让 σₑ 随变量变化；`sp.panel(method="mle")` 只有
   同方差的 σᵤ、σₑ（这两个与 `xtreg, mle` 和本书 `myrereg` 一致到 1e-6）。

## 不是 StatsPAI 的问题

1. **本书的五个 d1/d2 评估程序在 Stata 18 里不能运行。** `mylogit_d2`、`myprobit_d1`、
   `mynormal_d1`、`mynormal_d2`、`myweibull_d2` 在 `args todo b lnf g H` 之后还声明了得分变量
   `g1`（`g2`），而 `ml` 的 d1/d2 方法不传这些变量，于是 `replace `g1' = ...` 变成
   `replace = ...`，报 "varlist required"（r(100)）。同一模型的 lf0–lf2、d0 和其余 d 方法版本都
   正常，并给出相同的估计（do-file 逐一检查到 1e-6）。
2. **`mysureg` 与 `sureg, isure` 的标准误不同。** 两者系数和 Σ（除以 N）一致到 1e-5；`mysureg`
   报告的是完整似然（β 与 Σ 一起）的观测信息矩阵，样本中 β 与 Σ 的交叉二阶导不为零，标准误
   最多大 21%（fGM：0.0210056 对 0.0202430）。`sureg, isure` 与 `sp.sureg(method="iterative")`
   都用最终 Σ̂ 下的 GLS 方差，两者一致，本书与后者比较。这是两种方差约定，不是错误。
3. **Stata `ml` 的收敛容差。** `nrtolerance(1e-12)` 在 `mysureg` 上无法满足，`ml` 会一直
   "(backed up)"；改为 `nrtolerance(1e-9)` 即收敛到同一最大值。
