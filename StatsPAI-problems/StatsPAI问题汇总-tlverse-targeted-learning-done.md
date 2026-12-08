# StatsPAI 问题汇总 — van der Laan 等《Targeted Learning in R》（tlverse handbook，在线版）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`，2026-12-08）：
  - A1、A2 在主分支上未变：`tmle/lmtp.py` 对用户给的 `outcome_learner` 仍调用 `.predict`；
    用主分支源码重跑 A2 的 4 个窗口，对数似然与 1.47.0 完全相同。
  - D1（Kaplan–Meier 表的 `group` 列是字符串）主分支已改：`[Unreleased]` 的 "⚠️ Changed:
    Kaplan-Meier `group` column" 改为数据中的原值。本书脚本两种写法都能运行。
  - 其余各条在 `[Unreleased]` 中都没有出现。
- 范围：作者 R 代码 `original/R_code/03`、`05`–`11`，即第 3、5–11 章（第 11 章是在线版未收录的
  生存分析草稿）。第 1、2、4 章没有计算。脚本在
  [`books/tlverse-targeted-learning/`](../books/tlverse-targeted-learning/)，逐例报告见
  [`parity/PARITY.md`](../books/tlverse-targeted-learning/parity/PARITY.md)（24 例：23 ✅ · 0 ⚠️ · 1 ❌）。
- 书中的估计量是 Super Learner 集成学习加 TMLE，折和随机森林都是随机的，Stata 也没有 TMLE。
  所以对照在“确定性核心”上进行：相同的折、相同的参数学习器（OLS / logit），TMLE 的更新步骤在
  Stata 中手写（`stata/tmle_ate.ado`、`stata/lmtp1.ado`）。Super Learner 本身只打印，不比较。
- 复现数据：`read(...)` 来自 `books/tlverse-targeted-learning/tlv_data.py`，缓存在 `~/.cache/tlv-data`。
  随机部分（折、第 9 章的模拟数据、第 10 章的 600 行样本）由 `tlfit.py` 用 NumPy 固定种子抽取，
  `python tlfit.py` 写到缓存的 `stata/` 下供 Stata 读取。所以两边一致，但与书中数字不同。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.lmtp(outcome_learner=<scikit-learn 分类器>)` 对 0/1 结果用 `.predict` 取类别标签而不是概率，静默给出 ψ = 0 或 1 | 静默错误 | 9 |
| A2 | `sp.arima` 的 ARIMA(5,1,1)(0,1,1)₁₂ 在 log10 AirPassengers 前 106 个月上停在对数似然 250.9776，Stata 达到 250.9820 | 未到最大值 | 5 |
| C1 | `sp.tmle` 只支持二值处理：没有多臂处理的处理特定均值（`tmle_TSM_all`）、多项 logit 倾向得分和它们之间的对比 | 缺功能 | 7 |
| C2 | 没有估计出的最优个体化处理规则的 TMLE（tmle3mopttx）：blip 的 Super Learner、规则价值的 CV-TMLE、资源约束、类别处理的规则、基于规则的变量重要性 | 缺功能 | 8 |
| C3 | 移位干预只有 `sp.lmtp`（密度比用分类器估计）；没有基于条件密度（HAL / `haldensify`）的 TMLE，也没有按影响函数加权的移位网格 MSM（`tmle_vimshift_msm`） | 缺功能 | 9 |
| C4 | 没有自然直接 / 间接效应的有效估计（TMLE / one-step，`tmle_NDE`、`tmle_NIE`），不支持多个中介变量，没有总体干预（间接）效应（`tmle_medshift`） | 缺功能 | 10 |
| C5 | 没有单时点处理的生存曲线 TMLE（`tmle_survival`）；`sp.ltmle_survival` 要求每个时期都有处理节点 | 缺功能 | 11 |
| C6 | `sp.super_learner` 不能传入给定的折、不能选元学习器，没有离散 Super Learner、变量重要性和筛选器（screener） | 缺功能 | 6, 7 |
| C7 | 折的构造只有 `sp.kfold_split`（V 折，可分组、分层）；没有留一、Monte Carlo、bootstrap、滚动起点和滚动窗口的折（origami） | 缺功能 | 5 |
| D1 | 1.47.0 中 `sp.kaplan_meier(..., group=)` 的 `survival_table` 里 `group` 列是字符串 `"0"` / `"1"`，与数据中的 0/1 比较全为假。**主分支已改** | 不便（主分支已修） | 11 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 10 条逐条处理完毕：2 条已修，1 条部分修复，1 条此前已修，6 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_infer_misc.py` 和 `tests/test_book_dec08_arima.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。`sp.lmtp` 的 `outcome_learner` 是分类器时，二值步骤改用正类概率，不再用类别标签；非二值步骤报 `MethodIncompatibility`。LogisticRegression 得 0.6172600 / 0.8258649（原来 1.0 / 0.0），默认 logit learner 得 0.6172583 / 0.8258653 |
| A2 | 已修（StatsPAI 495cad4e2，未发布） | ⚠️ correctness fix。固定阶的混合 ARMA 另从“公因子脊”出发搜索。SARIMA(5,1,1)(0,1,1)₁₂ 在 log10 AirPassengers 前 106 个月上达到 251.205625，MA 根都在可逆域内，高于 Stata 默认的 250.977621（等于我们原来的值）；Stata 从我们的估计出发停在 251.205625 并报告收敛。还有一个更高的点 251.858336，其 MA 根在单位圆上，只记录不采用 |
| C1 | 未做 | 新功能（多臂处理的 TMLE），留待后续一轮 |
| C2 | 未做 | 新功能（最优个体化处理规则的 TMLE），留待后续一轮 |
| C3 | 未做 | 新功能（条件密度 TMLE 和移位网格 MSM），留待后续一轮 |
| C4 | 未做 | 新功能（自然直接 / 间接效应的 TMLE、多中介、medshift），留待后续一轮 |
| C5 | 未做 | 新功能（单时点处理的生存曲线 TMLE），留待后续一轮 |
| C6 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.super_learner` / `SuperLearner` 新增 `fold_indices=`（用户给的折）和 `meta="cc_ls"` / `"nnls"` / `"discrete"`。NNLS 与 R SuperLearner 2.0-40 `method.NNLS` 一致到 1e-9（权重 0.2826222711 / 0 / 0.7173777289）；CC_LS 与 R `method.CC_LS` 差约 1e-6（SLSQP 对 quadprog）；`"discrete"` 取 CV 风险最小的 learner。变量重要性和筛选器是新功能，留待后续 |
| C7 | 未做 | 新功能（留一、Monte Carlo、bootstrap、滚动的折），留待后续一轮 |
| D1 | 此前已修 | 主分支 `survival_table` 的 `group` 列保持数据的原类型（0 / 1） |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 静默错误与未到最大值

1. **A1 `sp.lmtp` 的结果学习器是分类器时给出 0 或 1。** 第 9 章，书中模拟设计（n = 400），
   想用与默认相同的 logit 作为学习器：
   ```python
   import statspai as sp
   from sklearn.linear_model import LogisticRegression
   from tlfit import shift_sim                    # books/tlverse-targeted-learning/
   sim = shift_sim()
   glm = LogisticRegression(C=1e8, max_iter=5000)
   for dl in (-1.0, 0.0, 0.5, 1.0):
       r = sp.lmtp(sim, "Y", ["A"], shift=lambda a, dl=dl: a + dl, baseline=["W1", "W2"],
                   outcome_learner=glm, ratio_learner=glm)
       print(dl, r.estimate)
   # -1.0 -> 1.0，0.0 -> 0.0，0.5 -> 0.0（se 0.0338），1.0 -> 0.0；没有任何警告
   ```
   不给学习器（默认 logit）时为 0.6173、0.7575、0.8259、0.8878，与 Stata（`stata/lmtp1.ado`
   手写同一算法）一致到 1e-9。
   - 原因：`_fit_policy` 中用户学习器一支是 `m.predict(Xn[pred][:, 1:])`（主分支 `lmtp.py` 第 252–256
     行），对分类器返回 0/1 标签；随后截断到 `[bound, 1 − bound]`，于是 Q̄ 只有 1e-5 和 1 − 1e-5 两个值。
     `ratio_learner` 一支已经用 `positive_class_proba`，结果学习器一支没有。
   - 文档写的是 “Learner for every outcome regression (default: linear regression, and logistic
     regression for a binary final outcome)”，用户很自然会给二值结果传一个分类器。
   - 建议：最后一个时点结果为二值时，若学习器有 `predict_proba` 就用 `positive_class_proba`；或者拒绝
     分类器并说明应传回归器。较早时点的伪结果是连续的，分类器本来就不能用，也应明确报错。
2. **A2 `sp.arima` 在一个滚动窗口上停在最大值之前。** 第 5 章 5.4 节的时间序列交叉验证，第 8 折：
   ```python
   import numpy as np, statspai as sp
   from tlv_data import read
   y = np.log10(read("AirPassengers")["value"].to_numpy(dtype=float))
   f = sp.arima(y[:106], order=(5, 1, 1), seasonal_order=(0, 1, 1, 12))
   f.log_likelihood        # 250.9776
   ```
   Stata：
   ```stata
   arima ly if t <= 106, arima(5,1,1) sarima(0,1,1,12) noconstant technique(nr) ///
       nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(200) difficult
   * log likelihood = 250.9820
   ```
   - 差 0.004，24 步预测的 MSE 随之不同；本书 `ex5_5_m2` 记为 ❌（与下文“不是 StatsPAI 的问题”中
     第 1、5、6 折的情况合在一起）。
   - 主分支 `[Unreleased]` 新增的 ARMA(p−1, q−1) 起点对这一模型没有帮助：用主分支源码重跑，
     四个窗口（T = 36、76、86、106）的对数似然与 1.47.0 相同。
   - 这个似然在短窗口上有多个局部最大（见下），建议对季节 ARIMA 也多试几个起点，或在梯度未到零时警告。

## C. 缺功能

1. **C1 多臂处理。** 第 7 章 WASH Benefits 有 7 个处理臂，书中 `tmle_TSM_all()` 给出每臂的处理特定均值，
   g 是多项 logit（Super Learner）。`sp.tmle` 只接受 0/1 处理。本书的绕法：对每一臂 k 用指示变量
   `A_k`、`estimand="EY1"`，g 用各自的二值 logit，`Q=[Q̄(观测), Q̄(臂 k)]`；对比 TSM₄ − TSM₁ 用两条影响函数
   之差在脚本里手算。与 Stata 手写版一致（7/7 ✅），但 g 不是多项模型，各臂概率之和不为 1。
   建议 `sp.tmle` 支持多值处理（`treatment_levels=`、多项 g、TSM 和任意对比的 delta 方法）。
2. **C2 最优处理规则（tmle3mopttx）。** 书中第 8 章全部例子：二值处理的 blip 规则
   （`tmle3_mopttx_blip_revere`）、资源约束、类别处理的复杂 / 简单 / 可实现规则、基于规则的变量重要性。
   StatsPAI 有 `sp.policy_tree`、`sp.policy_value`，没有估计出的规则价值的 TMLE。本书只加了一个参数化的
   例子（logit 的 blip、规则 1(blip > 0)、增广 IPW 价值，`ex8_1` ✅）。
3. **C3 移位干预。** 书中 `tmle3shift` 用 HAL 条件密度估计 g(a ∣ w)，再做 TMLE；`tmle_vimshift_msm`
   按影响函数对移位网格拟合 MSM。`sp.lmtp` 估计同一个参数，但密度比来自分类器（lmtp 的做法）。
   本书用 `sp.lmtp` 的默认 logit 学习器，与 Stata 手写版一致；MSM 斜率用普通最小二乘，没有标准误。
4. **C4 中介分析。** 书中 `tmle_NDE()`、`tmle_NIE()` 是有效估计（三个中介 `sex`、`month`、`aged`，
   交叉拟合的 lasso）。`sp.mediate`、`sp.mediation_decompose`、`sp.mediate_interventional` 都是参数模型
   （乘积法、Valeri–VanderWeele 公式、模拟或 bootstrap），只接受一个中介变量。本书加了一个
   单中介（`aged`）的线性模型分解（`ex10_1` ✅，delta 方法标准误与 Stata 一致到 1e-15）。
5. **C5 生存 TMLE。** 草稿第 11 章 `tmle_survival(target_times = 1:10)`：单时点处理、离散时间风险、
   调整协变量的处理特定生存曲线。`sp.ltmle_survival` 的参数是 `treatments`（每个时期一个处理节点）、
   `event_indicators`、`covariates_time`，面向纵向数据；单时点处理需要把处理复制到每个时期，而
   之后时期的 g 恒为 1，会被 `propensity_bounds=(0.01, 0.99)` 截断。本书只比较两臂的 Kaplan–Meier 曲线
   （`ex11_1` ✅）。
6. **C6 Super Learner。** `sp.super_learner(X, y, library, n_folds, task, random_state)`：
   - 不能传入给定的折（sl3 的 `folds=` 接受 origami 折）。要与其他软件比较 CV 风险，只能自己写交叉验证；
   - 不能选元学习器（sl3 的 `Lrnr_nnls`、`Lrnr_solnp`、离散 SL `Lrnr_cv_selector`）；
   - 没有变量重要性（`sl3::importance`）、筛选器（`Lrnr_screener_coefs` 等）和学习器管道（`Pipeline`）。
   书中的 xgboost、earth、polspline、bayesglm 学习器属于 scikit-learn 生态之外，不算 StatsPAI 的问题。
7. **C7 折的构造（origami）。** 书中 5.3 节列出留一、V 折、Monte Carlo、bootstrap、滚动起点、滚动窗口、
   分组 V 折。`sp.kfold_split(n, k, seed, groups=, stratify=)` 覆盖 V 折和分组 / 分层；其余的本书用 NumPy
   下标手写（`ex5_1`，与 Stata `forvalues` 一致）。

## D. 不便

1. **D1 Kaplan–Meier 表的分组列。** 1.47.0：
   ```python
   km = sp.kaplan_meier(v, "time", "status", group="trt")   # trt 为 0/1
   km.survival_table["group"].unique()                       # ['0', '1']，字符串
   ```
   `tab[tab["group"] == 0]` 为空，脚本在 `.iloc[-1]` 处报 `IndexError`。本书改为按字符串比较。
   主分支已改为数据中的原值（`[Unreleased]` "⚠️ Changed: Kaplan-Meier `group` column"）。

## 不是 StatsPAI 的问题

- **ARIMA(5,1,1)(0,1,1)₁₂ 的似然有多个局部最大（`ex5_5_m2`，❌）。** 9 折中 2–4、7、9 折两边一致到 1e-6；
  - 第 1 折（36 个月）：对数似然相同（58.0102），季节 MA 在 −1，似然是平的，预测 MSE 192.6 对 184.3；
  - 第 5、6 折：Stata 停在较低的局部最大（160.623 对 StatsPAI 的 160.902；189.522 对 189.555）；
  - 第 8 折是 StatsPAI 的问题，见 A2。
- **TMLE 与 `teffects aipw` 不同（`ex7_1` .01279 对 `ex7_2` .02373）。** 两者渐近等价但不相等；
  `teffects aipw` 的结果模型按臂分别拟合，TMLE 用一个含处理的 OLS。`ex7_2` 是 `sp.aipw` 对
  `teffects aipw`（✅），只作参照。
- **Stata `logit` 丢掉完全预测的观测。** 第 7 章第 5 臂：`delta_momage = 0` 的 18 行都不在第 5 臂，
  Stata 把它们从 logit 中删掉，`predict` 得到缺失值。R `glm` 和 `sp.logit` 保留这些行，拟合值接近 0，
  TMLE 再截断到 0.025。do 文件把缺失的 g 设为 0（随后同样截断到 0.025），两边一致。
- **书中代码的问题：**
  - 6.3 节练习 `covariates <- colnames(chspred)[-1]` 丢掉的是第一列 `waist`，而把结果 `mi` 留在协变量里；
    本书按书中代码复现（`ex6_4`），另给一个只含 `smoke`、`beta` 的版本（`ex6_4_curated`）；
  - 第 9 章 `rnorm(n, mean = tx_mult * W)`、`plogis(A + W)` 中 `W` 是 n × 2 矩阵，只用到第一列，
    即 A ~ N(2·W1, 1)、Y ~ Bern(logit⁻¹(A + W1))，W2 是噪声；本书照此模拟。
- **与书中数字不同的原因：**
  - R 的随机数（`set.seed(34729)` 等）无法在 Python 中复现：折、第 9 章的模拟数据、第 10 章的 600 行
    样本都用 NumPy 重抽；
  - 书中初始估计是 Super Learner（随机森林、xgboost、lasso），且 tmle3 默认 CV-TMLE；这里用 OLS / logit，
    不做交叉拟合；
  - R `arima()` 默认先 CSS 再 ML，这里两边都是精确 ML。
- **`sp.sumstats(output="dataframe")` 返回格式化后的文本**，这是设计如此（`[Unreleased]` 也写明
  “`sp.sumstats` stays text”）；要数值用 `output="numeric"`。
