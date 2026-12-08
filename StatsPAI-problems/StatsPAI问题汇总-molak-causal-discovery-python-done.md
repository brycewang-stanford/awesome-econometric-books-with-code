# StatsPAI 问题汇总 — Molak《Causal Inference and Discovery in Python》（Packt, 2023）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 和主分支源码（`fc0722aeb`）：`sp.sumstats(by=)`
  把 0/1 分组标成 `Control` / `Treated` 的问题已在主分支修好，不再列出；下面各条在主分支上仍然存在。
- 范围：出版社 notebook 第 1–3、5–11、13、14 章（第 4 章只有画图，第 12、15 章没有代码）。脚本在
  [`books/molak-causal-discovery-python/`](../books/molak-causal-discovery-python/)，逐例报告见
  [`parity/PARITY.md`](../books/molak-causal-discovery-python/parity/PARITY.md)（43 ✅ · 0 ⚠️ · 0 ❌）。
  能与 Stata 比的数值全部一致；本书的主体（因果发现、LightGBM 元学习器、深度学习估计量）没有
  Stata 对应，只运行展示、不计入对照。
- 复现数据：`read(...)` 来自 `books/molak-causal-discovery-python/cidp_data.py`（下载出版社仓库
  `data/` 到 `~/.cache/cidp-data`）；模拟数据由各章脚本写到 `~/.cache/cidp-data/sim/`。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| C1 | `sp.frontdoor` 只接受 0/1 处理变量；书中的前门调整（GPS 使用小时数 → 海马体 → 记忆）处理是连续的，只能手算两段回归的乘积 | 缺功能 | 6, 7 |
| C2 | `sp.pc_algorithm` 和 `sp.fci` 只有 Fisher-z 条件独立检验：没有分类数据的 χ² / G² / Cressie–Read 检验（gCastle `PC(ci_test='chi2')`），也没有核检验 KCI（causal-learn `fci(..., 'kci')`） | 缺功能 | 13, 14 |
| C3 | `sp.fci` 不接受背景知识（必须边 / 禁止边）；`sp.pc_algorithm` 有 `required=` / `forbidden=`，FCI 没有 | 缺功能 | 14 |
| C4 | 没有 DoWhy GCM 式的"拟合 SCM 再做干预 / 反事实抽样"（`gcm.counterfactual_samples`、`gcm.arrow_strength`） | 缺功能 | 7 |
| C5 | 因果发现缺：加性噪声模型 ANM 与 HSIC 独立性检验、非线性 NOTEARS（MLP）、GOLEM、DECI | 缺功能 | 13, 14 |
| C6 | 没有深度 CATE 估计量（TARNet、SNet、CausalBERT）——优先级低 | 缺功能 | 11 |
| D1 | `sp.partial_corr_pvalue` 的文档说 "df = n − \|Z\| − 2"，代码实际用 Fisher-z、标准误 1/√(n − \|Z\| − 3)、正态分布 p 值 | 文档与实现不一致 | 13 |
| D2 | `sp.spearman` 结果的 `estimates` 只有 `{'t': ...}`，Spearman ρ 本身只在 `.statistic` 里 | 接口易误用 | 2 |
| D3 | `sp.metalearner(learner="s"/"t"/"x"/"dr")` 的 `.estimate` 对所有 learner 都是同一个 AIPW 平均效应（文档 Notes 有说明），书中比较的"各 learner 的平均 CATE"要自己用 `sp.predict_cate` 算 | 接口易误解 | 9, 10 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 9 条逐条处理完毕：4 条已修，1 条部分修复，1 条此前已修，1 条不是问题，2 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_infer_misc.py`、`tests/test_book_dec08_discovery.py` 和 `tests/test_book_dec08_rank.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C1 | 已修（StatsPAI 495cad4e2，未发布） | 处理变量不是 0/1 时，`sp.front_door` 改用线性两段模型 b(M~D+X)·t(Y~M+D+X)，SE 用 bootstrap；M 是 D 的精确线性函数或处理变量为常数时报 `IdentificationFailure`。与 Stata 两个 `regress` 系数之积一致（1.08367133974117）。书中数据得 −0.42346813，书为 −0.4234677，差异大概来自书中数据是 float32 |
| C2 | 部分修复（StatsPAI 495cad4e2，未发布） | `sp.fci` 通过与 `sp.pc_algorithm` 共用的模块接受分类检验 `"chi-square"` / `"g-test"`，两者都接受别名 `"chi2"` / `"chisq"`、`"g2"` / `"gsq"`。8 个带隐变量的分类数据集上，`max_cond_size=2` 时 PAG 与 `pcalg::fci` + `bnlearn::ci.test` 逐个标记一致（16 次拟合全对）。KCI 和 Cressie–Read 没有做，属新功能，留待后续；现在请求它们会报 `MethodIncompatibility` 并说明缺哪个检验 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.fci` 新增 `forbidden=` / `required=`，名称和含义与 PC 相同。12 个隐变量数据集上骨架与 `pcalg::fci(fixedGaps=, fixedEdges=)` 完全相同；方向标记在禁止边对没有公共邻居的 5 例中与 pcalg 相同，其余 7 例 pcalg 在固定缺口处定向了碰撞点，我们与 `pc_algorithm` 一样不定向 |
| C4 | 未做 | 新功能（从数据拟合 SCM 再做干预 / 反事实抽样），留待后续一轮。现有 `sp.SCM` 要用户自己写方程 |
| C5 | 未做 | 新功能（ANM / HSIC、非线性 NOTEARS、GOLEM、DECI），留待后续一轮 |
| C6 | 此前已修 | 1.47.0 已有 `sp.tarnet`、`sp.dragonnet`、`sp.cevae`（torch extra）。SNet、CausalBERT 仍没有，报告本身列为低优先级，不做 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `partial_corr_pvalue` 的 docstring 改为实际做法：Fisher z，标准误 1/√(n−\|Z\|−3)，正态 p 值。与 Stata `pcorr` 后 `2*normal(-abs(atanh(r))*sqrt(N-k-3))` 一致到 1e-10（.940126090993003）。负责人决定（2026-12-08）：自由度不足时仍返回 p = 1，与 pcalg 2.7.12 `zStat`（统计量为 NA 时取 0）相同，PC / FCI 依赖这个约定 |
| D2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.spearman` 的 `estimates` 加入 `rho`，Stata `r(rho)` .964489714245 一致；顺带修了 `.rho` 属性的取值顺序，`estimates` 里有同名键时先取它 |
| D3 | 不是问题 | 有意的设计，文档 Notes 写明 `.estimate` 是 AIPW 平均效应。各 learner 的平均 CATE 在 `model_info["cate_mean"]`，`summary()` 也会打印（1.47.0 已有） |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## C. 缺功能

1. **C1 连续处理的前门调整。** 第 6 章 c28、第 7 章 c11（DoWhy `frontdoor.two_stage_regression`）：
   ```python
   import pandas as pd, statspai as sp
   from cidp_data import CACHE
   d = pd.read_csv(CACHE / "sim" / "ch07_gps.csv")      # X = GPS 小时数（连续），Z 海马体，Y 记忆
   sp.frontdoor(d, y="Y", d="X", m="Z")
   # ValueError: Front-door estimator currently supports binary D (0/1); ...
   #   Continuous-D front-door is not shipped in this release
   ```
   Stata 没有前门命令，对照用两段回归：
   ```stata
   regress z x
   scalar bzx = _b[x]
   regress y z x
   display bzx*_b[z]          // -.4234677，StatsPAI 手算乘积相同（ex7_1 ✅）
   ```
   建议：线性情形（Pearl 的两段回归：E[Z|X] 的斜率 × E[Y|Z,X] 中 Z 的斜率）对连续处理是标准做法，
   DoWhy 也是这么做的，可以作为 `sp.frontdoor` 在连续 D 下的默认，标准误用 delta 法或自助法。

2. **C2 PC / FCI 只有 Fisher-z 检验。** 第 13 章 c28–c35 对分类数据用 `PC(ci_test='chi2')` 和
   Cressie–Read 检验；第 14 章 c27 用 `fci(..., independence_test_method='kci')`。
   ```python
   sp.pc_algorithm(df, ci_test="chi2")   # 文档：ci_test : {"fisherz"}，只支持 Fisher-z
   sp.fci(df, ci_test="kci")             # 同上："extensions (kernel / chi-square) can be added later"
   ```
   主分支 `causal_discovery/pc.py`、`fci.py` 仍只有 `fisherz`。建议至少加 G² / χ²（离散数据）和
   KCI（非线性），PC 和 FCI 共用同一个检验接口。

3. **C3 FCI 的背景知识。** 第 14 章 c31：causal-learn `BackgroundKnowledge()` 要求 X → Z、禁止
   Y → Q。`sp.fci` 的签名是 `(data, variables, alpha, max_cond_size, ci_test, possible_dsep)`，
   没有 `required=` / `forbidden=`；`sp.pc_algorithm` 有。建议 FCI 用同样的参数名。

4. **C4 GCM 反事实。** 第 7 章 c27–c34：`gcm.InvertibleStructuralCausalModel` 加线性加性噪声机制，
   对观测单位 (S,Q,X,Y,P) = (.5,.4,.5,.75,.34) 求 do(X = .21) 的反事实。本书移植只能手写
   "溯因–干预–预测"：
   ```python
   b_y = sp.regress("Y ~ S + Q + X", data=dfg).params
   b_p = sp.regress("P ~ X + Y", data=dfg).params
   y_cf = .75 + b_y["X"] * (.21 - .5)
   p_cf = .34 + b_p["X"] * (.21 - .5) + b_p["Y"] * (y_cf - .75)   # 与 Stata 相同（ex7_4 ✅）
   ```
   `sp.counterfactual_data` 只是把合成控制 / ITS 结果整理成表，不是这个功能。建议提供
   "给定 DAG + 每个节点的回归模型 → 干预分布抽样 / 单位反事实"的接口（线性情形可精确计算）。

5. **C5 其它因果发现方法。** 第 13 章 c39–c50 用 GAM 拟合两个方向的回归再做 HSIC 检验
   （ANM），以及 gCastle `ANMNonlinear`；c74 的 `NotearsNonlinear`（MLP）和 GOLEM；第 14 章的
   DECI（causica）。StatsPAI 有线性 `sp.notears`、`sp.lingam`、`sp.ges`、`sp.pc_algorithm`、
   `sp.fci`，没有这几种。HSIC 检验本身也没有（可作为通用独立性检验）。

6. **C6 深度 CATE 估计量。** 第 11.1 章 CATENets 的 TARNet、SNet，和基于 DistilBERT 的
   CausalBERT（文本作为混杂）。需要 PyTorch，优先级低，记录在此。

## D. 文档与接口

1. **D1 `sp.partial_corr_pvalue` 的文档。** 文档字符串写 "applies a Fisher-z transform to the
   residual correlation with df = n - |Z| - 2"，代码是
   `z = atanh(r)·√(n − k − 3)`，`p = 2·Φ(−|z|)`（正态，不是 t 分布）。数值上：
   ```python
   sp.partial_corr_pvalue(d.S, d.P, d[["R"]])   # 0.8815257（ch13_pqrs.csv）
   ```
   Stata：`pcorr s p r` 给出 r = −.0047223（`pcorr` 不存 p 值）；
   `2*normal(-abs(atanh(r))*sqrt(N-4))` = .8815257，与 StatsPAI 一致；
   t 检验（`regress s p r` 的 p 值）是 .8814964。所以实现是对的（这正是 PC 的 Fisher-z 检验），
   只是文档写错了自由度、也没说是正态近似。主分支 `causal_discovery/pcmci.py:79` 同样。

2. **D2 `sp.spearman` 的结果字段。**
   ```python
   r = sp.spearman(df, "x", "y")
   r.estimates    # {'t': 1.9e8}  —— 只有 t 统计量
   r.statistic    # 0.99999       —— 这才是 ρ
   ```
   Stata `spearman` 把 ρ 存在 `r(rho)`。建议 `estimates` 里加 `rho`，与 `sp.pwcorr` 等相关系数函数一致。

3. **D3 `sp.metalearner` 的 `.estimate`。** 第 9 章 c31/c45/c51 书中比较 S/T/X-learner 的
   `cate_estimates.mean()`（12,547 / 12,513 / 12,565）。StatsPAI：
   ```python
   for L in ["s", "dr"]:
       r = sp.metalearner(train, y="earnings", treat="t", covariates=["age", "python_proficiency"],
                          learner=L, outcome_model=HistGradientBoostingRegressor(random_state=0))
       print(L, r.estimate)            # 两个都是 12636.789…
       print(sp.predict_cate(r, train[X]).mean())   # S 12526.7，DR 12650.4
   ```
   文档 Notes 说明了 ATE 一律用 AIPW 伪结果计算（v1.11.4 起），所以不算错误；但用户按 learner
   比较 `.estimate` 会看到完全相同的数而误以为 learner 没起作用。建议在结果里同时给出
   `mean_cate`（所选 learner 的 CATE 均值），或在 `summary()` 里写明 ATE 来自 AIPW。

## 不是 StatsPAI 的问题

- **书中的数字多数不能逐位复现。** 第 5、6（GPS、IV）、7、8 章的 notebook 没设随机种子；第 13、14 章
  的数据由 gCastle 的 `DAG.scale_free` / `IIDSimulation` 生成（本仓库不依赖 gCastle）。移植脚本设
  `np.random.seed(45)`（第 13 章用书中的 18、第 14 章用 11）自己抽样，所以和书中数字接近但不同；
  StatsPAI 与 Stata 用的是同一份保存下来的数据，对照全部一致。第 2 章 Spearman（c13–c18）书中
  输出来自 notebook 的运行状态，用书中代码无法得到，已在脚本中注明。
- **DoWhy 的默认设置。** `propensity_score_weighting` 用 scikit-learn 的 `LogisticRegression()`，默认带
  L2 惩罚（C = 1），所以书中 IPW（收入 10,313.6；药物 0.0481）与无惩罚 logit 的 StatsPAI / Stata
  （10,315.7；0.0542）不同；`distance_matching` 只取一个最近邻、任意打破并列（年龄是整数，并列很多），
  `teffects nnmatch` 和 `sp.match(method="nnmatch")` 保留全部并列（10,382 vs 书中 10,118）。
- **第 5 章 c17 书中 R² = 1.000** 不是代码能产生的结果（噪声 0.2），输出时间戳比其它单元早一天，
  应来自旧版本的单元。
- **LiNGAM 在高斯数据上找错方向**（第 13 章 c54，书中 ICA-LiNGAM 也错）：这是方法的识别条件。
- **Stata `pcorr` 不存 p 值**（只有 `r(p_corr)`、`r(sp_corr)`、`r(df)`、`r(N)`），do 文件用公式自己算。
- **LightGBM / EconML / CausalPy 的结果**（元学习器 MAPE、提升模型期望响应、贝叶斯合成控制权重）
  依赖各自的实现和随机划分，移植用 scikit-learn 的 `HistGradientBoostingRegressor` 和
  `sp.synth(method="bayesian")` 运行展示，不作对照。`sp.synth(method="bayesian")` 的后验均值权重
  （0.093 / 0.086 / 0.821）与书中 CausalPy 的（0.08 / 0.09 / 0.84）接近。
