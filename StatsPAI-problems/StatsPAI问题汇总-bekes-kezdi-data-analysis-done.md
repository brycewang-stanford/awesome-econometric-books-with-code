# StatsPAI 问题汇总 — Békés & Kézdi, *Data Analysis for Business, Economics, and Policy*（2021）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下列问题都不在其中。
- 范围：作者的 Stata 代码覆盖的第 2–15、17–24 章（作者只给 R/Python 代码的案例由本仓库自写
  do 文件）。脚本在 [`books/bekes-kezdi-data-analysis/`](../books/bekes-kezdi-data-analysis/)，
  逐例报告见 [`parity/PARITY.md`](../books/bekes-kezdi-data-analysis/parity/PARITY.md)。
- 复现数据：`read(...)` 来自 `books/bekes-kezdi-data-analysis/bk_data.py`（从 OSF 下载作者的数据）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.synth(v_method="regression")` 在预测变量近似共线时给出完全不同的 V 和权重 | 算错的数值 | 24 |
| B1 | `sp.feols("y ~ x \| c", cluster="c")` 的标准误比 Stata `areg ..., absorb(c) cluster(c)` 小 3.7%，且没有选项得到 `areg` 的口径 | 口径差异 | 23 |
| B2 | `sp.arima` 在平坦的似然上比 Stata 早停（对数似然差 3e-8，系数第五位不同） | 优化精度 | 18 |
| C1 | `sp.var(...).forecast()` 不接受外生变量的未来值 | 缺功能 | 18 |
| C2 | 没有 lowess、CART 回归树；~~随机森林~~（撤销：`sp.regression_forest` 在 1.47.0 已有，grf 式诚实森林，与 Breiman 森林算法不同）、~~交叉验证 lasso（`cvlasso`）~~（撤销：`sp.glmnet(..., cv=True)` 在 1.47.0 已有） | 缺功能 | 14–16 |
| D1 | `sp.regress` 的 DiD 设计检查对 0/1 回归元是三次方复杂度：800 个哑变量要几个小时（拟合本身 2 秒） | 性能 | 14、21 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 6 条逐条处理完毕：4 条已修，1 条部分修复，1 条此前已修；E 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_causal.py`、`tests/test_book_dec05_arima.py`、`tests/test_book_dec05_var.py` 和 `tests/test_book_dec05_spatialfx.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ⚠️ correctness fix。`sp.synth(v_method="regression")` 在所有数据形状下都用 Stata 的 sweep 规则处理共线的预测变量。Haiti 数据的权重 Moldova 0.440、Burundi 0.388、Cameroon 0.171，RMSPE 0.15704，与 Stata `synth` 一致。满秩设计结果不变 |
| B1 | 已修 | 只改文档。选项此前已有：`sp.feols(..., ssc={"k_fixef": "full"})` 即 `areg` 的口径。`sp.feols` / `sp.fepois` 的 docstring 现在列出 `ssc=` 的各个键和取值，以及与 areg、reghdfe、xtreg、xtpoisson 的对应关系 |
| B2 | 已修 | ⚠️ 数值变化。`sp.arima` 默认路径下把尺度不合适的回归元先标准化再搜索，对数似然从 −257.4738317182 升到 −257.4738316937，Stata 为 −257.4738316910 |
| C1 | 已修 | `VARResult.forecast(..., exog=)` 接受未来期的外生变量，点预测与 Stata `fcast compute` 一致 |
| C2 | 部分修复 | 新增 `sp.lowess`。Stata 口径与 Stata `lowess` 一致到 1e-14，R 口径与 R `lowess` 一致到 2e-15。CART 回归树不做，与 `rpart` 一致需要它的 cp 剪枝和用 R 随机数抽折的 10 折交叉验证，Stata 也没有 CART 可对照；树回归可用 `sp.ctree` 和 `sp.regression_forest` |
| D1 | 此前已修 | `sp.regress` 的设计检查已不再是三次方复杂度，150 个 0/1 回归元只需约 0.1 秒 |
| E | 无需改动 | Stata 局部最优、分离处理与随机数的问题，记录备查 |

## A. 算错的数值

1. **A1 `sp.synth(v_method="regression")`：预测变量近似共线时 V 错误。**
   Stata（不加 `nested`，V 来自回归，不涉及搜索）：
   ```stata
   synth gdptb_us cons exp imp gcf land pop inf gdppc_w gdptb_us(2005) gdptb_us(2007) gdptb_us(2009), ///
       trunit(1) trperiod(2010) xperiod(2004(1)2009)
   ```
   ```python
   # books/bekes-kezdi-data-analysis/ch24_appropriate_control_groups_for_panel_data.py 中的 syn_data
   COV = ["cons", "exp", "imp", "gcf", "land", "pop", "inf", "gdppc_w"]
   pred = [(c, slice(2004, 2009), "mean") for c in COV] + [("gdptb_us", y, "mean") for y in (2005, 2007, 2009)]
   r = sp.synth(syn_data, outcome="gdptb_us", unit="ccode", time="year", treated_unit=1,
                treatment_time=2010, special_predictors=pred, v_method="regression", placebo=False)
   r.model_info["predictor_balance"]   # V：imp 6.48、cons 3.38、exp 1.04、GDP 三期 ~2e-9
   ```
   | | V 落在 GDP 2005/2007/2009 | 权重 | 2004–09 RMSPE |
   |---|---|---|---|
   | Stata `e(V_matrix)` | 99.9%（0.405 / 0.304 / 0.291） | Burundi 0.388、Moldova 0.440、Cameroon 0.171 | 0.157 |
   | `sp.synth` | ≈ 0 | Nepal 0.783、Burundi 0.161、Liberia 0.056 | 4.49 |

   原因：`cons + gcf + exp − imp = 100`（占 GDP 的百分比）在每个国家都成立（23 个国家的标准差 9e-7），
   所以这四个预测变量与常数项近似共线。Stata 的 `regsval` 用 `invsym` 求逆，按对角元从大到小
   扫描，把常数项判为共线而去掉；`statspai/synth/_core.py` 的 `regression_based_v` 只在
   "单位数 ≤ 系数个数" 时才用 `_swept_columns`，单位数更多时（本例 23 > 12）用不加主元的
   `np.linalg.lstsq(rcond=None)`，近似共线的四个份额变量得到巨大的斜率，吃掉几乎全部 V。
   把 `_swept_columns`（tol 1e-10）也用在单位数更多的分支，算出的 V 与 Stata 的
   `e(V_matrix)` 逐位一致（cons 6.553e-06、pop 2.6397e-4 等，已手算核对）。
   建议：两个分支都按 `invsym` 的规则处理共线列。
   影响：`v_method="nested"` 的回归 V 初值也来自这里（不过本例 nested 的结果反而比 Stata 好，见 E1）。

## B. 口径差异与优化精度

1. **B1 吸收固定效应 + 同一变量聚类时的小样本校正。**
   Stata：`areg d_surv <累计滞后与控制变量> i.year [w=pop], absorb(c) cluster(c)`。
   ```python
   # ch23_methods_for_panel_data.py 中 imm、cum、ctrl
   f = sp.feols(f"d_surv ~ {cum} + {ctrl} + C(year) | c", data=imm, weights="pop", cluster="c")
   r = sp.regress(f"d_surv ~ {cum} + {ctrl} + C(year) + C(c)", data=imm, weights="pop", cluster="c")
   f.std_errors["L5_d_imm"], r.std_errors["L5_d_imm"]   # 0.0031157 vs 0.0032343（= Stata areg）
   ```
   系数相同。`sp.feols` 沿用 fixest 的规则：固定效应嵌套在聚类变量中时不把它们计入
   (N−1)/(N−K) 的 K；`areg` 计入。两种都是常见口径，但没有参数可以得到 `areg` 的数值
   （fixest 有 `ssc(fixef.K = "full")`）。建议加一个 `ssc=` / `fixef_k="full"` 之类的选项，
   并在文档中说明与 `areg` 的差别。本书改用带国家哑变量的 `sp.regress`（不比较常数项）。

2. **B2 `sp.arima` 在近单位根模型上早停。**
   Stata：`arima lnps, arima(2,1,0) …`（第 18 章 Case–Shiller 的 M4，2000–2016）。对数似然
   Stata −257.47383169，`sp.arima` −257.47383172，AR 与月份系数第五位不同，预测相对差约 1e-4
   （⚠️）。似然非常平坦，属于优化器停止位置的差别，不是模型不同。可考虑收紧默认收敛容差。

## C. 缺功能

1. **C1 `sp.var(..., exog=...)` 估计时接受外生变量，但 `.forecast(h)` 没有传入外生变量未来值的参数。**
   第 18 章的 VAR 预测（含月份哑变量）只能用 `params` 手工递推（结果与 Stata `fcast compute` 一致到 1e-10）。
2. **C2 机器学习部分。** 书中第 14–16 章的 `lowess`、CART 回归树、随机森林
   在 StatsPAI 中没有对应函数（或不确定是否与 Stata/R 一致），这些部分未移植。
   **交叉验证 lasso 已补上（2026-12-03）**：第 14 章按作者 R 代码（caret + glmnet，模型 M8，λ = 0.05, …, 1，5 折）
   用 `sp.glmnet(cv=True, foldid=, lambda_=)`，折与 OLS 交叉验证共用；Stata 端用同一设计矩阵（Python 写入共享缓存）
   在每折上跑 `lasso linear ..., selection(none) lambda() tolerance(1e-12)`，手算合并 MSE。20 个 λ 的 CV MSE、
   λ_min = 0.55、非零系数 48 个、CV RMSE 35.3447 全部 ✅（新增 2 项）。
   注意一个陷阱（不是 StatsPAI 的错）：M8 的稀有交互哑变量在某些训练折内两两完全相同、在测试折内却不同，
   lasso 在两列之间的分配不唯一，glmnet 与 Stata 分法不同，第 4 折的测试误差因此相差 4e-5；
   本书删去在全样本或任一训练折内与前面某列完全相关的 10 列后两边一致到 1e-9。`sp.glmnet` 最好对这种情况给出警告。
   do-file 原有的 `cvlasso`（lassopack，自带随机内层折）仍不运行。

## D. 性能

1. **D1 `check_design` 的 "did = treat × post" 检查是 O(B³)。**
   `statspai/core/_design_guardrails.py` 的 `_run`（约第 727–733 行）对每个 0/1 回归元 `c`，
   遍历其他 0/1 回归元的所有有序对 `(a, b)`，逐一 `np.array_equal(c, a*b)`。B 个哑变量就是
   B·(B−1)·(B−2) 次整列比较，而且在拟合之后无条件执行、没有开关。
   ```python
   rng = np.random.default_rng(0)
   for k in (50, 100, 150):
       d = pd.DataFrame((rng.uniform(size=(2000, k)) < 0.3).astype(int), columns=[f"d{j}" for j in range(k)])
       d["y"] = rng.normal(size=2000)
       f = "y ~ " + " + ".join(d.columns[:-1])
       sp.regress(f, data=d, robust="hc1")                                          # 1.45 s / 7.35 s / 20.8 s
       sp.regress(f, data=d.assign(**{c: d[c] * 2.0 for c in d.columns[:-1]}), robust="hc1")  # 0.04 / 0.07 / 0.14 s
   ```
   第 21 章的交互模型（`i.industry##i.countrycode` 等，8,439 行 × 824 列）：250 列时 357 秒，
   其中 355 秒在 `check_design`（1,030 万次 `array_equal`），拟合与 HC1 只用 2 秒；全部 824 列
   按三次方外推约 3.5 小时（notebook 的单元格 900 秒超时）。
   本书的绕法：把对照哑变量乘以 2（不再是 0/1），`foundfam_owned` 的系数和标准误不变。
   第 14 章 Airbnb 的 M7/M8（数百列交互哑变量）+ 交叉验证整个脚本约 4 分钟，应是同一原因。
   建议：只在列数小（例如 B ≤ 30）时做这项检查，或先按列的 1 的个数/哈希筛选候选对；
   并提供关闭设计检查的参数。

## E. 不是 StatsPAI 的问题

1. **E1 第 24 章 `synth ..., nested`。** Stata 的嵌套搜索停在局部最优：权重 Togo 0.537、
   Cameroon 0.193、Burundi 0.178、Nicaragua 0.078、Liberia 0.013，2004–09 RMSPE 0.0843；
   `sp.synth(..., v_method="nested")` 得到 Togo 0.767、Cameroon 0.191、Nicaragua 0.042，
   RMSPE 0.0679，同一目标函数更小。作者的 README 也说 Python 版与 Stata 结果略有不同。
2. **E2 第 17 章 logit 的准完全分离。** 全样本 X4 模型中几个哑变量准完全分离；Stata 默认删除
   这些变量，`sp.logit` 默认（`perfect_prediction="drop"`）也删除，两边一致。交叉验证部分按作者
   的 R 代码（`glm` 保留）用 `logit, asis` 与 `perfect_prediction="keep"`，也一致。
3. **E3 随机抽样。** 训练/测试划分、交叉验证折、第 24 章伪干预的随机选取都用 `bk_sim.py`
   预先生成的随机数，两边读同一份文件；不是 Stata `runiform()` 的数值。
4. **E4 作者用到的 `crossfold`（ssc）没有安装**，第 13 章交叉验证改为 do 文件里的手写循环。
