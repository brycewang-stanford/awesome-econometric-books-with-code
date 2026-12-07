# StatsPAI 问题汇总 — Mitchell《Interpreting and Visualizing Regression Models Using Stata》第 2 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都不在里面。
- 范围：第 2–19 章。Stata Press 只公开数据（`ivrm2`），不公开 do 文件，所以例子按目录重建。脚本在
  [`books/mitchell-interpreting-regression-models/`](../books/mitchell-interpreting-regression-models/)，
  逐例报告见 [`parity/PARITY.md`](../books/mitchell-interpreting-regression-models/parity/PARITY.md)
  （219 ✅ · 4 ⚠️ · 1 ❌，差异全部在第 15 章）。
- 复现数据：`ivrm_data.load(...)` 来自 `books/mitchell-interpreting-regression-models/ivrm_data.py`，
  从 <https://www.stata-press.com/data/ivrm2/> 下载；NHANES II 来自 Stata 18 手册数据（`webuse nhanes2`）。
  ```python
  import numpy as np, pandas as pd, statspai as sp, ivrm_data
  ```

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.svyglm(family="binomial")` 用 NHANES 原始权重时发散（系数约 −1.3e10），权重除以均值后与 Stata 一致 | 算错的数值 | 19 |
| A2 | `sp.mixed` 默认停止准则太松：似然在某个方差上很平时，停在最大值之前（对数似然 −18136.293975，Stata −18136.293746） | 算错的数值 | 15 |
| B1 | `sp.mixed` 和 `sp.svyglm` 的结果不带系数协方差矩阵，`sp.lincom` / `sp.test` / `sp.margins` 全部拒绝 | 缺功能 | 15–17, 19 |
| B2 | `sp.margins` / `sp.margins_at` / `sp.contrast` 拒绝 `sp.panel(method="re")` 的结果（`link=None`），Stata 在 `xtreg` 之后可用 `margins` | 缺功能 | 15–17 |
| B3 | `sp.panel` 的时间变量同时作为回归元时报错 `The column label 'obsday' is not unique` | 报错 | 16 |
| B4 | `sp.panel` 的系数名与 `sp.regress` 不一致（`group[2]:obsday`，`sp.regress` 是 `C(group)[T.2]:obsday`），同一个 `sp.lincom` 表达式不能复用 | 不便 | 15–17 |
| B5 | `sp.mlogit(base=)` 是排序后的位置下标，不是类别值；文档又说 "Equivalent to Stata's `mlogit y x, base(0)`"，容易误用 | 不便 | 18 |
| B6 | `sp.margins(at=)` 每个变量只接受一个值，`margins, dydx(x) at(z=(...))` 要逐点循环 | 不便 | 3, 5, 6, 10–14, 18 |
| B7 | `sp.nlcom` 里 `I(age ** 2)` 这类名字要写成 `_b[I(age ** 2)]`，直接写报 "function 'I' not available" | 不便 | 3, 11 |
| C1 | `sp.contrast` 只有 `r` / `ar` / `gw`，没有 Stata 的 `g.` `a.` `h.` `j.` `p.` `q.` 和自定义权重 `{A w1 w2 ...}`，也没有 `A@B`（简单效应）和 `A#B`（交互对比） | 缺功能 | 7–9 |
| C2 | 没有 `anova`、`mkspline`、`fp`（分数多项式）、~~`nl`~~（撤销：`sp.nls` 在 1.47.0 已有，公式或可调用函数，可估计未知节点） | 缺功能 | 3, 4, 8, 9 |
| C3 | `sp.mixed` 没有残差协方差结构（Stata `mixed ..., residuals(un / ar 1 / exchangeable)`） | 缺功能 | 17 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 12 条逐条处理完毕：9 条已修，3 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_multilevel.py`、`tests/test_book_dec05_postest.py` 和 `tests/test_book_dec05_panel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.svyglm` 的 IRLS 在均值为 1 的权重上迭代，不收敛或出现分离时报 `ConvergenceFailure`。NHANES 原始权重下 `_cons` −1.860510、`1.female` −1.926005 等，与 Stata `svy: logit` 一致 |
| A2 | 已修 | 极大值在边界上（corr(_cons,ses) = 1）。`sp.mixed` 现在到达 −18136.293664366，与 lme4 收紧容差的 −18136.2936644434 一致；Stata 停在 −18136.2937457606，收紧容差也不再上升，所以这里不以 Stata 的数为准 |
| B1 | 已修 | `MixedResult.vcov()` 返回带标签的固定效应协方差，`SurveyResult` 新增 `var_cov`、`vcov()` 和设计自由度。mixed 之后 `lincom` 的 se 26.4055509，`svy: logit` 之后 se .0115599063（t 分布 10 个自由度），与 Stata 一致 |
| B2 | 已修 | 静态面板结果记录 `link="identity"`，RE 之后可用 `sp.margins` / `sp.margins_at`。`margins group` 304.511456（se 0.6412552243）等，与 Stata `xtreg, re` 之后一致到 1e-9 |
| B3 | 此前已修 | 时间变量同时作回归元时 `sp.panel` 已能拟合 |
| B4 | 此前已修 | `sp.panel` 的系数名已与 `sp.regress` 相同（`C(group)[T.2]:obsday`） |
| B5 | 此前已修 | 已有 `base_value=`，docstring 写明 `base` 是位置下标，并与 Stata `baseoutcome()` 对照 |
| B6 | 已修 | `sp.margins(at=)` 接受取值列表，多个列表取笛卡尔积。`dydx(age) at(age=(20 30 60))` 给出 0.3376446656 / 0.2571958815 / 0.0158495292，与 Stata 一致 |
| B7 | 已修 | `sp.nlcom` 可以直接写 `I(age ** 2)` 这类名字。`-age/(2*I(age ** 2))` 得 61.97013906734（se 1.128381936），与 Stata 一致 |
| C1 | 已修 | `sp.contrast` 新增 `g.` `a.` `h.` `j.` `p.` `q.` 算子和加权的 `gw.` `hw.` `jw.`、自定义权重矩阵、`@` 简单效应和 `#` 交互对比，以及联合 Wald 检验，与 Stata `contrast` 一致到 1e-10。原有 r / ar / gw 路径的输出不变 |
| C2 | 已修 | 新增 `sp.anova`（type I / II / III，type III 对 Stata `anova` 的偏平方和，type II 对 R `car::Anova`）、`sp.mkspline`（线性、pctile、3 / 5 / 7 个节点的三次样条和指定节点，均对 Stata）和 `sp.fracpoly`（FP1、FP2、scale、center、powers()，对 Stata `fp`） |
| C3 | 已修 | `sp.mixed` 新增 `residuals=`（independent、exchangeable、ar1、unstructured）、`residuals_time=` 和 `residuals_by=`（一层异方差）。wagepan 前 150 个面板上 EX、AR、RIAR、RCHET、UN 五种结构的 ll 与 Stata 相对差小于 1e-10，例如 UN −557.8414579268 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.svyglm(family="binomial")` 在大权重下发散。** Stata：
   `svyset psu [pweight=finalwgt], strata(strata)` 后 `svy: logit highbp c.age##i.female`，
   系数 age 0.036992、1.female −1.926005、1.female#c.age 0.029480、_cons −1.860510。
   ```python
   d = ivrm_data.load("nhanes2")
   des = sp.svydesign(d, weights="finalwgt", strata="strata", cluster="psu", nest=True)
   sp.svyglm("highbp ~ age * C(female)", des, family="binomial").params
   # Intercept -1.34e10, C(female)[T.1] 9.89e9, age 2.93e8, ...   （RuntimeWarning: overflow in exp）
   d["w1"] = d.finalwgt / d.finalwgt.mean()
   des1 = sp.svydesign(d, weights="w1", strata="strata", cluster="psu", nest=True)
   sp.svyglm("highbp ~ age * C(female)", des1, family="binomial").params
   # -1.860510, -1.926005, 0.036992, 0.029480   与 Stata 一致（标准误也一致）
   ```
   原因（`survey/estimators.py` 的 `_irls_fit`）：初值 `mu = (w*y + 0.5)/(w + 1)` 用了原始权重。
   `finalwgt` 在 2,000–80,000 之间，于是 `mu` 几乎正好是 0 或 1，`eta` 极端，第一步 IRLS 就发散。
   R 的 `svyglm` 先把权重缩放到均值 1（`rescale=TRUE`）。建议在 IRLS 内部用 `w / w.mean()`：
   Logit 系数和线性化标准误都不依赖权重的尺度。

2. **A2 `sp.mixed` 在平坦似然上提前停止。** Stata：`mixed read c.ses##i.schtype || schoolid: ses, cov(un)`，
   log likelihood = −18136.293746，var(_cons) = 4.917（s.e. 74.0），var(ses) = 12.133，var(Residual) = 10015.67。
   ```python
   d = ivrm_data.load("school_read").astype({"schtype": int})
   for k in (2, 3):
       d[f"st{k}"] = (d.schtype == k) * 1.0; d[f"ses_st{k}"] = d.ses * d[f"st{k}"]
   X = ["ses", "st2", "st3", "ses_st2", "ses_st3"]
   r = sp.mixed(d, "read", X, "schoolid", x_random=["ses"], method="ml")
   r.log_likelihood, r.variance_components["var(_cons)"]   # -18136.293975, 8.28
   r = sp.mixed(d, "read", X, "schoolid", x_random=["ses"], method="ml", tol=1e-12, maxiter=5000)
   r.log_likelihood, r.variance_components["var(_cons)"]   # -18136.293752, 5.20
   ```
   默认 `tol=1e-9` 时对数似然比 Stata 低 2.3e-4，说明还没到最大值；系数相对差 3e-4，Wald 检验 11.811（Stata 11.817）。
   另外两个随机斜率模型（`school_math` 的 gender、`school_write` 的 ses）对数似然与 Stata 相差 1e-9，
   方差相差 0.01–0.1%，那是似然本身平坦，不算问题。建议停止准则同时看梯度范数，或像 Stata 一样
   用 `ltolerance`（对数似然相对变化）加 `nrtolerance`（缩放梯度）。

## B. 报错与不便

1. **B1 `sp.mixed`、`sp.svyglm` 不带协方差矩阵。**
   ```python
   d = ivrm_data.load("sleep_cat3conlin").astype({"group": int, "id": int})
   for g in (2, 3):
       d[f"g{g}"] = (d.group == g) * 1.0; d[f"g{g}day"] = d[f"g{g}"] * d.obsday
   r = sp.mixed(d, "sleep", ["g2", "g3", "obsday", "g2day", "g3day"], "id", x_random=["obsday"], method="ml")
   sp.lincom(r, "obsday + g2day")   # 报错：needs their full covariance matrix
   sp.lincom(r.to_econometric_results(), "obsday + g2day")   # 同样报错
   r.wald_test(["g2day", "g3day"])  # 可用：chi2 11.832，与 Stata testparm 一致
   ```
   Stata：`mixed sleep i.group##c.obsday || id: obsday, cov(un)` 后 `lincom obsday + 2.group#c.obsday`、
   `margins group, dydx(obsday)` 都可以。`sp.svyglm` 的 `SurveyResult` 同样只有 `std_errors`（第 19 章的
   `margins` 因此没有做）。系数与标准误本身都与 Stata 一致（`mixed` 到 1e-6），只是没把协方差矩阵存进结果。
   建议存 `vcov`（`mixed` 的固定效应块、`svyglm` 的线性化夹心矩阵），让 `lincom` / `test` / `margins` 能用。

2. **B2 `sp.margins` 拒绝 `sp.panel(method="re")`。**
   ```python
   d["t"] = d.obsday
   fe = sp.panel(d, "sleep ~ C(group) * obsday", entity="id", time="t", method="re")
   sp.margins_at(fe, data=d, at={"group": [1, 2, 3]})
   # MethodIncompatibility: the prediction scale of this model (link=None) is not supported
   ```
   随机效应 GLS 是线性模型，`margins` 的线性预测完全可以算。`sp.lincom` / `sp.test` 在同一结果上可用，
   所以章节里用它们代替。

3. **B3 `sp.panel` 的时间变量也是回归元时报错。** `sp.panel(d, "sleep ~ obsday", entity="id", time="obsday", method="re")`
   报 `ValueError: The column label 'obsday' is not unique`（`panel/_ssc.py` 第 233 行 `data[cols + extra]` 把
   `obsday` 选了两次）。Stata `xtset id obsday` 后 `xtreg sleep obsday, re` 没问题。绕过办法是复制一列 `t` 当时间。
   建议 `cols + extra` 去重。

4. **B4 系数命名不一致。** `sp.regress("sleep ~ C(group) * obsday")` 给 `C(group)[T.2]:obsday`，
   `sp.panel` 同一公式给 `group[2]:obsday`，常数分别叫 `Intercept` 和 `const`。在两个模型之间比较或复用
   `lincom` 表达式时要改名。

5. **B5 `sp.mlogit(base=)` 是位置下标。** `haprate` 取 1、2、3，`sp.mlogit(..., base=1)` 以 **2** 为基准（方程 `[1]`、`[3]`），
   与 Stata `mlogit ..., base(2)` 一致；`base=2` 则以 3 为基准。参数说明写了 "index into sorted unique values"，
   但同一个 docstring 里又说 "Equivalent to Stata's `mlogit y x, base(0)`"，读者容易当成类别值。
   建议接受类别值（如 `base_value=`），或至少改掉那句说明。

6. **B6 `sp.margins(at=)` 每个变量只接受一个值。** `sp.margins(fit, data=d, variables=["age"], at={"age": [20, 30]})`
   报 `ValueError`（长度不匹配）。Stata 的 `margins, dydx(age) at(age=(20(10)80))` 一次给出全部点。
   章节里用循环（`ivrmfit.slopes`），结果都与 Stata 一致。建议 `at=` 接受列表并像 `sp.margins_at` 一样展开网格。

7. **B7 `sp.nlcom` 不认 `I()` 名字。** `sp.nlcom(fit, "-age/(2*I(age ** 2))")` 报 "function 'I' not available"；
   写成 `"-_b[age]/(2*_b[I(age ** 2)])"` 就可以（峰值 52.985，s.e. 0.4467，与 Stata 一致）。`sp.lincom` 不需要 `_b[]`。

## C. 缺功能

1. **C1 `sp.contrast` 的运算符太少。** 只有 `method="r"/"ar"/"gw"`。第 7 章的 `contrast g.educ4`、`a.`、`h.`、`j.`、
   `p.`、`q.` 和 `contrast {educ4 -1 1 0 0}` 都只能用 `sp.lincom` 按权重手写（`ivrmfit.lcw`），结果与 Stata 一致。
   注意 Stata 的 `p.` 用类别值做多项式、`q.` 用类别序号，权重是正交归一权重再除以 √k。
   简单效应 `contrast r.treat@depstat` 用 `sp.contrast(..., subset=d.depstat == k)` 逐层做；交互对比
   `contrast r.treat#r.depstat` 只能用 `sp.lincom`。另外 `sp.contrast` 用的是按观测平均的边际（asobserved），
   Stata 的 `contrast` 默认 asbalanced；在有交互的模型里两者不同，本书的例子都绕开了这一点。

2. **C2 没有 `anova`、`mkspline`、`fp`（~~`nl`~~ 已撤销）。** `anova opt treat##depstat` 的主效应 F 检验用效应编码
   `C(treat, Sum) * C(depstat, Sum)` 加 `sp.test` 得到，与 Stata 一致（第 8、9 章）；样条手工构造；
   `fp <age>` 用 44 个 `sp.regress` 循环按偏差挑选（选中 (1, 2)，偏差 740621.04，与 Stata 一致）；
   未知节点的 `nl` 已改用 `sp.nls`（新增 `sec4_7_nl`，✅）：教育是整数年，残差平方和在每两个整数之间各有一个局部极小，
   结果取决于初值；两边都从 8.5, 9.5, …, 17.5 出发并取残差平方和最小者（节点 13.519），系数与标准误一致。

3. **C3 `sp.mixed` 没有残差协方差结构。** 第 17 章的 `mixed sleep i.month || id:, residuals(un, t(month))`、
   `residuals(ar 1, ...)` 无法复现，只做了随机截距（可交换结构）。

## 不是 StatsPAI 的问题

- **`margins, at()` 网格的顺序。** `regress realrinc c.age##c.educ i.female` 后
  `margins, at(educ=(8 12 16 20) age=(30(10)70))`，Stata 按变量进入模型的顺序排网格（age 在外层），
  不按 `at()` 里写的顺序。`sp.margins_at` 按字典顺序排（第一个键在外层）。数值相同，只是行序不同；
  脚本按 Stata 的顺序写字典。
- **`ptest` 在 `anova` 之后。** `anova` 后的 `test treat` 不存 `r(p)`，导出时用 `Ftail(r(df), r(df_r), r(F))` 计算。
- **第 15 章 `sec15_2_slope_vc`、`sec15_5_mixed_vc`（⚠️）。** 两个程序的对数似然相差 1e-9，方差相差 0.01–0.1%，
  原因是似然在学校层截距方差上很平（标准误是估计值的数倍）。
