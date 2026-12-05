# StatsPAI 问题汇总 — Gaillac & L'Hour《Machine Learning for Econometrics》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP
  （lassopack `lasso2`/`rlasso`、pdslasso `ivlasso`、`ivreg2`、`synth`）。
- 范围：书的仓库 [jeremylhour/ml4econometrics](https://github.com/jeremylhour/ml4econometrics)（固定提交 `f82e49d`）
  第 1、2、4、5、6、7、8、10 章中能产生数字的代码。脚本在
  [`books/gaillac-lhour-ml-econometrics/`](../books/gaillac-lhour-ml-econometrics/)，逐例报告见
  [`parity/PARITY.md`](../books/gaillac-lhour-ml-econometrics/parity/PARITY.md)。
- 复现数据：`gl_data.load(...)`（`books/gaillac-lhour-ml-econometrics/gl_data.py`，固定 URL）；模拟数据由各章脚本写入
  `~/.cache/gl-ml4e-data/sim/`。
- 已对照 StatsPAI `CHANGELOG.md` 的 [Unreleased]：其中没有与下列问题相关的修复。
- 结论：所有能逐数对照的估计（OLS、2SLS、LIML、Fuller、面板 within-IV、`rlasso`、`rlasso_iv`、固定惩罚的 lasso 与 ridge、
  logit 与 AUC、双重选择、DML、Fisher 检验、回归式 V 的合成控制）都与 Stata 一致；没有 StatsPAI 算错的数字。
  下列问题是识别失败时的处理、缺少的接口与文档。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.rlasso_iv` 在第一步一个工具变量都没选中时仍返回估计值，且 `selection["n_selected_Z"]` 把选中的控制变量也算作工具变量 | 识别失败未报告 | ch07 |
| B1 | `sp.synth` 不能指定预测变量权重 V（Stata `synth, customV()`），书中"所有州用加州的 V"的安慰剂检验只能调私有函数 | 缺少接口 | ch10 |
| B2 | `sp.shrinkage` 的 `intercept` 是中心化预测变量下的截距（ȳ），不是原尺度截距；`standardize=False` 时尤其容易误用 | 文档 / 易错 | ch02 |
| C1 | `rlasso` 家族没有"给定惩罚、单位载荷"的 lasso；`penalty={"homoscedastic": "none"}` 仍用数据驱动的载荷 | 缺少接口 | ch05 |
| C2 | `sp.rlasso(post=False, control={"iteration": "lassopack"})` 用 lasso 残差更新载荷，对应 Stata `rlasso, lassopsi`，不是 Stata 默认 | 文档 | ch08 |
| C3 | ROC/AUC 只有 `sp.epi.roc_curve`，顶层没有 `sp.roc_curve` | 可发现性 | ch01 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 6 条逐条处理完毕：5 条已修，1 条无法复现；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_systems.py`、`tests/test_book_dec05_causal.py` 和 `tests/test_book_dec05_mlsel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.rlasso_iv` 双重选择路径下，`n_selected_Z` 只数工具变量，控制变量另记 `n_selected_X_first_stage`。一个工具都没选中时返回 NaN 并发 `UserWarning`，对应 Stata `ivlasso` 省略 lpolpc |
| B1 | 已修 | 新增 `sp.synth(custom_v=...)`，对应 Stata `customV()`，预测变量按标准差缩放，安慰剂也用同一个 V。`customV(1 2 1 1 3 3 3)` 下 RMSPE 0.0611116528 与 Stata 一致到 1e-4 |
| B2 | 已修 | 新增 `params_original` 和 `intercept_original`，与 scikit-learn `Ridge` 的 `coef_` / `intercept_` 一致到 1e-10（即报告期望的 0.344640）。docstring 写明 `intercept` 是 y 的均值 |
| C1 | 已修 | 只改文档：`"none"` 只把惩罚水平固定在 `lambda.start`，载荷仍由数据决定；固定惩罚、单位载荷的 lasso 用 `sp.shrinkage(method="lasso", penalty=..., standardize=False)` |
| C2 | 已修 | 文档写明默认对应 Stata `rlasso, lassopsi`，并新增可选的 `control["lassopsi"]`。`post=False, lassopsi=False` 给出 Stata 默认 `rlasso, robust` 的 0.3481522786 / −0.8458724526。默认不变 |
| C3 | 无法复现 | `sp.roc_curve` 在 1.47.0 已是顶层函数（惰性加载，`dir(sp)` 里看不到） |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 识别失败未报告

1. **A1 `sp.rlasso_iv` 在没有选中任何工具变量时返回一个由舍入噪声算出的数。**
   书第 7 章（Cornwell–Trumbull 犯罪面板）：县内去均值后，288 个控制变量、98 个工具变量，选择控制变量与工具变量
   （`select_X=True, select_Z=True`）。
   ```python
   # books/gaillac-lhour-ml-econometrics/ch07_extensions.py 构造的去均值数据
   import numpy as np, pandas as pd, statspai as sp
   dm = pd.read_csv("~/.cache/gl-ml4e-data/sim/ch07_crime_demeaned.csv")
   x = dm[[f"x{j}" for j in range(1, 289)]].to_numpy(); z = dm[[f"z{j}" for j in range(1, 99)]].to_numpy()
   r = sp.rlasso_iv(dm.lcrmrte.to_numpy(), dm.lpolpc.to_numpy(), z, x=x, select_X=True, select_Z=True)
   r.coef, r.se        # 0.7377, 5.2217
   r.selection         # {'n_selected_Z': 2, 'n_selected_X': 282}
   ```
   Stata：`ivlasso lcrmrte (x1-x288) (lpolpc = z1-z98), robust` 第 5 步只选中 `x77 x110`、零个工具变量，
   结果为 `lpolpc (omitted)`、"Warning: some coefficients unidentified"。R `hdm::rlassoIV` 同样返回一个数（−0.1674，0.2928）。
   原因：lpolpc 对 (z, x) 的 lasso 只选中两个控制变量（`sp.rlasso`、hdm、Stata 三者一致），所以"最优工具" PZ 是控制变量的
   线性组合；再对控制变量做 lasso 后残差 Zr 只剩舍入误差（并且这一步因拟合近乎完美、载荷趋零而选中了 282 个控制变量）。
   用这样的 Zr 做 IV 得到的系数和标准误没有意义，两种实现给出的数字也毫不相干。
   另外 `n_selected_Z` 实际是第一步 d ~ [z, x] 选中的变量总数（这里两个都是控制变量），名称误导。
   建议：第一步没有选中工具变量（或 Zr 的范数相对 PZ 可忽略）时拒绝估计或给出明确的识别失败提示，与 Stata 一致；
   `selection` 中把选中的工具变量与控制变量分开计数。

## B. 缺少的接口与易错的结果属性

1. **B1 `sp.synth` 不能使用给定的 V。**
   书第 10 章的安慰剂检验与置信区间：把每个州轮流当作处理州，都用加州解出的 V 求供体权重。
   Stata：`synth cigsale $pred, trunit(`i') trperiod(1989) customV(v1 ... v7)`。
   StatsPAI 的 `v_method` 只有 `auto / nested / equal / regression`，没有自定义 V；本书只能直接调用内部求解器
   `statspai.synth._core.solve_simplex_weights(sqrt(V) * X1 / scale, sqrt(V)[:, None] * X0 / scale)`，
   并自己按 `ddof=1` 的标准差缩放预测变量（与 `regression_based_v` 内部一致）。
   建议：增加 `v=`（或 `custom_v=`）参数，并在结果中给出所用的 `scale`。

2. **B2 `sp.shrinkage(...).intercept` 不是原尺度的截距。**
   ```python
   df = pd.read_csv("~/.cache/gl-ml4e-data/sim/ch02_ridge.csv"); cols = [f"x{j}" for j in range(1, 501)]
   r = sp.shrinkage(df, "y", cols, method="ridge", penalty=1.0, standardize=False)
   r.intercept                                          # 0.014282 = mean(y)
   r.intercept - df[cols].mean().to_numpy() @ r.params  # 0.344640，即 sklearn Ridge(alpha=1).intercept_
   ```
   Stata（Mata 解正规方程，中心化数据）与 scikit-learn 都报告 0.344640。`r.predict()` 是对的（与 sklearn 差 3e-14），
   只是 `intercept` 属性是中心化预测变量下的截距。文档只说 "``params`` (coefficients of the standardised predictors),
   ``intercept``"，`standardize=False` 时系数已是原尺度，用户自然会把 `intercept` 当作原尺度截距。
   建议：文档写明，或另给 `intercept_original`。

## C. 文档与可发现性

1. **C1 没有给定惩罚、单位载荷的 lasso（rlasso 家族）。**
   书第 5 章双重选择用目标函数 (1/n) SSR + α Σ|b|、固定的 BCH 惩罚 α。Stata：`lasso2 y x*, lambda(n·α) unitloadings`。
   `sp.rlasso(X, y, penalty={"homoscedastic": "none", "lambda.start": n*α})` 仍按数据计算载荷（与 hdm 相同），
   选中的变量与 sklearn `Lasso(alpha=α/2)` 不同（n = 200、p = 50 的模拟例：23 个对 14 个）。本书改用
   `sp.shrinkage(..., method="lasso", penalty=n*α, standardize=False)`，与 `lasso2` 完全一致（60 个估计全部 ✅）。
   建议：在 `sp.rlasso` 文档的 `"none"` 说明中写明载荷仍是数据驱动的，并指向 `sp.shrinkage`。
   附：`sp.shrinkage` 给单个惩罚值时仍做 m 折交叉验证（至少 2 折），仅为得到一个拟合也要多算几次。

2. **C2 `post=False` 的 lassopack 迭代对应 Stata `rlasso, lassopsi`。**
   书第 8 章图 8.1：500 个单位、800 个控制变量，处理组 60 人。
   `sp.rlasso(W1, Y1, post=False, control={"iteration": "lassopack"})` 的 W1 系数 0.17318、截距 5.66103，
   与 `rlasso y w1-w800 if d == 1, robust lassopsi` 逐位一致；Stata 默认（不加 `lassopsi`，载荷用 post-lasso 残差）
   给出的 lasso 系数是 0.42173、截距 5.72076。StatsPAI 无法得到 Stata 默认设置下的 lasso 系数。
   建议：文档写明这一对应关系，或增加 `psi_from="post"` 一类的选项。

3. **C3 ROC/AUC 函数不在顶层。**
   `sp.epi.roc_curve(y, score)` 给出 AUC 与 DeLong 标准误，与 Stata `roctab` 一致（✅），但顶层没有 `sp.roc_curve`，
   容易被当作"StatsPAI 没有 AUC"。`sp.logit(...).summary()` 只显示样本内 AUC。
   建议：在顶层导出 `roc_curve`。

## 不是 StatsPAI 的问题

- **Stata `synth` 把供体权重四舍五入到 0.001**（`synth.ado` 中的 `roundmat`），合成结果与 RMSPE 都用舍入后的权重，
  因此权重只能对到 5e-4（⚠️）。
- **合成控制安慰剂中 4 个州（9、11、20、31）的权重不唯一**：其预测变量落在其他州的凸包内，加权拟合恰好为零，
  StatsPAI 返回最小范数解、Stata 内点法返回另一个解，安慰剂 MSPE、比值与置信区间随之不同（❌，见 PARITY_NOTES）；
  两个 p 值相同。
- **nested V 搜索**：R `Synth`（书）、Stata `synth, nested` 与 `sp.synth(v_method="nested")` 各自寻优，结果不必一致。
- **lassopack `lasso2` 默认 `tolzero(1e-4)`** 把 1e-4 以下的系数归零，会丢掉精确解中系数为 7.7e-5 的变量；
  do-file 用 `tolzero(1e-10)`。
- **书的代码错误**（均在脚本中说明并按正确做法实现）：
  - `ch05_methodology/lalonde.ipynb` 的 DML 循环中 `y_hat` 取自处理模型（`v["treatment"].predict`），结果模型拟合后从未使用；
    协变量表把 `noincome74` 写了两次、漏了 `noincome75`；实验估计的标准误用 n − 1 作除数。
  - `double-selection.ipynb` 交叉拟合中的惩罚少了因子 2（照书保留）。
  - `ch07_extensions/CrimeIV.R` 构造 96 列工具变量却只给 64 个列名，R 在 `colnames(polyIV) <- npolyIV` 处报错停止，
    后面的"Within, large"与 cluster-Lasso 两行无法由公开代码得到。
  - `synthetic control application.ipynb` 最后一节（Chernozhukov et al. 2017 的 conformal p 值）使用了未定义的
    `u_hat_p`、`post.ind`。
  - `BonusAngristKrueger.R` 的 `ivmodel(Y, D, Z = z, X = z)` 把同一矩阵同时当作工具变量和控制变量，未移植。
  - `BonusBLPhdm.R` 扩展模型的控制变量矩阵中 `air` 出现两次（hdm 照样运行；对照版本只保留一次）。
