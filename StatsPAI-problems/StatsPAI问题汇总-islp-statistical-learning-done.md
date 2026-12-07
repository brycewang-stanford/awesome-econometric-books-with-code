# StatsPAI 问题汇总 — James, Witten, Hastie, Tibshirani & Taylor《An Introduction to Statistical Learning with Applications in Python》

- 原书：<https://www.statlearning.com/>（ISLP，2023）；实验代码 <https://github.com/intro-stat-learning/ISLP_labs>（commit `e80e1ef`），数据来自 ISLP 包（commit `46fb7df`）。
- 本仓库：[`books/islp-statistical-learning`](../books/islp-statistical-learning/)，第 3–7、11–13 章的实验逐个数字对照 Stata；第 8、9 章（树、SVM）只运行不比对；第 2 章（Python 入门）和第 10 章（深度学习，需要 PyTorch）没有移植。
- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版；2026-12-03 核对过 StatsPAI 仓库 `CHANGELOG.md` 的 `[Unreleased]`，下面的缺口都还没有补），对照 Stata 18 MP。
- 结果：**90 项中 89 项完全一致（✅ ≤ 1e-4），1 项是置换检验 p 值（🎲，在蒙特卡洛误差内一致），0 项 ⚠️，0 项 ❌**，见 [`PARITY.md`](../books/islp-statistical-learning/parity/PARITY.md)。
  **没有发现 StatsPAI 算错的数字。** `sp.regress`、`sp.logit`、`sp.poisson`、`sp.vif`、`sp.glmnet`、`sp.pca`、`sp.kaplan_meier`、`sp.survival.logrank_test`、`sp.cox`（Efron 结）、`sp.ttest`、`sp.adjust_pvalues` 与 Stata 一致到 1e-7 以上。下面全部是缺少的功能。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：7 条已修，1 条不改；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_formula.py`、`tests/test_book_dec05_mlsel.py`、`tests/test_book_dec05_postest.py` 和 `tests/test_book_dec05_stats.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修 | 公式里可以写 `poly(x, degree, raw=False)` 和 `ns(x, df=...)`，都是有状态变换，`predict(newdata)` 沿用拟合时的基。系数、SE 和样本外预测与 R `lm` 一致到 1e-9。列名从 0 开始：R 的 `poly(x, 3)1` 在这里是 `poly(x, 3)[0]` |
| 2 | 已修 | `sp.stepwise` 新增 `criterion="cp"`（Mallows Cp）和 `path=True`（返回整条前向路径），`history` 增加 `rss` 和 `variables` 列。Cp 与 RSS 与 R `leaps::regsubsets(method="forward")` 一致到 1e-10，Hitters 上选出书中的 10 个变量 |
| 3 | 已修 | 新增 `sp.discrim`，`method=` 取 lda、qda、naive_bayes、knn。LDA 与 Stata `discrim lda` 一致（e(Ev) 1.25115998050121），后验概率与 `MASS::lda`、`lda(CV=TRUE)`、`MASS::qda` 一致到 1e-15（第 1 行 LDA 后验 0.630567898629303）。朴素贝叶斯与 `e1071::naiveBayes` 一致到 1e-15，k 近邻的后验与 Stata `discrim knn` 完全一致 |
| 4 | 已修 | `sp.pwcompare(adjust="tukey")`（Tukey-Kramer，联合区间）与 Stata `pwcompare, mcompare(tukey)` 一致；`sp.oneway(compare="tukey")` 在组大小不等时与 R `TukeyHSD` 的 p 值一致到 5e-13 |
| 5 | 已修 | 新增 `sp.pls`（PLS1）。截距、`explvar`、`R2` 和 1 到 4 个成分的 CV RMSEP（首个 1.17983954023033）与 R `pls::plsr` 一致。系数按原始尺度给出，即 scikit-learn 的 `coef_`；R 的 `coef()` 是标准化预测变量的系数 |
| 6 | 已修 | 新增 `sp.cv_error`（LOOCV 与 k 折），与 `boot::cv.glm` 的 delta 一致。`y ~ x` 的 LOOCV 为 12.5116087535963 / 12.508408935961；用 R `set.seed(7)` 的折号做 5 折为 7.11783274384355 / 7.07349384552029 |
| 7 | 已修 | 新增 `sp.kmeans` 和 `sp.hclust`。kmeans 与 R `kmeans(algorithm="Lloyd")` 分组相同（tot.withinss 110.617838938957），与 Stata `cluster kmeans` 逐组一致。hclust 在 8 种连接方法和 manhattan、maximum 距离下的高度与 R `hclust` 一致到 1e-12，`merge` 和 `cutree` 完全相同 |
| 8 | 不改 | boosting 和 SVM 与 scikit-learn 重复，没有计量上的增量。与 `rpart` 一致的 CART 需要它的 cp 剪枝和用 R 随机数抽折的 10 折交叉验证，Stata 也没有 CART 可对照；树回归已有 `sp.ctree` 和 `sp.regression_forest` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## 总览（按严重程度）

| # | 问题 | 类型 | 章 |
|:-:|---|---|:-:|
| 1 | 公式里没有 `poly()`（正交多项式）、~~`bs()`（B 样条）~~（撤销：`sp.regress("y ~ bs(x, df=4)")` 在 1.47.0 可用，patsy 的 `bs()`；自然样条可用 `cr()`）、`ns()`（自然样条） | 缺功能 | 3, 5, 7 |
| 2 | `sp.stepwise` 没有 Mallows Cp 准则，也不返回前向路径上每一步的模型 | 缺功能 | 6 |
| 3 | 没有判别分析（LDA、QDA）、朴素贝叶斯和 k 近邻分类 | 缺功能 | 4 |
| 4 | `sp.oneway` / `sp.pwcompare` 没有 Tukey HSD | 缺功能 | 13 |
| 5 | 没有偏最小二乘回归（PLS） | 缺功能 | 6 |
| 6 | 没有普通回归的交叉验证工具（LOOCV、k 折、给定的折） | 缺功能 | 5, 6 |
| 7 | 没有 k-means 和层次聚类 | 缺功能 | 12 |
| 8 | 没有分类/回归树、~~随机森林~~（撤销：`sp.regression_forest` / `sp.probability_forest` 在 1.47.0 已有，grf 式诚实森林）、boosting、SVM | 缺功能（范围外） | 8, 9 |

不是 StatsPAI 的问题（详见各章）：scikit-learn 1.9 改了 LDA/QDA 的协方差分母，与书上的输出不同（第 4 章）；
Caravan 数据的 KNN 有大量等距近邻，结果取决于实现（第 4 章）；Caravan 的 logit 准完全分离，MLE 不存在（第 4 章，StatsPAI 正确地给出警告）；
书上两个第 6 章的数字是 scikit-learn 默认收敛容差下的近似值；`sp.glmnet` 岭回归 λ 的尺度与 scikit-learn 不同（R glmnet 的约定，文档写明）；
Stata `lasso` 会重新标准化并把惩罚权重归一，需要换算（第 6 章）；书在第 13 章打印的是 1 − p。

---

## 1. 没有 `poly()`；~~`bs()` / `ns()`~~ 已可用（中 → 只剩 `poly()`）

ISLP 的 `ModelSpec` 用 `poly('age', degree=4)`（R `poly()` 的正交多项式）、`bs('age', internal_knots=[25,40,60])`、`ns('age', df=5)` 构造设计矩阵。StatsPAI 的公式不认识这三个变换，`sp.regress("wage ~ poly(age, 4)", data=Wage)` 报错。
**更正（2026-12-03）**：`bs()` 与 `cr()` 在 1.47.0 的公式里可用（patsy），第 7 章已改用：
`sp.regress("wage ~ bs(age, knots=(25, 40, 60), degree=3)")` 与 ISLP 的 `BSpline` 系数完全相同（差 0），`bs(age, df=3, degree=0)` 也相同；
自然样条用 `cr(age, knots=(...), lower_bound=, upper_bound=, constraints='center')`，R²、新数据上的拟合值与 `ns()` 一致到 3e-13，GAM（两个 `cr()` + `C(education)`）的 RSS 完全相同。
注意 `cr(df=5)` 的结点位置与 R/ISLP `ns(df=5)` 不同（R² 差 7e-4），必须显式给出结点（20/40/60/80% 分位数）和边界。
剩下的只有正交 `poly()`：本书仍用 [`islfit.py`](../books/islp-statistical-learning/islfit.py) 的 `OrthoPoly` 先生成列再交给 `sp.regress`，结果与书完全相同：

```python
import statspai as sp
from islfit import OrthoPoly
P4 = OrthoPoly(4).fit(Wage.age).frame(Wage.age, "p")          # poly(age, 4)
sp.regress("wage ~ p1 + p2 + p3 + p4", data=P4.assign(wage=Wage.wage))
# Intercept 111.7036, p1 447.0679, p2 -478.3158, p3 125.5217, p4 -77.9112（书上相同）
```

Stata：`isl_poly()`（Mata 中 Gram–Schmidt）生成同样的列，`regress wage p1-p4` 给出同样的系数（差 < 1e-10）；B 样条在 Mata 里用 Cox–de Boor 递推，自然样条的拟合值与 `mkspline ..., cubic knots(...)` 一致。

建议：在公式里支持 `poly(x, d)`（含 `raw=True`），并提供与 R 同口径（结点在 df 对应的内部分位数）的 `ns(x, df=)`，并保存基函数的参数，让 `predict(newdata)` 在新数据上用训练样本的结点和系数（第 5 章验证集、第 7 章画图都需要）。

## 2. `sp.stepwise` 没有 Cp，也不返回路径（中）

书中前向逐步回归用 Mallows Cp = (RSS + 2pσ̂²)/n（σ̂² 来自全模型）打分，在 Cp 第一次不再下降时停止，选出 10 个变量（Assists, AtBat, CAtBat, CRBI, CRuns, CWalks, Division, Hits, PutOuts, Walks）。`sp.stepwise` 只有 `aic`/`bic`/`adjr2`/`pvalue`；`sp.best_subset` 有 `cp`，但那是最优子集而不是前向。书里还要整条前向路径（0–19 个变量）的样本内 MSE 和 5 折交叉验证 MSE（每折重新搜索）。
本书用 NumPy 循环实现，最终模型用 `sp.regress`；Stata 用 Mata 写同样的搜索，路径上 20 个样本内 MSE 和 20 个 CV MSE 全部一致。

建议：`sp.stepwise(..., criterion="cp", sigma2=None)`，并返回每一步加入的变量和对应拟合（或提供 `path=True`）。

## 3. 没有 LDA / QDA / 朴素贝叶斯 / KNN（中）

第 4 章用 scikit-learn。Stata 有 `discrim lda/qda/knn`。本书把 LDA、QDA 写进 `islfit.py`（见下文 scikit-learn 1.9 的变化），朴素贝叶斯和 KNN 用 scikit-learn；与 Stata `discrim`（`priors(proportional)`）及 Stata 手算的朴素贝叶斯相比，均值、先验、典型判别系数、协方差、后验概率、混淆矩阵全部一致。

建议：提供 `sp.discrim(method="lda"|"qda"|"knn")`（对应 Stata `discrim`，含 `estat loadings` 的典型判别系数）和高斯朴素贝叶斯。

## 4. 没有 Tukey HSD（低）

```python
sp.oneway(L, "ret", "mgr", compare="tukey")
# MethodIncompatibility: oneway: unknown compare 'tukey'. -> Use 'bonferroni', 'sidak' or 'scheffe'.
```

`sp.pwcompare` 的 `adjust` 也只有 `none/bonferroni/sidak/holm`。本书用 statsmodels `pairwise_tukeyhsd`（书中代码），10 对差值和调整后 p 值与 Stata `pwmean returns, over(manager) mcompare(tukey) effects` 一致（例如 1 vs 2：p = 0.18616）。
建议：`compare="tukey"` / `adjust="tukey"`。

## 5. 没有 PLS（低）

第 6 章 `PLSRegression(n_components=2, scale=True)` 和按成分数做的 CV。Stata 也没有内置 PLS，所以只运行不比对。

## 6. 没有普通回归的交叉验证工具（低）

第 5、6 章的验证集、LOOCV、k 折、`ShuffleSplit`。`sp.cross_validate` 是跨引擎比较，`sp.kfold` 只用于贝叶斯模型。本书自己循环（折和划分由 scikit-learn 生成并保存给 Stata），LOOCV 用公式 (5.2) mean((y − ŷ)/(1 − h))²，Stata 逐个留一重估 392 次，结果一致。
建议：`sp.cv_error(result_or_formula, data, folds=...)`，支持 LOOCV（OLS 用帽子矩阵捷径）和给定的折。

## 7. 没有 k-means / 层次聚类（低）

第 12 章聚类部分只运行（scikit-learn / SciPy）。主成分部分 `sp.pca` 与 Stata `pca` 完全一致（载荷、特征值、方差占比）。

## 8. 没有树、随机森林、boosting、SVM（范围外）

第 8、9 章只运行（scikit-learn），Stata 也没有内置对应命令。

---

## 不是 StatsPAI 的问题

1. **scikit-learn 1.9 的 LDA/QDA**（第 4 章）。书印的 `lda.scalings_` = −0.64201904, −0.51352928，`qda.covariance_[0]` = 1.50662277 等，用的是合并协方差分母 n − K、组内协方差分母 n_k − 1；scikit-learn 1.9 改成 n 和 n_k，得到 −0.642663, −0.514045 和 1.503554。Stata `discrim` 与书一致，所以本书用 `islfit.lda/qda` 保留书的估计量。
2. **Caravan 的 KNN**（第 4 章）。1000 个测试样本中 147 个有两个以上等距的最近邻，其中 11 个最近邻的结果不同，"最近邻"取决于实现：K = 1 时 scikit-learn 1.9 预测 64 个购买者、书（旧版 scikit-learn）62 个、Stata `discrim knn` 58 个。不比对。
3. **Caravan 的 logit**（第 4 章）。书用 scikit-learn `C=1e10`（极轻的惩罚）。`sp.logit` 正确警告准完全分离（95 个拟合概率在 1e-6 以内为 0 或 1），MLE 不存在；Stata `logit` 报 "convergence not achieved"。不比对。
4. **书上第 6 章的两个数字是近似值**。岭回归验证集误差（λ = 0.01，未标准化的 X）书上 134214.0：scikit-learn 坐标下降在默认 `tol=1e-4` 停止；`tol=1e-12, max_iter=10**7` 得 134521.25，与 `sp.glmnet`、Stata 闭式解一致。lasso 5 折 CV 最小误差书上 114690.73，StatsPAI 与 Stata 都是 114660.09（所选 λ = 3.14724 与书相同）。
5. **`sp.glmnet` 岭回归的 λ 尺度**（第 6 章）。`sp.glmnet` 按 R glmnet 的约定先把 Gaussian 结果变量除以其标准差（分母 n），文档已写明；所以书中 scikit-learn 的 λ 要乘 sd(y) 才是 `sp.glmnet` 的 λ（lasso 部分不受影响）。换算后 λ = 25.535、0.2437 时系数范数 24.1706、160.4237，与书和 Stata 一致。
6. **Stata `lasso` 的换算**（第 6 章）。Stata 会把预测变量重新标准化（分母 n），并把 `penaltywt()` 归一到和为 p；在已标准化的 X 的子样本（CV 训练折）上，用权重 1/sd 并把 λ 乘以权重均值，才得到 scikit-learn / glmnet 的惩罚 λ∑|b_j|。
7. **书第 13 章打印的是 1 − p**。`(np.abs(Tnull) < np.abs(observedT)).mean()` = 0.9602 是置换 p 值的补；比对的是 p = 0.0398（Stata `permute` 0.0430，用各自的随机数，在 3 个蒙特卡洛标准误内）。
