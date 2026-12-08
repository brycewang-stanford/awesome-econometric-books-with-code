# StatsPAI 问题汇总 — Chernozhukov 等《Applied Causal Inference Powered by ML and AI》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，与 StatsPAI 仓库 `pyproject.toml` 版本相同），2026-12-03 逐条复现；对照 Stata 18 MP
  （lassopack `rlasso`、`rdrobust` 11.1.1、`sensemakr`）。
- 范围：书的 Python notebook 中所有能与 Stata 对照的数值（PM1–PM4、CM1–CM2、AC1–AC2、T 模块的 DiD 与 RD）。
  脚本在 [`books/causalml-book/`](../books/causalml-book/)，逐例报告见
  [`parity/PARITY.md`](../books/causalml-book/parity/PARITY.md)。
- 复现数据：`read(...)` 来自 `books/causalml-book/cml_data.py`（书的仓库 `data/` 目录，固定提交 `bdf652a`）。
- 已对照 StatsPAI `CHANGELOG.md` 的 [Unreleased]：其中没有与下列问题相关的修复。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.regress(..., coef_only=True)` 在秩亏设计上多删了一个并不多余的列，R² 静默变差 | 静默错误 | ch01 |
| A2 | `sp.regress` 在某些秩亏设计上报 `TypeError: unhashable type: 'dict'` | 报错 | ch01, ch04 |
| B1 | `sp.rdrobust` 的 MSE 最优带宽与 Stata `rdrobust` 11.1.1 差 0.01–0.2%，估计与稳健标准误随之差到 0.4% | 数值差异 | ch13 |
| B2 | `sp.rlasso(control={"iteration": "lassopack"})` 偶尔比 Stata `rlasso` 多选一个变量 | 数值差异 | ch02 |
| C1 | `sp.dml(fold_indices=...)` 给了 3 折标签仍要求 `n_folds=3`，否则报错 | API 易错 | ch10 |
| C2 | `sp.regress` 在 p = n 时直接拒绝，只有 `coef_only=True` 能拟合 | API 易错 | ch01 |
| C3 | `residuals`、`vcov` 在不同结果对象上一会儿是方法一会儿是属性 | API 不一致 | ch01 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 7 条逐条处理完毕：4 条已修，1 条不改（2026-12-08 决定），1 条此前已修，1 条无需改动；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ols.py`、`tests/test_book_dec05_systems.py` 和 `tests/test_book_dec05_causal.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.regress` 按公式顺序找出全部线性相依列并剔除，980 列设计保留 780 列，R² 0.448853973608091，秩和 R² 与 Stata `regress` 逐位一致。200 个被剔除列里有 14 个选的是同一相依集的另一成员，拟合值相同 |
| A2 | 已修 | 秩亏且有非有限标准误时不再抛 `TypeError`，仍会发 `ConvergenceWarning` |
| B1 | 此前已修 | `sp.rdrobust(rdrobust_version="11.1.1")` 给出 Stata `rdrobust` 11.1.1 的带宽 0.37143837 和估计值。默认仍锚定 4.0.0 版本，这是既定决定 |
| B2 | 已修 | ⚠️ 选择结果会变。`sp.rlasso` 在 lassopack 迭代下新增 `control["tolzero"]`（默认 1e-4），fold 1 选出 22 个变量，与 Stata `rlasso, robust` 完全相同。传 `control={"tolzero": None}` 可回到旧结果 |
| C1 | 已修 | `sp.dml(fold_indices=...)` 在 `n_folds` 保持默认时从标签读出折数，3 折标签直接可用；显式给了冲突的值仍报错 |
| C2 | 无需改动 | 有意的设计：p = n 时没有残差方差，报错信息已指向 `coef_only=True` |
| C3 | 不改（2026-12-08 决定） | 统一各结果对象上 `residuals` / `vcov` 的取法要走弃用流程，需要负责人决定，本轮没有分派。`sp.regress` 结果的方法被当数据用时，现在会报清楚的 `TypeError`。负责人决定（2026-12-08）：不统一，现有取法保留，误用时的报错已经清楚 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 静默错误与报错

1. **A1 `coef_only=True` 在秩亏设计上多删一列，拟合变差而不报错。**
   书 PM1 的"超灵活"工资模型：5150 行、980 列（全部两两交互），秩 780。
   Stata：`regress lwage z*`（自动删去 200 个共线列）。
   ```python
   # books/causalml-book/ch01_linear_regression.py，第 1.3 节构造的 df 与 extra 公式
   fit = sp.regress(extra, data=df, coef_only=True)
   fit.params.notna().sum()   # 783 个非零/非缺失系数
   # R2 = 0.44725；Stata 与 numpy 最小二乘（秩 780）都是 0.44885
   ```
   保留了 783 列却比秩 780 的最小二乘拟合得差，说明删除时把一个并不多余的列删了，同时又留下了几个其实共线的列
   （`model_info["omitted"]` 里有 "exp1:exp2 collinear with exp3" 一类条目）。
   推测：共线检测按列顺序逐个做 QR/相关判断，阈值与 Stata `_rmcoll` 不同，在高度共线的多项式交互上误判。
   影响：R²、调整 R² 与 MSE 都偏差；该例在 PARITY 中记为 ⚠️。

2. **A2 秩亏设计上 `sp.regress` 报 `TypeError: unhashable type: 'dict'`。**
   ```python
   # books/causalml-book/ch04_dml.py 第 4.3 节的 usedata（枪支数据，3900 行）
   sp.regress("logghomr ~ " + " + ".join(Xbase), data=usedata, robust="hc3")
   # core/results.py, _flag_nonfinite_se:
   #   omitted = set((self.model_info or {}).get("omitted", ()) or ())
   # TypeError: unhashable type: 'dict'
   ```
   PM1 的 980 列设计不加 `coef_only` 时也是同一个错误。简单的共线（复制列、常数列、两列线性组合）不会触发，
   要有标准误为非有限值才会走到 `_flag_nonfinite_se`。
   推测：`model_info["omitted"]` 已改成 `[{"variable": ..., "reason": ...}]` 的字典列表，而
   `_flag_nonfinite_se` 仍按字符串集合处理。修法：`{o["variable"] if isinstance(o, dict) else o for o in ...}`。
   绕开办法：脚本里用 `cmfit.ls_rankdef`（numpy pinv + HC3），得到 `logfssl` 0.310276（0.072832）；
   Stata `regress logghomr logfssl ..., vce(hc3)` 给出 0.310769（0.072762），⚠️。这一差距来自设计近乎共线时
   两边丢弃的列不同，不是 StatsPAI 的问题；StatsPAI 的问题只是报错本身。

## B. 与 Stata 的数值差异

1. **B1 `sp.rdrobust` 带宽与 Stata `rdrobust` 不同。**
   Progresa 数据，`masspoints="off"`，`rho=1`，三角核，`bwselect="mserd"`。
   Stata：`rdrobust conspcfood_t1 pov_index, c(0) rho(1) masspoints(off)`。
   ```python
   df = read("progresa.csv").dropna()   # 1944 行
   r = sp.rdrobust(df, y="conspcfood_t1", x="index", c=0, rho=1, masspoints="off")
   r.model_info["bandwidth_h"]                    # 0.3716484   Stata e(h_l) 0.3714384
   r.model_info["conventional"]["estimate"]       # -22.161807  Stata e(tau_cl) -22.151424
   r.model_info["robust"]["se"]                   # 27.456711   Stata e(se_tau_rb) 27.386926
   ```
   8 个结果（4 个结果变量 × 有无协变量）带宽都差 0.01%–0.2%，没有一个完全一致。
   推测：MSE 最优带宽的某一步（预备带宽 `c_bw` 的尺度、正则项 `scaleregul`，或 `bwrestrict` 的截断）与
   Stata 11.x 版的实现不同。给定同一个 h 时估计应当一致，可先用 `h=` 固定带宽核对。

2. **B2 lassopack 方案的 `sp.rlasso` 偶尔多选一个变量。**
   PM2 工资预测，246 列的灵活设计，5 折交叉验证的第 1 折训练样本（折标签由 `kfold_ids(n, 5, 123)` 给出）。
   Stata：`rlasso y f* if fold != 1, robust` 选 22 个变量；
   `sp.rlasso(X, y, post=True, control={"iteration": "lassopack"})` 选 23 个（多了 `f4`），
   该折测试 R² 0.25723 对 0.25527。其余 4 折与 Stata 相同到 1e-6。
   PM2 异质性效应一节（12 次各 990 列的 rlasso）也有 ≤0.5% 的差异。
   推测：惩罚载荷迭代的收敛判据或迭代次数与 lassopack 略有不同，在边界变量上翻转。
   正面结果：默认的 `iteration="hdm"` 与 R `hdm::rlasso` 逐位一致（增长数据 −0.0446926781 对 −0.0446926781）；
   其余几十次 lassopack 方案的拟合都与 Stata 一致到 1e-6。

## C. API 易错与不一致

1. **C1 `sp.dml` 的 `fold_indices` 与 `n_folds` 要同时给。**
   ```python
   sp.dml(df, y="y", treat="d", covariates=X, model="pliv", instrument="z",
          ml_g=..., ml_m=..., ml_r=..., fold_indices=labels_1_to_3)
   # MethodIncompatibility: fold_indices define 3 folds, but n_folds=5
   ```
   既然折标签已经确定了折数，`n_folds` 应当从 `fold_indices` 推出，或者只在两者都显式给出且不一致时才报错。

2. **C2 p = n 时 `sp.regress` 报 `DataInsufficient`。** PM1 过拟合一例（n = p = 1000，R² = 1）。
   Stata 的 `regress` 照常给出系数与 R² = 1。绕开：`coef_only=True`。

3. **C3 `residuals` 与 `vcov`。** `sp.regress` 的结果上 `residuals()`、`vcov()` 是方法，`sp.rlasso` 的结果上
   `residuals` 是属性；写通用代码时容易出错。

## 不是 StatsPAI 的问题

- **PM2 灵活设计的交叉验证 OLS（❌）**：246 列的设计近乎奇异，第 3、4 折训练样本的秩只有 245，样本外预测本身不可识别；
  scikit-learn 取最小范数解，Stata 删列，两者不同是预期之内的。
- **CM1 Penn 实验的秩亏设计（⚠️）**：119 列、242 列的交互设计接近共线，numpy 的秩容差与 Stata `regress` 删去的列不同，
  标准误与估计差 1e-4–2e-3。书中 statsmodels `pinv`（rcond 1e-15）在交互模型上给出 −1.1·10⁷，是书的代码问题。
- **401(k) 的无惩罚 logit**：在 25 列多项式设计上数值退化（系数上千，Stata `logit` 不收敛），脚本改用 10 个原始协变量。
- **自定义估计器的 mixin 顺序**：`class X(BaseEstimator, ClassifierMixin)` 在 scikit-learn ≥ 1.6 下 `is_classifier` 为假，
  `sp.dml` 因而用 `predict`（硬标签）而不是 `predict_proba`。这是 scikit-learn 的约定（mixin 要放在前面），
  不过 `sp.dml` 可以在 `ml_m` 有 `predict_proba` 且处理变量为 0/1 时给出提示。
- **书的代码**：AC1 的 `dml()` 在聚类时回归的是全局变量 `resY` 而不是交叉拟合残差；PM1 工资差距表格的子样本行用了全样本的
  lasso 估计；PM2 的模拟用 `random.seed` 设种子，对 NumPy 不起作用。

## 一致的部分（供参考）

- `sp.sensemakr` 与 Stata `sensemakr` 在 Darfur 一例上逐项一致（估计、标准误、偏 R²、RV、RV_α，以及 kd = 1, 2, 3 的界）。
- `sp.dml` 的 PLR、IRM、PLIV 在给定折标签与学习器时与书中公式逐位相同，与 Stata 手算一致。
- `sp.regress` 的聚类、HC0/HC1/HC3 标准误，`sp.iv` 的 2SLS，`sp.rdrobust` 之外的全部对照都在 1e-6 以内。
