# StatsPAI 问题汇总：Huntington-Klein《The Effect》第 2 版

- StatsPAI 版本：1.46.6（`.venv`）
- 对照：Stata 18 MP；do 文件见 `books/the-effect/stata/`
- 结果：142 项中 139 项一致，2 项在 1e-2 以内，1 项不同；完整清单见
  `books/the-effect/parity/PARITY.md`

## A. 数值错误

本书未发现 StatsPAI 给出错误数值的情况。下面的 3 处差异都有明确原因。

## B. 与 Stata 定义不同（建议加选项或在文档中写明）

### B1. `sp.ebalance` 二阶矩目标与 Stata `ebalance` 不同

`ebalance leg_black medianhhincom blackpercent leg_democrat, targets(2 2 1)`
（black_politicians 数据）。`sp.ebalance(..., moments=[2,2,1])` 让控制组加权的
E[x²] 与处理组精确相等；Stata 让以 (n−1) 为除数的方差相等。用
`tolerance(1e-10)` 让 Stata 充分收敛后差异仍在：

| 量 | Stata | StatsPAI |
|---|---|---|
| 控制组加权 E[medianhhincom²]（处理组为 12.380675） | 12.383989 | 12.380675 |
| `reg responded leg_black [pw=wt]` 系数 | 0.090934 | 0.090769 |

建议：增加 `variance="stata"` 之类的选项，或在文档里说明与 Stata 的差别。

## C. 缺失功能与易用性

1. **没有 Mantel–Haenszel 敏感性界**（Stata `rmhbounds`）。
   `sp.rosenbaum_bounds` 只有配对的 wilcoxon / sign / t。
2. **CEM 权重不直接给出。** `sp.match(method="cem")` 的 `matched_data["_weight"]`
   是 psmatch2 式权重（控制组权重和等于匹配到的处理组数），要得到 Stata 的
   `cem_weights` 需自己乘 n_c/n_t。访问 `result.weights` 还会报
   "Weights are produced by the synthetic-control family"，提示与场景无关。
   建议增加 `cem_weights` 列。
3. **`sp.ebalance` 的权重**只能从 `model_info["weights_full"]` 取，且处理组 / 控制组
   归一化方式与 Stata 不同（Stata 控制组权重和默认等于处理组人数）。
4. **`teffects ipwra` 没有同名函数**，要用
   `sp.g_computation(by_arm=True, ps_covariates=..., se_method="analytic")`；
   只有 `sp.from_stata` 能查到这个对应关系。建议加别名或在文档中列出。
5. **`sp.ipw` 默认用 bootstrap 标准误**，与 `teffects ipw` 对应的
   `se_method="sandwich"` 需要显式指定。
6. **CEM 文档与常见用法**：Stata `x(#2)` 实际不分组（`cem` 数的是切点数）。
   StatsPAI 文档已写明（`n_bins=k−1`），本书原代码的注释是错的，迁移时容易踩坑。
7. 本书的交叉验证 lasso（`lasso linear ..., sel(cv)`）因折是随机的没有比较；
   `sp.glmnet` 的标准化与 λ 网格与 Stata 不同。

## D. 书中代码与 Stata 侧的问题（与 StatsPAI 无关）

1. 第 21 章 `sensemakr` 的 `AllCovariates` 基准组包含处理变量 `male` 本身：
   含 `male` 时 R²yz.dx = 0.915、调整后估计 −0.382；去掉后为 0.886、−0.373，
   与 `sp.sensemakr` 一致。`sp.sensemakr` 会拒绝把处理变量放进基准组，这一行为是对的。
2. 第 20 章 `rdrobust ..., covs(nonwhite bpl qob)` 中 `bpl` 是字符串变量，
   Stata 报 "no observations"；两边都改用 `encode` 后的数值编码。
3. 第 14 章 `reg ... [iweight=cem_weights]`：权重和因浮点误差略小于 5126，
   Stata 报告 N = 5125。
4. 第 21 章 `rbounds` 用在二元结果上，书中自己说明输出没有意义；未比较。
