# StatsPAI 问题汇总：Huntington-Klein《The Effect》第 2 版

- StatsPAI 版本：发现于 1.46.6；2026-11-29 在 **1.47.0** 上逐条复测（`.venv`）
- 对照：Stata 18 MP；do 文件见 `books/the-effect/stata/`
- 结果：142 项中 139 项一致，2 项在 1e-2 以内，1 项不同；完整清单见
  `books/the-effect/parity/PARITY.md`

## 1.47.0 复测结果

仍存在 3、已修 0、部分修复 0、撤销 5、未复测 0。撤销的 5 条在 1.46.6 上就不成立。D 节与 StatsPAI 无关，未复测。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| C1 | 没有 Mantel–Haenszel 敏感性界 | 仍存在 | `rosenbaum_bounds(method="mh")` 报 `method must be 'wilcoxon', 'sign' or 't'`；`from_stata("rmhbounds")` 不支持 |
| C2 | `sp.match(method="cem")` 不给 Stata 式 CEM 权重 | 仍存在 | 无 `cem_weights` 列；`.weights` 仍报 synthetic-control 提示；`sp.stata("cem ...")` 能给出 |
| C5 | `sp.ipw` 默认 bootstrap 标准误（默认值选择） | 仍存在 | 默认 0.132926（`seed=1`），`sandwich` 0.12594829（= Stata） |
| B1 | `sp.ebalance` 二阶矩目标与 Stata 不同 | 撤销 | `dof_adjust=True` 与 Stata 一致：系数 0.09093399 |
| C3 | `sp.ebalance` 权重难取、归一化不同 | 撤销 | `weights_full` 处理组为 1、控制组和为 364，即 Stata 的归一化 |
| C4 | `teffects ipwra` 的对应关系只有 `from_stata` 能查到 | 撤销 | 文档字符串、`search_functions`、`sp.stata` 都能找到 |
| C6 | Stata `x(#2)` 不分组，迁移易踩坑 | 撤销 | 不是 StatsPAI 的问题，文档已写明 |
| C7 | `sp.glmnet` 的标准化与 λ 网格与 Stata 不同 | 撤销 | 网格相同；同一 λ 下系数差 < 5e-7 |

## 处理结果（StatsPAI main，2026-12-02）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| C2 | 已修 | `sp.match(method="cem")` 的 `matched_data` 新增 `cem_weights` 列（处理组 1，控制组权重和等于匹配到的控制组数），与 `sp.stata("cem ...")` 给出的列逐行相同。`result.weights` 返回匹配权重，不再报 synthetic-control 的提示 |
| C5 | 不改默认，补文档 | 改默认值会让现有代码的标准误静默变化。迁移表和 docstring 写明 `teffects ipw` 对应 `se_method="sandwich"` |
| C1 | 已修 | 新增 `sp.mhbounds`（二元结果的 Mantel–Haenszel 敏感性界），6 种选项组合与 Stata `rmhbounds` 差约 1e-14。书中 ccdrug 例子 Γ = 1 时 Q = 4.421408941242730，Stata 4.42140894112802。Γ > 1 时 Stata 溢出成缺失，我们给出有限值 |
| B1、C3、C4、C6、C7 | 无需处理 | 已撤销 |

## A. 数值错误

本书未发现 StatsPAI 给出错误数值的情况。下面的 3 处差异都有明确原因。

1.47.0 实测：其中 2 处 ⚠️（熵平衡）是因为复现脚本没有传 `dof_adjust=True`、Stata 参照用了默认容差，不是 StatsPAI 缺功能，见 B1。

## B. 与 Stata 定义不同（建议加选项或在文档中写明）

### B1. `sp.ebalance` 二阶矩目标与 Stata `ebalance` 不同 〔1.47.0：撤销〕

`ebalance leg_black medianhhincom blackpercent leg_democrat, targets(2 2 1)`
（black_politicians 数据）。`sp.ebalance(..., moments=[2,2,1])` 让控制组加权的
E[x²] 与处理组精确相等；Stata 让以 (n−1) 为除数的方差相等。用
`tolerance(1e-10)` 让 Stata 充分收敛后差异仍在：

| 量 | Stata | StatsPAI |
|---|---|---|
| 控制组加权 E[medianhhincom²]（处理组为 12.380675） | 12.383989 | 12.380675 |
| `reg responded leg_black [pw=wt]` 系数 | 0.090934 | 0.090769 |

建议：增加 `variance="stata"` 之类的选项，或在文档里说明与 Stata 的差别。

1.47.0 实测：**原结论有误，选项和文档都已经有**（1.46.6 就有）。
`sp.ebalance(d, "responded", "leg_black", X, moments=[2, 2, 1], dof_adjust=True)` 得控制组
E[medianhhincom²] = 12.383989、回归系数 0.09093399（标准误 0.0513454），与
`ebalance ..., tolerance(1e-10)` 一致；文档字符串说明了它与默认值的区别。
`sp.stata("ebalance ..., targets(2 2 1) g(wt)")` 自动用这一口径。默认 `False` 时仍是 0.09076926。
（复现脚本若改用 `dof_adjust=True`，do 文件也要加 `tolerance(1e-10)`：Stata 默认容差下的系数是 0.0907039。）

## C. 缺失功能与易用性

1. **C1 〔1.47.0：仍存在〕 没有 Mantel–Haenszel 敏感性界**（Stata `rmhbounds`）。
   `sp.rosenbaum_bounds` 只有配对的 wilcoxon / sign / t。
   1.47.0 实测：未变，`sp` 里没有 MH 界的函数。
2. **C2 〔1.47.0：仍存在〕 CEM 权重不直接给出。** `sp.match(method="cem")` 的 `matched_data["_weight"]`
   是 psmatch2 式权重（控制组权重和等于匹配到的处理组数），要得到 Stata 的
   `cem_weights` 需自己乘 n_c/n_t。访问 `result.weights` 还会报
   "Weights are produced by the synthetic-control family"，提示与场景无关。
   建议增加 `cem_weights` 列。
   1.47.0 实测：`sp.match` 的结果未变（`.weights` 报 "result has no donor weights ... synthetic-control family"）。
   但不必自己换算：`sp.stata("cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)", data=d, return_data=True)`
   返回的数据带 `cem_strata`、`cem_matched`、`cem_weights`（控制组权重和 4787，与 Stata 一致），
   接 `reg ... [iweight=cem_weights]` 得 0.05229971（0.02633553），与 Stata 一致。1.46.6 就可用。
3. **C3 〔1.47.0：撤销〕 `sp.ebalance` 的权重**只能从 `model_info["weights_full"]` 取，且处理组 / 控制组
   归一化方式与 Stata 不同（Stata 控制组权重和默认等于处理组人数）。
   1.47.0 实测：原结论有误。`model_info["weights_full"]` 处理组权重全为 1、控制组和为 364（处理组人数），
   就是 Stata 的归一化；另有 `result.weights`（只含控制组、和为 1，索引不对应原数据行），
   `sp.stata("ebalance ... g(wt)")` 也能直接生成 `wt` 列。1.46.6 相同。
4. **C4 〔1.47.0：撤销〕 `teffects ipwra` 没有同名函数**，要用
   `sp.g_computation(by_arm=True, ps_covariates=..., se_method="analytic")`；
   只有 `sp.from_stata` 能查到这个对应关系。建议加别名或在文档中列出。
   1.47.0 实测：确实没有同名别名，但对应关系不只 `from_stata` 能查到：`sp.g_computation` 的文档字符串写明
   `teffects ipwra`，`sp.search_functions("ipwra")` 返回它，`sp.teffects` 的报错信息也指向它，
   `sp.stata("teffects ipwra ...")` 直接得 0.08362958（0.09668783），与 Stata 一致。1.46.6 相同。
5. **C5 〔1.47.0：仍存在〕 `sp.ipw` 默认用 bootstrap 标准误**，与 `teffects ipw` 对应的
   `se_method="sandwich"` 需要显式指定。
   1.47.0 实测：默认未变；`sp.stata("teffects ipw ...")` 会自动用 `sandwich`（0.12594829）。
6. **C6 〔1.47.0：撤销〕 CEM 文档与常见用法**：Stata `x(#2)` 实际不分组（`cem` 数的是切点数）。
   StatsPAI 文档已写明（`n_bins=k−1`），本书原代码的注释是错的，迁移时容易踩坑。
   1.47.0 实测：属于原书代码和 Stata 语法的问题，不是 StatsPAI 的问题；`sp.stata("cem ...")` 按切点数处理 `x(#k)`。
7. **C7 〔1.47.0：撤销〕** 本书的交叉验证 lasso（`lasso linear ..., sel(cv)`）因折是随机的没有比较；
   `sp.glmnet` 的标准化与 λ 网格与 Stata 不同。
   1.47.0 实测：后半句有误（1.46.6 结果相同）。本书数据上 `sp.glmnet` 与 Stata `lasso linear` 的默认网格相同
   （最大值 0.25415384，第二个 0.2315755，都是 65 个）；在 Stata 选中的 λ = 0.00105016682705 上
   `sp.glmnet(..., cv=False, lambda_=)` 的系数与 Stata 惩罚系数相差不超过 5e-7。未标准化的数据在 λ = 0.05 上
   也一致。剩下的差别是交叉验证的折是随机的（选中的 λ 不同：0.00079 对 0.00105），
   以及 Stata 可能按自己的停止规则提前结束网格。

## D. 书中代码与 Stata 侧的问题（与 StatsPAI 无关）

1. 第 21 章 `sensemakr` 的 `AllCovariates` 基准组包含处理变量 `male` 本身：
   含 `male` 时 R²yz.dx = 0.915、调整后估计 −0.382；去掉后为 0.886、−0.373，
   与 `sp.sensemakr` 一致。`sp.sensemakr` 会拒绝把处理变量放进基准组，这一行为是对的。
2. 第 20 章 `rdrobust ..., covs(nonwhite bpl qob)` 中 `bpl` 是字符串变量，
   Stata 报 "no observations"；两边都改用 `encode` 后的数值编码。
3. 第 14 章 `reg ... [iweight=cem_weights]`：权重和因浮点误差略小于 5126，
   Stata 报告 N = 5125。
4. 第 21 章 `rbounds` 用在二元结果上，书中自己说明输出没有意义；未比较。
