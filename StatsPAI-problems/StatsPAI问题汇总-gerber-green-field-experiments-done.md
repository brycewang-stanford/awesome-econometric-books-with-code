# StatsPAI 问题汇总 — Gerber & Green《Field Experiments: Design, Analysis, and Interpretation》（2012）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`，并用主分支源码（`fc0722aeb`）把下面的复现脚本重跑了一遍：
  `sp.regress(weights_as="frequency")` 已在 `[Unreleased]` 里实现（主分支上能跑），所以只把 `sp.ivreg`
  记为问题；其余各条在主分支上照旧。
- 范围：作者在耶鲁 ISPS Dataverse 上的 23 个 R 脚本和 2 个 do 文件（第 2–11、13 章；第 12 章没有代码）。
  脚本在 [`books/gerber-green-field-experiments/`](../books/gerber-green-field-experiments/)，逐例报告见
  [`parity/PARITY.md`](../books/gerber-green-field-experiments/parity/PARITY.md)（91 项：80 ✅ · 1 ⚠️ · 0 ❌ · 10 🎲）。
- 复现数据：`read(...)` 来自 `books/gerber-green-field-experiments/ffe_data.py`（从 Dataverse 下载到
  `~/.cache/ffe-data`）。下面的代码在该目录下运行。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.ri_test` 在 `y` 与 `treat` 是同一列时报 `ValueError: shape mismatch`（随机化检验协变量平衡时正是这种用法） | 崩溃 | 3 |
| A2 | `sp.manski_bounds` 静默删掉结果缺失的行：在有流失（attrition）的数据上给出的是"处理非随机"的宽度为 1 的界，而不是流失的极值界，没有任何提示 | 静默丢行 / 概念不符 | 7 |
| B1 | 公式里的 `C()` 项被挪到最前面：`y ~ z + C(b)` 的系数顺序是 `Intercept, C(b)[T.2], C(b)[T.3], z`，R `lm` 与 Stata `regress` 都按书写顺序 | 约定差异，未说明 | 4 |
| C1 | `sp.ri_test` 只有"大于"方向的单侧 p 值，没有"小于"方向；不能传入预先生成的分配矩阵（R `ri::genperms` 的 `perms`）；不能给不等概率设计传处理概率（R `prob=`），书中的 IPW 统计量只能写成 callable | 缺功能 | 3, 4, 9 |
| C2 | 没有整群随机实验的 Horvitz–Thompson 估计量（R `ri::estate(..., HT=TRUE)`） | 缺功能 | 3 |
| C3 | `sp.ivreg` 不接受频数权重（`weights_as="frequency"` 被拒绝）；作者的 do 文件是 `ivregress 2sls y (d = z) [fweight = wt]` | 缺功能 | 6 |
| C4 | 没有流失的极值界（Horowitz–Manski）和带二次抽样（double sampling）的界；StatsPAI 只有 Lee 截尾界 | 缺功能 | 7 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 7 条逐条处理完毕：5 条已修，1 条部分修复，1 条不是问题；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_expt.py` 和 `tests/test_book_dec08_infer_misc.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ri_test` 在 `y` 与 `treat` 为同一列时取列去重，不再崩溃 |
| A2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.manski_bounds` 遇到缺失的结果或处理时发 `UserWarning`，指出流失情形应改用 `sp.attrition_bounds(method="manski")`，并在 `model_info["n_dropped"]` 记下删掉的行数。数值不变 |
| B1 | 不是问题 | patsy 把分类项排在数值项之前，是 patsy 的约定。按名称取系数（`params["z"]`）不受影响 |
| C1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ri_test` 新增 `alternative=`（含“小于”方向）、`perms=`（预先生成的 n×R 分配矩阵）、`prob=`（处理概率）和 `null_effect=`（常数效应的 sharp null）。随机化分布与 R ri2 差 ≤ 5e-13。默认输出不变 |
| C2 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ri_test` 新增 `stat="ht"`（Horvitz–Thompson）和 `stat="ipw"`。Arceneaux 数据 HT 为 0.0539539，与书一致 |
| C3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.ivreg` / `sp.iv` 接受 `weights_as="frequency"`（Stata `[fw=]`）。与 Stata `ivregress 2sls y x1 (d=z) [fw=wt], small` 一致到 1e-9：b_d .656266373439，经典 SE .248482115117，`robust`、`cluster`、`liml` 也对过。不加权的路径不变 |
| C4 | 部分修复（StatsPAI 495cad4e2，未发布） | 极值界（Horowitz–Manski）主分支已有，即 `sp.attrition_bounds(method="manski")`；本轮新增 `y_lower=` / `y_upper=`，复现书中 −0.21781 / 0.28585。二次抽样的界没有实现，文档已写明，是否做留给负责人决定。负责人决定（2026-12-08）：double-sampling 界不实现，没有可对齐的参考实现 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 崩溃与静默丢行

1. **A1 `sp.ri_test(y=treat)` 崩溃。** 书中 3.6 节用随机化推断检验 Arceneaux（2005）整群实验的协变量平衡：
   统计量是"处理变量对协变量回归的 F 值"，只依赖处理向量，所以 `y` 和 `treat` 自然是同一列：
   ```python
   import statspai as sp
   from ffe_data import read
   kc = read("Arceneaux_AAAPSSsubset_2005")
   sp.ri_test(kc, "treatment", "treatment", stat=lambda y, d: d.mean(),
              cluster="unit", n_perms=100, seed=1)
   # ValueError: shape mismatch: value array of shape (9712,2) could not be broadcast
   #             to indexing result of shape (9712,)
   ```
   原因：`inference/randomization.py:852` 的 `data[[y, treat] + ...]` 在 `y == treat` 时取出两列同名的列，
   之后按名字取 `treat` 得到 9712×2 的数组。绕过办法是给 `y=` 传一个不用的列（脚本里传 `"vote03"`）。
   Stata 没有对应的崩溃：参考 do 文件用 Mata 对 100,000 次整群分配重算 `regress treatment covs` 的 F，
   p 值 StatsPAI .9368、Stata .9355（各自抽样，3 个蒙特卡洛标准误 .0033 之内，🎲）。

2. **A2 `sp.manski_bounds` 静默删掉结果缺失的行。** 第 7 章表 7.6：处理组无流失，对照组第一轮有 25% 左右
   缺失，结果是 0/1。书中的极值界把缺失者的结果分别填成 0 和 1：
   ```python
   # ch07_attrition.py 中 setting 9、种子 123 的一份模拟数据（10,000 人，7,457 人有第一轮结果）
   first = one.assign(y1st=...)            # 缺失者为 NaN
   sp.manski_bounds(first, y="y1st", treat="Tr", y_lower=0, y_upper=1)
   # lower -0.47767, upper 0.52233        —— 只用了 7,457 行，宽度恰为 1
   ```
   书中 `manski2()` 的第一轮极值界是 [−0.21781, 0.28585]，加上二次抽样后是 [0.01933, 0.13302]；
   Stata 按格子 `summarize` 得到相同的数（`ex7_6_one` ✅）。`sp.manski_bounds` 的界针对的是"处理没有随机化、
   结果全都观测到"的情形，这不算错；问题在于它对 `y` 中的缺失值直接 `dropna()`（`bounds/lee_manski.py:972`），
   既不报错也不警告，用户很容易以为得到了流失的 Manski 界。至少应当在有缺失结果时警告或拒绝，
   并在文档里指向流失的界（见 C4）。

## B. 约定差异

1. **B1 `C()` 项排在最前。**
   ```python
   import pandas as pd, statspai as sp
   d = pd.DataFrame({"y": [1., 2, 3, 4, 5, 7], "z": [0, 1, 0, 1, 0, 1.], "b": [1, 1, 2, 2, 3, 3]})
   list(sp.regress("y ~ z + C(b)", d).params.index)
   # ['Intercept', 'C(b)[T.2]', 'C(b)[T.3]', 'z']
   ```
   R `lm(y ~ z + factor(b))` 与 Stata `regress y z i.b` 都是 `z` 在前。数值都对，只是顺序不同；
   按位置对照系数的工具（包括本仓库的 `compare.py`）会对错项。图 4.3 的分区块回归因此在 Stata 里写成
   `regress Y i.blockvar Z Xweak`。

## C. 缺功能

1. **C1 `sp.ri_test` 的几个缺口。** 书中用 R 包 `ri`：
   - 单侧 p 值只有 `p_one_sided`（≥ 观测值）。Arceneaux 例要的是"小于"方向（R `dispdist` 的
     `lesser`），脚本里只能从 `perm_distribution` 自己数：StatsPAI .9509、Stata .9506（🎲）。
   - 不能传入预先生成的分配矩阵（R `genperms(..., maxiter=)` 的 `perms`）：书中每章都先生成分配、
     再在同一批分配上算多个统计量；限制随机化（restricted randomization）也需要它。
   - 不能传入每个单位的处理概率（R `prob=`，`genprobexact`）：区块内处理概率不同时（图 4.3），
     书用 IPW 加权的差值，脚本里只能写成 callable（`ipw_coef`），p 值 .2642 vs Stata .2733（🎲）。
   - 常数效应原假设 τ ≠ 0（R `genouts(Y, Z, ate=τ)`）只能自己把结果改成 `Y − τZ` 再检验。

2. **C2 没有 Horvitz–Thompson 估计量。** 整群随机、群规模不等时，书用
   `estate(Y, Z, prob=probs, HT=TRUE)`：
   (Σ Y·Z / p − Σ Y·(1−Z) / (1−p)) / N，Arceneaux 数据上为 .0539539（脚本里用 NumPy 写，Stata 用 `total`，✅）。
   建议放进 `sp.ri_test` 的内置统计量或单独的估计函数。

3. **C3 `sp.ivreg` 不接受频数权重。**
   ```python
   sp.ivreg("y ~ (d ~ z)", down, weights="wt", weights_as="frequency")
   # MethodIncompatibility: sp.iv reads weights= as analytic weights or as sampling weights;
   # weights_as='frequency' is not implemented
   ```
   表 6.5 的作者 do 文件是 `reg d z [fw=wt]` 和 `ivregress 2sls y (d = z) [fweight = wt]`（32 行代表
   上千个模拟个体）。脚本里把行按 `wt` 重复后再估计，N、自由度和标准误与 Stata 相同（19 ✅）。
   `sp.regress(weights_as="frequency")` 在 `[Unreleased]` 里已实现，`sp.ivreg` 主分支上仍拒绝
   （`regression/iv.py:1635`）。

4. **C4 没有流失的极值界和二次抽样的界。** 第 7 章的主题：Horowitz–Manski 极值界（把缺失结果填成
   结果的上下限）以及对缺失者追访一部分（double sampling）后的界。StatsPAI 有 `sp.lee_bounds`
   （单调流失下的截尾界，与 Stata `leebounds` 一致，`ex7_6_lee` ✅），没有这两种。脚本里用 NumPy 写了作者的
   `manski2()`。

## 不是 StatsPAI 的问题（记录备查）

- **R 图 9.1 的 F 值。** 作者的 R 代码把残差平方和除以 `numiter − 4 − 1` = 99,995（置换次数）而不是
  N − 4 = 196，所以书中的 "F" 是常规 F 的 99,995/196 倍；随机化 p 值不受影响（单调变换）。脚本用常规 F。
- **Arceneaux 例 (c) 部分的 p 值。** 作者代码把 Horvitz–Thompson 估计量放在 `genouts(Y, Z, ate = ate)`
  （常数效应等于差值，是 (b) 部分留下的）生成的分布里比较；代码注释说的是无效应的精确原假设，脚本按注释用 τ = 0。
- **R 的部分匹配。** `kansas$treatmen` 通过部分匹配读到 `treatment` 列。
- **Stata 的 HC3 常数项标准误。** 第 5 章 `regress cntany persngrp, vce(hc3)`：对照组的 `cntany` 全为 0，
  常数项完全拟合，HC3 方差是 −0，Stata 显示缺失值，StatsPAI 给 0；只对照斜率。
- **`ex5_2_itt_d` 的 ⚠️。** 同一回归的常数项理论上为 0，两边都算出 −8e-15，相对差只是舍入噪声。
- **`sp.ivreg(robust="hc3")`。** R `sandwich::vcovHC` 对 IV 的 HC3 在 Stata 里没有对应（`ivregress` 没有 hc3），
  只打印不对照；改为对照 `vce(robust) small`（`robust="hc1"`，✅）。
- **`sp.network_exposure` 的标签。** `as4` 映射的标签是"本人处理在前"：`c10` 是书中的条件 01（受处理、未暴露）。
  `design="complete"` 给出的精确（超几何）暴露概率与 Stata 用 `comb()` 独立算出的完全一致（`ex8_3_exact` ✅）。
- **随机数。** 书中所有模拟都用 R 的随机数生成器；Python 无法复现这些抽样，相关数字要么由 NumPy 抽一次、
  写成文件给两边共用，要么两边各自抽样、在蒙特卡洛误差内比较（🎲）。
