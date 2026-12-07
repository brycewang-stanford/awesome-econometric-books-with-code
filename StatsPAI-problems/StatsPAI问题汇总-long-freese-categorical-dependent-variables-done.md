# StatsPAI 问题汇总 — Long & Freese《Regression Models for Categorical Dependent Variables Using Stata》第 3 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-03 逐条复现；对照 Stata 18 MP（SPost13、`gologit2` 3.2.8）。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下面各条都没有出现在里面。那里只有一条相关改动：
  `sp.poisson` / `sp.nbreg` 的常数改名为 `Intercept`，脚本已兼容两种名字。
- 范围：作者 do 文件（`spost13_do`）第 2–9 章和 `tutorial.do`。脚本在
  [`books/long-freese-categorical-dependent-variables/`](../books/long-freese-categorical-dependent-variables/)，
  逐例报告见 [`parity/PARITY.md`](../books/long-freese-categorical-dependent-variables/parity/PARITY.md)
  （388 ✅ · 7 ⚠️ · 10 ❌）。
- 复现数据：`lf_data.load(...)` 来自 `books/long-freese-categorical-dependent-variables/lf_data.py`，
  从 SPost 网站 2019 年的 Wayback 快照下载 `spex_data`。下文的 `gss` 指 `gssclass4`，并补了这些虚拟变量：
  ```python
  import numpy as np, pandas as pd, statspai as sp, lf_data
  gss = lf_data.load("gssclass4")
  for v in ("year", "educ"):
      for k in (2, 3): gss[f"{v}{k}"] = (gss[v] == k).astype(float)
  gss["agesq"] = gss["age"] ** 2
  X = ["female", "white", "year2", "year3", "educ2", "educ3", "age", "agesq", "income"]
  olm = sp.ologit("class ~ " + " + ".join(X), data=gss)
  ```

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `ologit` 结果的 `brant_test` 不是 Brant 检验：忽略了二元 logit 估计之间的协方差（收入 647.8，Stata 125.6） | 算错的数值 | 7 |
| A2 | `sp.mprobit` 在五个备选项、误差独立同方差时仍用 500 点 Halton 模拟似然，系数偏差最大 1.1e-2，报告的对数似然 −1961.45（精确值 −1962.10） | 算错的数值 | 8 |
| A3 | `sp.gologit` 的标准误在尺度差的回归元（`agesq` 约 10³）下不准（相对差最大 2.7e-3），把 `agesq` 除以 100 后与 Stata 一致 | 算错的数值 | 7 |
| A4 | `ologit` 之后 `sp.margins` 的标准误偏差最大 6e-4（相对）；点估计一致 | 算错的数值 | 7 |
| B1 | `ologit` 之后的 `sp.margins_at` 遇到 `I()` 或 `C()` 项就报 `MethodIncompatibility`：重建设计矩阵时多出一列 `Intercept` | 报错 | 4, 7 |
| B2 | `sp.zip_model` / `sp.zinb` / `sp.hurdle` 不存协方差矩阵（`vcov()` 报错），`predict()` 也报错（把参数名当成数据列） | 报错 | 9 |
| B3 | `sp.nbreg` 的 `vcov()` 不含 ln α，无法得到 Stata 的 β 与 ln α 协方差；`Pr(y=0)` 的 delta 标准误差 2% | 缺功能 | 9 |
| B4 | `sp.svydesign` 拒绝零抽样权重（Stata / R `survey` 都接受） | 报错 | 3 |
| B5 | `sp.ologit` 拒绝两类别结果（`J >= 3 required`），Stata 的 `ologit` 可以拟合并复现 logit | 报错 | 7 |
| B6 | `sp.avg_comparisons` 拒绝 `np.float32` 的变化量 | 报错 | 4 |
| B7 | `ologit` / `oprobit` 结果的 `sample_index` 是 `None` | 不便 | 4, 7 |
| C1 | `sp.predictions` / `sp.avg_predictions` / `sp.avg_comparisons` 在 `ologit`、`mlogit` 之后不可用；计数模型没有 `predict(pr(k))` 式的边际 | 缺功能 | 4, 7, 8, 9 |
| C2 | 没有 ~~`lrtest`~~（撤销：`sp.lrtest(restricted, full)` 在 1.47.0 已有）、`tnbreg`、`slogit`、`rologit`、`asclogit`（要手动构造 `clogit`）、`mlogit` 约束（`mlogtest, lrcombine`）、IIA 检验（`hausman` / `smhsiao`）、SPost 的 `fitstat` / `listcoef` / `mchange` | 缺功能 | 3–9 |

## 处理结果（StatsPAI main，2026-12-05）

本报告的 13 条逐条处理完毕：11 条已修，1 条部分修复，1 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_postest.py`、`tests/test_book_dec05_formula.py`、`tests/test_book_dec05_count.py` 和 `tests/test_book_dec05_multilevel.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ologit 的 Brant 检验按 Stata spost13 `brant` 重写，计入二元 logit 估计之间的协方差。income 125.589、white 6.5225、总体 chi2(18) 243.386，与 Stata 一致。只在 ologit 且三类及以上时运行 |
| A2 | 已修 | `sp.mprobit` 在误差独立、五个及以上备选项时改用 64 点 Gauss-Hermite 求积，不再模拟。对数似然 −1962.0988292，与 Stata 一致 |
| A3 | 此前已修 | `sp.gologit` 的标准误已不受回归元尺度影响，原始 `agesq` 与除以 100 后结果相同 |
| A4 | 已修 | `sp.margins` 在 ologit 之后的数值导数步长按回归元尺度调整。gss 数据的 SE 4.53900e-05、7.14209e-05 等，与 Stata `mchange` 一致 |
| B1 | 已修 | 重建设计矩阵时去掉模型本身没有的 `Intercept` 列，ologit 之后的 `sp.margins_at` 可用于含 `I()` / `C()` 的公式。margin 0.349047444806712，与 Stata 一致到 1e-6 |
| B2 | 已修 | `sp.zip_model` / `sp.zinb` / `sp.hurdle` 存下带标签的完整协方差，`vcov()` 可用；`predict()` 按拟合时的因子水平重建各方程的设计。zinb 的 `/lnalpha` 方差与 `predict n`、`pr(0)` 与 Stata 一致到 1e-8 |
| B3 | 已修 | `sp.nbreg` 的 `data_info["var_cov_full"]` 是含 `ln_alpha` 的联合协方差，e(V)[4,4] 0.03354129091 与 Stata 一致。`vcov()` 仍只返回系数块 |
| B4 | 已修 | `sp.svydesign` 接受零权重（负权重拒绝），零权重行的 PSU 和层保留在设计里。svy mean、total、regress、logit 与 Stata 一致 |
| B5 | 已修 | `sp.ologit` / `sp.oprobit` / `sp.mlogit` 可以拟合两类别结果，与 logit / probit 一致到 1e-8（`/cut1 = -_cons`） |
| B6 | 已修 | `sp.avg_comparisons` 接受 `np.float32` 等数值类型，`{"z": np.float32(5)}` 给出 0.0850795718949，与 R 一致 |
| B7 | 已修 | ologit、oprobit、mlogit 的结果记录 `sample_index` |
| C1 | 已修 | `sp.predictions` / `avg_predictions` / `comparisons` / `avg_comparisons` 现在接到受限因变量的引擎（ologit、mlogit、tobit、计数模型），用 `type='pr(0)'` 这类写法指定预测量；`sp.margins` / `margins_at` 接到计数模型的引擎。与 Stata 18 一致，ologit `margins, predict(outcome(2))` .28007516614355（SE .0224268），mlogit outcome 3 .28500001，poisson `pr(0)` .37752646（SE .0177512），nbreg `pr(0)` .46131296 |
| C2 | 部分修复 | 新增 `sp.tnbreg`（系数、SE 和 lnalpha 与 Stata 一致到 1e-6，chibar2 16.277612）和 `sp.fitstat`（logit、ologit、mlogit、poisson、nbreg 五个模型的全部 r() 量与 SPost `fitstat` 一致到 1e-7）。Hausman–McFadden IIA 检验原来就有（`mlogit(...).iia_test`）。Small–Hsiao 不做，它依赖随机切分样本，无法与 Stata 逐数对齐。`slogit`、`rologit`、`asclogit`、mlogit 约束（`lrcombine`）、`listcoef`、`mchange` 工作量超出本轮，还没有 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `brant_test` 不是 Brant 检验。** Stata：`ologit class i.female i.white i.year i.educ c.age##c.age income`
   后 `brant, detail`，总检验 χ²(18) = 243.39，收入 125.59，白人 6.52。
   ```python
   bt = olm.brant_test
   bt["income"]["chi2"], bt["white"]["chi2"], bt["_omnibus"]["chi2"]
   # 647.78, 8.45, 707.43          Stata: 125.59, 6.52, 243.39
   ```
   原因（`regression/multinomial.py` 约 985–1020 行）：对每个变量，代码把三个二元 logit 的斜率与它们的
   **未加权均值**比较，按各自的方差标准化后求和，`_omnibus` 再把各变量的统计量相加。这样做忽略了
   (1) 三个二元 logit 在同一批观测上估计、彼此相关（Brant 1990 的 `Var(β̂_j, β̂_l) = (X'W_jX)⁻¹ X'W_jl X (X'W_lX)⁻¹`，
   其中 `W_jl = diag(π_l(1−π_j))`，j ≤ l）；(2) 总检验应是对所有斜率差的联合 Wald 检验，不是各变量之和。
   按 Brant 的公式用三个 `sp.logit` 手算可完全复现 Stata（脚本 `ch07_ordinal.py` 的 `brant_by_hand`）。
   只去掉交叉块仍得 219.6，所以两处都要改。建议按上式构造堆叠协方差，用差分矩阵 `D` 做联合 Wald 检验。

2. **A2 `sp.mprobit` 独立误差时仍用模拟似然。** Stata：`mprobit party age income i.black i.female i.educ, base(1)`，
   log likelihood = −1962.0988。
   ```python
   d = lf_data.load("partyid4"); d["party"] = d.party.astype(int)
   for k in (2, 3): d[f"educ{k}"] = (d.educ == k).astype(float)
   Xp = ["age", "income", "black", "female", "educ2", "educ3"]
   L = d.dropna(subset=Xp + ["party"])[["caseid", "party"] + Xp].merge(pd.DataFrame({"alt": [1, 2, 3, 4, 5]}), how="cross")
   L["choice"] = (L.party == L.alt).astype(float)
   m = sp.mprobit(L, y="choice", case_vars=Xp, chid="caseid", alt="alt", base=1,
                  correlation="independent", stddev="homoskedastic")
   m.model_info["log_likelihood"]      # -1961.452（n_points=2000 时 -1960.79）
   ```
   在误差独立的情形下，每个概率都是一维积分 `Pr(j) = ∫ φ(z) Π_{k≠j} Φ(z + v_j − v_k) dz`。
   用 80 点 Gauss–Hermite 精确计算：Stata 的估计值处为 −1962.0988，StatsPAI 的估计值处为 −1962.1004。
   所以 Stata 的解才是最大值，StatsPAI 报告的似然是模拟值，而且增加 Halton 点数后反而离得更远。
   系数相对差最大 1.1e-2。建议 `correlation="independent"` 时一律用一维求积（与备选项个数无关）。
   有三个备选项时（`asmprobit` 例子，32 点求积），StatsPAI 比 Stata 的 150 点模拟更准，没有问题。

3. **A3 `sp.gologit` 的标准误受回归元尺度影响。** Stata：`gologit2 class female white year1996 year2012 educ_hs educ_col age agesq income`，
   第一方程 `age` 的 SE = .0171983，`_cons` .4355907。
   ```python
   g = gss.rename(columns={"year2": "year1996", "year3": "year2012", "educ2": "educ_hs", "educ3": "educ_col"})
   XG = ["female", "white", "year1996", "year2012", "educ_hs", "educ_col", "age", "agesq", "income"]
   sp.gologit(g, y="class", x=XG).std_errors.iloc[[6, 9]]       # 0.017161, 0.435064（系数一致到 1e-7）
   g["agesq100"] = g.agesq / 100
   sp.gologit(g, y="class", x=XG[:7] + ["agesq100", "income"]).std_errors.iloc[[6, 9]]   # 0.0171983, 0.4355908 = Stata
   ```
   推测是有限差分 Hessian 的步长没有按参数尺度调整（agesq 的系数约 7e-4）。建议改用解析 Hessian，
   或使用相对步长。

4. **A4 `ologit` 之后 `sp.margins` 的标准误略偏。** Stata：`mchange income, amount(marginal)`，
   四个结果的 SE 为 4.5390e-05, 7.1421e-05, 8.6097e-05, 2.2854e-05。
   ```python
   [sp.margins(olm, gss, variables=["income"], category=c)["se"].iloc[0] for c in (1, 2, 3, 4)]
   # 4.5375e-05, 7.1466e-05, 8.6125e-05, 2.2859e-05（dy/dx 一致到 1e-7）
   ```
   用同一个 `olm.vcov()` 和解析导数做 delta 法（脚本 `lffit.Ordinal`）可得到 Stata 的值，所以问题出在
   `margins` 的梯度上（可能是数值梯度步长，或者没有对切点求导）。

## B. 报错与静默行为

1. **B1 `ologit` 之后 `sp.margins_at` 遇到 `I()` / `C()` 就报错。**
   ```python
   m = sp.ologit("class ~ female + white + age + I(age ** 2) + income", data=gss)
   sp.margins_at(m, gss, at={"female": [0, 1]})
   # MethodIncompatibility: rebuilding the formula ... gives design columns ['Intercept', ...]
   ```
   `C(educ)` 同样报错。有序模型没有截距（由切点代替），重建公式时应去掉 `Intercept`。
   绕开的办法是改用数值虚拟变量，但这样 `c.age##c.age` 的联动就丢了。

2. **B2 `sp.zip_model` / `sp.zinb` / `sp.hurdle` 没有 `vcov()`，`predict()` 报错。**
   ```python
   art = lf_data.load("couart4"); X = ["female", "married", "kid5", "phd", "mentor"]
   z = sp.zinb("art ~ " + " + ".join(X), data=art, inflate=X)
   z.vcov()            # MethodIncompatibility: stores no covariance matrix consistent with its 13 standard errors
   z.predict(data=art) # Prediction data missing column(s): ['inflate_const', 'inflate_female', ...]
   ```
   因此无法对预测概率做 delta 法（第 9 章零膨胀模型的预测只比较了点估计），也无法用 `predict` 得到均值。
   建议保存完整的 OIM 协方差，并让 `predict` 按两个方程的公式重建设计。

3. **B3 `sp.nbreg` 的协方差不含 ln α。** `vcov()` 只有 6×6 的系数块，`model_info` 里有 `se_lnalpha`，
   没有 β 与 ln α 的协方差。Stata 的 `margins, predict(pr(0))` 用的是完整协方差，所以 `Pr(y=0)` 的标准误
   相差最多 2%（例 `sec9_4_nb_pr0_mentor`）。建议 `vcov()` 返回包含 ln α 的完整矩阵。

4. **B4 `sp.svydesign` 拒绝零权重。** Stata：`svyset ... [pw=kwgtr]` 后 `svy: logit`，零权重行留在
   `e(sample)` 里（e(N) = 18,375）。`sp.svydesign(data, weights="kwgtr", ...)` 遇到零权重直接报错，只能先删掉
   这些行：系数和标准误一致，N 为 16,862。R `survey` 也接受零权重。

5. **B5 `sp.ologit` 拒绝两类别结果。** `sp.ologit("lfp ~ k5 + ...", data=binlfp4)` 报
   `ValueError: Ordered model requires J >= 3 categories, got 2`。Stata 的 `ologit` 可以拟合，结果就是 logit
   （书中正是用它说明这一点）。建议允许 J = 2。

6. **B6 `sp.avg_comparisons` 拒绝 `np.float32`。** `sp.avg_comparisons(m, {"inc": np.float32(5)})` 报错，
   `float(...)` 之后才正常。来自 `float32` 数据的分位数、标准差常常就是这种类型。

7. **B7 有序模型没有 `sample_index`。** `sp.ologit(...).sample_index is None`，而 `sp.logit` 有。
   要在估计样本上取均值时，只能自己 `dropna`。

## C. 缺少的功能

1. **C1 多结果模型与计数模型之后的预测工具。** `sp.predictions`、`sp.avg_predictions`、`sp.avg_comparisons`
   在 `ologit` / `mlogit` 之后都拒绝（`not a single index`）。计数模型的 `margins_at(predict=...)` 只能用于
   受限因变量模型，没有 `pr(k)`。这些是 SPost 的 `mtable` / `mchange` / `mgen` 的基础，脚本因此用
   `lffit.Ordinal` / `Multinomial` / `Count` 根据 StatsPAI 的估计值和协方差，用 delta 法自行计算。
2. **C2 其他缺口。** ~~没有 `lrtest`~~（更正：`sp.lrtest(restricted, full)` 已有，第 3、5、7、8 章的 14 个 LR 检验已改用，与 Stata `lrtest` 完全相同；但它拒绝比较不同模型族——Poisson 与 NB2、ZIP 与 ZINB——报 `MethodIncompatibility`，而书第 9 章正是用 `lrtest zip zinb, force` 和 `nbreg` 的 α=0 LR 检验，所以这两处仍手算 2Δll；建议允许这类嵌套并给出边界 χ̄² 修正，或提供 `force=True`）、零截断模型 `tnbreg`（借 `sp.hurdle(count_model="negbin")`
   的计数部分实现）、`slogit`、`rologit`、`asclogit` 包装（要手动构造备选项常数和交互项，再用 `sp.clogit`）、
   `mlogit` 的跨方程约束（因此无法做 `mlogtest, lrcombine`）、IIA 检验，也没有 SPost 风格的
   `fitstat` / `listcoef` / `mchange`（脚本里手算，全部与 Stata 一致）。

## 不是 StatsPAI 的问题

- **pandas 读入的 `int8` 会静默溢出。** `gssclass4` 的 `age` 是 Stata 的 byte 类型，`pd.read_stata` 读成 `int8`，
  `age ** 2` 在 89² 处回绕。一开始 `sp.gologit` 与 Stata 的似然差 26，就是这个原因（Stata 用 double 计算
  `c.age#c.age`）。`lf_data.load` 现在把整数列扩为 int64。如果 StatsPAI 在公式求值前提升小整数类型，
  也能避免这一陷阱，但这不是它的错。
- **svy 的 N。** 见 B4：系数和标准误相同，只是 Stata 把零权重行计入 e(N)。
- **完全预测（`college`）。** 估计值不存在有限的 MLE，两边都停在很大的值上（StatsPAI 34.9，Stata 35.5），
  其余系数一致到 1e-6。
- **ZIP 的 `inflate:phd`。** 系数 0.00127（z = 0.01），两边绝对差 2e-6，属于收敛容差。
