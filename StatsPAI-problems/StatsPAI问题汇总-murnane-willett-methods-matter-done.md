# StatsPAI 问题汇总 — Murnane 与 Willett《Methods Matter》（2011）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），2026-12-08 逐条复现；对照 Stata 18 MP。
  已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`（本地 clone，主分支 `99e7c11bf`）：B1、B2 两条都已列在
  “Second batch of 2026-12, new options: panel, multilevel and survey” 下（“Intercept-only `sp.panel`
  models fit”“`SurveyResult.vcov()` … so `sp.lincom` … work”）。用本地 clone 安装的主分支版本重跑第 7、8 章，
  两个 ❌ 都变成 ✅（与 Stata 一致）。
- 范围：UCLA OARC 为本书整理的 Stata 例题页（第 4、7–12 章，书本身不附代码）。脚本在
  [`books/murnane-willett-methods-matter/`](../books/murnane-willett-methods-matter/)，逐例报告见
  [`parity/PARITY.md`](../books/murnane-willett-methods-matter/parity/PARITY.md)（**185 ✅ · 0 ⚠️ · 3 ❌**；
  3 个 ❌ 只来自 B1、B2 两个问题）。
- 复现数据：`read(...)` 来自 `books/murnane-willett-methods-matter/mwm_data.py`（UCLA 的 Stata 数据 zip，
  缓存在 `~/.cache/mwm-data`）。第 12 章 `atts, bootstrap` 的 50 次重抽样由 NumPy 抽一次写成 CSV，
  Stata 读同一批样本，所以 bootstrap 标准误也能逐位比较。
- 没有发现“静默算错”的数值：t 检验、OLS、随机效应 GLS、调查设计（`svy`）、2SLS、3SLS（`reg3`）、
  `rdrobust`、logit、Becker–Ichino 的 `pscore` 分块与平衡检验、`atts` 分层 ATT（含 bootstrap）、
  `attnd` 最近邻匹配、逆概率加权，全部与 Stata 一致到 1e-8 左右。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| B1 | `sp.panel(method="re")` 只有截距的模型（`"wattack ~ 1"`，Stata `xtreg wattack, re`）直接报 `ValueError: No objects to concatenate` | 报错（主分支已修） | 7 |
| B2 | `sp.lincom` 不能用于调查回归 `sp.svyglm`：`SurveyResult` 不带协方差矩阵，抛 `MethodIncompatibility` | 报错 / 缺协方差（主分支已修） | 8 |
| D1 | `sp.match(method="stratify", strata="block")` 给定分层后仍强制要求 `covariates`，否则报 “requires y, treat, and covariates” | 不便 | 12 |
| D2 | `sp.pscore(...).assign(d)` 写出的 `block` 是 float（1.0, 2.0, …），于是 `C(block)` 的项名是 `C(block)[T.2.0]`，与 Stata `i.b` 的 `2.b` 对不上，需要先 `astype(int)` | 不便 | 12 |
| D3 | `sp.psmatch2` 的文档把 `common_support` 写成 `{'none', 'minmax'}`，但 `'treated'`（`attnd, comsup` 的区域）也可用；传错值时的报错同样只列 `'none' or 'minmax'` | 文档 | 12 |
| D4 | `PSMatch2Result` 没有 `params` / `std_errors`（只有 `att` / `se`），`sp.ttest` 的 `TTestResult` 也没有，与其他结果对象接口不一致，表格化、对照都要手工包装 | 接口不一致 | 4, 9–12 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 6 条逐条处理完毕：4 条已修，2 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_matching_a.py` 和 `tests/test_book_dec08_expt.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 此前已修 | 主分支只有截距的 `sp.panel(method="re")` 可以估计，_cons 477.53564909（SE 1.44711786） |
| B2 | 此前已修 | 主分支 `sp.lincom` 可用于 `sp.svyglm`，0.20823778（SE 0.0932458，df 3122） |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.match(method="stratify", strata=)` 给定分层时不再要求 `covariates`。与 Stata `atts y d, pscore(ps) blockid(blk)` 一致：3.44602364969136（SE .234723811776844） |
| D2 | 已修（StatsPAI 495cad4e2，未发布） | `assign` 写出的 `block` 改为 `Int64`，`C(block)` 的项名不再带 `.0` |
| D3 | 已修（StatsPAI 495cad4e2，未发布） | `sp.psmatch2` 的文档和报错都列出 `'treated'` |
| D4 | 已修（StatsPAI 495cad4e2，未发布） | `PSMatch2Result` 新增 `params` / `std_errors` / `nobs`；`TTestResult` 新增 `params`、`std_errors`（以 estimand 为索引的单行 Series）和 `nobs`；`svymean` / `svytotal` / `svyglm` 的 `SurveyResult` 新增 `nobs` |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## B. 报错（主分支已修）

1. **B1 只有截距的随机效应模型报错。** 书中第 7 章的“无条件模型”：
   ```python
   import statspai as sp
   from mwm_data import read
   d = read("ch7_sfa"); d["row"] = d.groupby("schid").cumcount()
   sp.panel(d, "wattack ~ 1", entity="schid", time="row", method="re")
   # ValueError: No objects to concatenate   (statspai/panel/_ssc.py, panel_ssc_inference)
   ```
   Stata：`xtset schid` / `xtreg wattack, re` → `_cons` 477.5356（s.e. 1.447118），σ_u 8.870527，
   σ_e 17.725757，ρ 0.2002762。原因：`panel_ssc_inference` 对空的 `exog` 列表做 `pd.concat`。
   主分支已加 `else: X = np.empty((n, 0))` 分支，重跑得到与 Stata 相同的结果（`ex7_2`、`ex7_2_var` ✅）。
   加了自变量的 5 个随机效应模型（`ex7_3`–`ex7_8`）在 1.47.0 上都与 Stata 一致。

2. **B2 调查回归之后不能 `lincom`。** 第 8 章的倍差：
   ```python
   d = read("ch8_dynarski"); d["offerxfatherdec"] = d.offer * d.fatherdec
   des = sp.svydesign(d, weights="wt88", cluster="hhid")
   r = sp.svyglm("coll ~ offer + fatherdec + offerxfatherdec", des)
   sp.lincom(r, "offer + offerxfatherdec")
   # MethodIncompatibility: ... this result carries only standard errors ...
   ```
   Stata：`svy: regress coll offer fatherdec offerxfatherdec` / `lincom offer + offerxfatherdec` →
   .2082378（s.e. .0932458，t 分布、设计自由度 3122）。`sp.svyglm` 的系数和标准误本身完全一致，只是结果
   不存协方差矩阵。1.47.0 下的变通：把 `offer` 换成 `offer*(1-fatherdec)` 重参数化，交互项系数即为所求
   （`ex8_4_reparam` ✅）。主分支加了 `SurveyResult.vcov()` / `.var_cov`，`sp.lincom` 给出 .20823778
   （s.e. .0932458，df 3122），与 Stata 一致。

## D. 不便与接口

1. **D1** `sp.match(d, y="math12", treat="catholic", method="stratify", strata="block")` 报
   “sp.match requires y, treat, and covariates”。给定 `strata` 时协方变量只用于平衡表，估计量（Becker–Ichino
   `atts`，1.72731 / s.e. .3471973，与 Stata 一致到 1e-12）并不需要它。脚本里只好传 `covariates=["pscore"]`。
   建议：给定 `strata`（或 `pscore`）时 `covariates` 可省略。
2. **D2** `PScoreResult.assign` 的 `block` 列是 float64。`sp.regress("math12 ~ catholic + C(block)")`
   的项名因此是 `C(block)[T.2.0]`；Stata `pscore, blockid(b)` 的 `b` 是整数。建议输出整数（含缺失时用
   `Int64`）。
3. **D3** `sp.psmatch2` 文档 `common_support : {'none', 'minmax'}`，正文却又描述 `'treated'`；
   传 `'both'` 时报错 “common_support must be 'none' or 'minmax'”。功能本身正确：`'treated'` + `ties=True`
   复现 `attnd, comsup`（.9212893 / .5368306，Stata .9212893 / .5368306），`'minmax'` + `ties=True` 复现
   `psmatch2, common ties`（.9614413 / .5373916）。只需统一文档和报错信息。
4. **D4** `sp.ttest` 返回 `TTestResult`（`estimate` / `se` / `statistic` / `df`），`sp.psmatch2` 返回
   `PSMatch2Result`（`att` / `se`），都没有其他估计结果共有的 `params` / `std_errors`，`sp.svymean`
   结果也没有 `nobs`。不影响数值，但批量制表或与 Stata 对照时每种结果都要单独包装。

## 不是 StatsPAI 的问题（记录备查）

- **UCLA 例题页丢了 “<” 之后的内容。** 页面是去掉 HTML 后保存的文本，`<` 到下一个 `>` 之间的字符全部丢失：
  第 9 章 `regress read csize small if size>=36 & size` 实为 `& size<=41`，`gen small=0 if size` 实为
  `if size<41`。窗口上界按页面打印的 N（75、180、221、259、288、315、352、385、423）还原，与 SAS 页面的
  对称窗口一致；页面把 36–41 和 36–46 两个窗口各重复跑了一次。
- **页面是 Stata 10 的命令。** `ivreg` 在 Stata 18 里是 `ivregress 2sls ..., small`；`xtreg ..., i(schid)`
  是 `xtset schid` + `xtreg ..., re`。数值不变。
- **`attnd` 的“随机抽取版本”。** 页面写 “Random draw version”：前向、后向匹配一样好时随机选一个方向。
  这批数据里没有这种并列，换任何种子结果都是 .9212893（与页面 0.921 / 0.537 一致），所以可以逐位比较。
  Becker–Ichino 的另一个版本 `attnw` 遇到同分倾向值直接报错（r(198)），要求改用 `attnd`。
- **`atts, bootstrap` 的标准误依赖 Stata 的随机数。** 页面的 0.314、0.381 无法在 Python 中复现；这里改为
  NumPy 抽 50 次重抽样、两边共用（0.373、0.324），数值完全一致。
- **第 12 章 `bysort catfaminc8 catmath8: ttest` 的第一个单元格只有 1 名天主教学校学生**，Stata 的 t 检验
  给不出标准误（打印 “.”）。同一单元格的回归斜率有标准误（残差自由度来自另一组），脚本比较的是回归斜率。
