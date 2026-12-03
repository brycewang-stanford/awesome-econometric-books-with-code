# StatsPAI 问题汇总 — 陈强《计量经济学及 Stata 应用》第 2 版

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，即 PyPI 最新版），2026-12-03 逐条复现；对照 Stata 18 MP。
- 范围：作者的 do 文件覆盖的第 2–19 章。脚本在
  [`books/chen-econometrics-stata/`](../books/chen-econometrics-stata/)，逐例报告见
  [`parity/PARITY.md`](../books/chen-econometrics-stata/parity/PARITY.md)。
- 复现数据：`read_data(...)` 来自 `books/chen-econometrics-stata/cq_data.py`（下载作者的数据包）。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | 频数权重下 `sp.logit(..., robust="robust")` 的稳健标准误算错 | 算错的数值 | 11 |
| A2 | `sp.panel(method="fd")` 遇到缺失值时跨期差分 | 算错的数值 | 12 |
| B1 | `sp.hausman(..., constant=True)` 对 `sp.panel` FE 结果被静默忽略 | 静默行为 | 12 |
| B2 | 频数权重下 `sp.logit` / `sp.probit` 的 `nobs` 是行数而不是权重之和 | 静默行为 | 11 |
| B3 | 匹配结果 `matched_data` 的 `_n1.._n4` 不按距离排序，且只列四个 | 静默行为 | 15 |
| C1 | `sp.regress` 不接受频数权重 | 缺功能 | 11 |
| C2 | 没有 `ipolate`（线性插值） | 缺功能 | 9 |

## 处理结果（StatsPAI main，2026-12-03）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_chen_weights.py` 和 `tests/test_book_chen_panel.py`。带 ⚠️ 的会改变现有调用的数值，MIGRATION.md 有说明。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 ⚠️（需声明） | 声明 `weights_as="frequency"` 且权重为整数时按 `[fw=]` 处理：`child` 的稳健标准误 0.276745，与展开数据和 Stata 相同。probit、cloglog、`sp.glm`、`sp.poisson`、`sp.nbreg` 同样修了。**不声明 `weights_as` 时仍是 1.4109**：那是抽样权重的读法，改默认会动到所有抽样权重用户的数值。`sp.fepois` 没有改 |
| B2 | 已修 ⚠️（需声明） | 同样条件下 `nobs` = 2201，自由度和 BIC 随之；行数在 `model_info["n_rows"]` |
| C1 | 已修 | `sp.regress(..., weights="freq", weights_as="frequency")`，等于展开数据上的回归（稳健标准误 0.04794986，N = 2201）。权重必须是非负整数，HAC 方差拒绝。`sp.from_stata` 能翻译 `[fw=]` |
| A2 | 已修 ⚠️ | 差分的相邻期在删行之前按时间变量决定：N = 420，`ltlan` 0.98072，与 `sp.xtserial` 和 Stata 相同。`sp.xtivreg(method="fd")` 同一问题一并修了。如果缺失的那一期连行都不在数据里，需要先 `sp.xtset(..., delta=)`，否则只给警告 |
| B1 | 已修 ⚠️ | `constant=True` 用 FE 的常数项及其协方差：χ²(8) = 38.5645（Stata 38.56）。任一侧没有常数时报错，不再静默跳过 |
| B3 | 已修 | `_n1.._nK` 按距离排序，并列时全部列出（NSW + CPS 上最多 43 列）。ATT、标准误和权重逐位不变。ATT 下仍只填处理组的行 |
| C2 | 已修 | 新增 `sp.ipolate(data, y, x, by=, epolate=, generate=)`，规则与 Stata 核对过（重复的 x 先取均值，单点的组不外推）；`sp.stata` 的 `ipolate` 支持 `by()` |

## A. 算错的数值

1. **A1 频数权重下的稳健标准误错误。**
   Stata：`logit survive child female class1 class2 class3 [fweight=freq], r`。
   ```python
   d = read_data("titanic")   # 24 行，freq 合计 2,201 人
   f = "survive ~ child + female + class1 + class2 + class3"
   sp.logit(f, data=d, weights="freq", robust="robust").std_errors["child"]                          # 1.4109
   sp.logit(f, data=d, weights="freq", robust="robust", weights_as="frequency").std_errors["child"]  # 1.4109
   dx = d.loc[d.index.repeat(d["freq"].astype(int))]
   sp.logit(f, data=dx, robust="robust").std_errors["child"]                                         # 0.27675
   ```
   Stata 为 0.27675（展开数据后与 StatsPAI 一致）。系数正确，非稳健标准误也正确。
   推测：稳健方差的"肉"按 24 行而不是按 2,201 个观测加总，即把频数权重当成了
   概率权重处理（每一行的得分只乘一次权重，而频数权重应使每行的得分外积乘以权重）。
   `weights_as="frequency"` 结果相同，说明这个参数在 `sp.logit` 的稳健分支里没有生效。

2. **A2 `sp.panel(method="fd")` 在缺失年份处跨期差分。**
   Stata：`xtserial ..., output`（等价于 `reg D.(y x...), nocons cluster(province)`）。
   ```python
   L = read_data("lin_1992")        # 28 个省 × 1970–1987；hrs 在 1980 年缺失
   X = ["ltlan","ltwlab","ltpow","ltfer","hrs","mipric1","giprice","mci","ngca"]
   sp.panel(L, "ltvfo ~ " + " + ".join(X), method="fd", cluster="province",
            entity="province", time="year")             # N = 448，ltlan = 1.0556
   sp.xtserial(L, "ltvfo", X, id="province", time="year")  # N = 420，D.ltlan = 0.9807（= Stata）
   ```
   `sp.panel` 先删掉 1980 年的行，再把 1981 年与 1979 年相减，相当于两年差分混进一年差分的
   样本。Stata 的 `D.` 运算符按时间变量取差：1980 年缺失时，1980 年和 1981 年的差分都是缺失。
   建议：按时间变量（而不是按行的先后）求差，时间不相邻时置为缺失。

## B. 运行不报错但结果和 Stata 不同（静默行为）

1. **B1 `sp.hausman(fe, re, constant=True)` 静默忽略 `constant`。**
   Stata：`hausman FE RE, constant sigmamore`，χ²(8) = 38.56。
   ```python
   fe = sp.panel(L, "ltvfo ~ " + " + ".join(X), method="fe", entity="province", time="year")
   re = sp.panel(L, "ltvfo ~ ltlan + ltwlab + ltpow + ltfer + hrs + mci + ngca",
                 method="re", entity="province", time="year")
   sp.hausman(fe, re, constant=False, sigmamore=True)  # chi2 = 38.82, df = 7
   sp.hausman(fe, re, constant=True,  sigmamore=True)  # chi2 = 38.82, df = 7（与上面相同）
   ```
   原因：`sp.panel` 的 FE 结果没有常数项（同 Stock & Watson 汇总的 C2），`constant=True`
   找不到 `_cons` 就跳过了，也不给警告。38.82 恰好等于 Stata 不加 `constant` 的结果。
   建议：FE 结果带上 `xtreg, fe` 的 `_cons` 及其方差后参与比较；做不到时至少报错或警告。

2. **B2 频数权重下 `nobs` 是行数。**
   `sp.logit(f, data=d, weights="freq").nobs` 和 `sp.probit(...)` 都是 24；Stata 的 `e(N)` 是 2,201。
   系数、非稳健标准误、对数似然、伪 R² 都正确。`nobs` 会进入 AIC/BIC、表格中的 N 和
   各种小样本修正，建议频数权重时报告权重之和。

3. **B3 匹配集合里 `_n1` 不一定是最近邻。**
   Stata：`teffects psmatch (re78) (treat age ... , logit), atet nn(4) gen(match)`，`match1` 是最近的匹配对象。
   `sp.match(d, y="re78", treat="treat", covariates=cov, method="psm", n_matches=4, estimand="ATT")`
   的 `model_info["matched_data"]` 中，185 个处理组里有 19 个
   第 4 个匹配对象存在并列（实际匹配数多于 4）。这些单位只列出四个 `_n1.._n4`，且不按距离排序。
   ATT 和匹配集合本身与 Stata 一致，但不能用 `_n1` 取最近邻。
   建议：按距离排序，并列时全部列出（Stata 会生成 `match1`…`matchK`，K 为最大匹配数）。

## C. 缺功能（本书中用别的写法绕过）

1. **C1 `sp.regress` 不接受 `weights_as="frequency"`**：第 11 章的线性概率模型
   （`reg ... [fweight=freq], r`）只能先把数据展开到 2,201 行再回归。
2. **C2 没有 `ipolate`**：第 9 章 `ipolate y1 year, gen(y2)` 用 `np.interp` 代替。

## 不是 StatsPAI 的问题

1. **第 9 章 `estat ovtest, rhs`（❌）**：模型里同时有 `expr` 和 `expr2` 时，Stata 把 `expr`、`expr2`
   缩放到 [0, 1]，于是 `expr` 的平方就是 `expr2` 本身。它的辅助回归把各次幂排在前面、删掉 `expr2`，
   检验 11 个约束，F(11, 741) = 1.731，原假设连 `expr2` 也一起从模型中去掉了。StatsPAI 删去重复的
   那一项，对原模型检验其余 10 个幂，F(10, 741) = 1.272（用 numpy 独立复算一致）。这是 Stata 的特殊行为。
2. **第 14 章 DF 检验临界值（⚠️）**：StatsPAI 用 MacKinnon 响应面，Stata `dfuller` 用 Fuller 表插值，
   `sp.unitroot` 的文档已说明。统计量本身一致。
3. **第 15 章 `tebalance`（⚠️）**：匹配样本的方差，StatsPAI 用可靠性权重（Σw − Σw²/Σw），
   Stata 用频数权重（Σw − 1）。两种定义都说得通。
4. **第 12 章 `xtsum giprice`（⚠️）**：全国统一价格，组间标准差 Stata 为 0，StatsPAI 为 9e-16（舍入）。
5. **第 18 章合成控制（❌/⚠️）**：Stata `synth, nested` 停在更差的局部最优（1989 年前 RMSPE 1.796，
   StatsPAI 1.756），所以权重及其后的结果不同。此外 V 的标度不同（Stata 按标准差标准化，
   StatsPAI 缩放到单位区间），即使解相同 V 也不可比。
