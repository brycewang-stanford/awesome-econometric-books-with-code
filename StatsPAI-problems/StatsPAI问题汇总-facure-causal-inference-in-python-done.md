# StatsPAI 问题汇总：Facure《Causal Inference in Python》（O'Reilly, 2023）

- **测试环境**：StatsPAI **1.47.0**（`.venv`），2026-12-03。
- **CHANGELOG 核对**：已对照 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`，下列问题都不在其中。
- **对照对象**：Stata 18 MP。do 文件见 `books/facure-causal-inference-in-python/stata/`。
- **结果**：见 `books/facure-causal-inference-in-python/parity/PARITY.md`。151 项中 150 项一致，1 项 ⚠️ 的原因在 Stata `csdid`（见 D1）。没有发现 StatsPAI 算错的数字。

问题按严重程度排列：

- A 节：行为问题；
- B 节：与 Stata 约定不同的地方；
- C 节：API；
- D 节：与 StatsPAI 无关的差异。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 5 条逐条处理完毕：3 条已修，1 条此前已修，1 条无需改动；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_formula.py`、`tests/test_book_dec05_matching.py` 和 `tests/test_book_dec05_causal.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | 拟合时省略的列（`model_info["omitted"]`）在重建设计矩阵时按列名剔除，训练数据和反事实数据都能 `predict()`。新数据在被省略的全零列上不为零时发 `AssumptionWarning`，按 Stata 的做法把该系数取 0 |
| A2 | 已修 | 只改文档，默认不变。`sp.aipw` 的 `se_method` 文档写明结果模型设定错误时两种 SE 不同，并给出与 `teffects aipw` 完全一致的写法 `cross_fit=False, trim=0, se_method="sandwich"`（0.293729163886279） |
| B1 | 无需改动 | 有意的约定，`docs/guides/stata_defaults.md` 已写明：要对应 `ivregress 2sls` 的默认就传 `small=False` |
| C1 | 此前已修 | 访问 `.resid`、`.rsquared`、`.fittedvalues` 时，报错信息会指向 `.residuals()`、`.r2` 等正确写法 |
| C2 | 已修 | `sp.dml(store_oof=True)` 支持 `model="plr"` 和 `"pliv"`，`get_residuals()` 返回每折的预测与残差。`model="iivm"` 仍不支持 |
| D | 无需改动 | Stata 一侧与 patsy 的约定 |

## A. 行为问题

### A1 `predict()` 在共线列被删除后，对任何数据都报错，包括训练数据本身（中）

`sp.regress` 默认 `collinear="omit"`，拟合时会删除全为 0 的设计列。`predict()` 却用公式重建设计矩阵，得到的列比模型多，于是抛出 `MethodIncompatibility`。用模型自己的训练数据调用也一样报错。

书中第 8 章的饱和 cohort × date 模型就是这种情况：

- 公式为 `downloads ~ treated:post:C(cohort):C(date) + C(city) + C(date)`；
- 设计矩阵有 510 列，其中 190 个 cell 全为 0；
- 书中要用 `predict(df.assign(treated=0))` 得到 Ŷ(0)，在这里无法做到。

最小复现：

```python
import numpy as np, pandas as pd, statspai as sp
rng = np.random.default_rng(0)
d = pd.DataFrame({"g": np.repeat(["a", "b", "c"], 20), "x": rng.normal(size=60)})
d["t"] = (d["g"] == "a").astype(float)        # b、c 两组 t 全为 0
d["y"] = d["x"] + 2 * d["t"] + rng.normal(size=60)
m = sp.regress("y ~ x + t:C(g)", data=d)
m.params.index        # ['Intercept', 'x', 't:C(g)[a]']
m.predict(d)          # MethodIncompatibility: rebuilding the formula on this data gives design
                      # columns [..., 't:C(g)[a]', 't:C(g)[b]', 't:C(g)[c]'], but the model has [...]
```

statsmodels 保留全 0 列（伪逆给出系数 0），`predict` 正常；Stata 把这些列标为 omitted，`predict` 也正常。

建议：`predict()` 重建设计矩阵后，按名称取出模型保留的列，被删除的列视为系数 0。目前只有当被删除的列在新数据中出现非零值时，才应报错或警告。

本书的绕行办法：用拟合值减去该 cell 的系数，得到 Ŷ(0)。

同一问题的另一种表现：只对部分行（例如处理组的 post 行）调用 `predict`，在因子水平不全时也报错。statsmodels 对此用保存的 `design_info` 处理。

### A2 `sp.aipw` 默认标准误与 `teffects aipw` 相差 7%（低–中）

在第 5 章 "treatment is easy to model" 的模拟数据上（n = 10,000，结果模型设定错误）：

```python
d = pd.read_csv("~/.cache/facure-cip-data/sim/ch05_easy_t.csv")   # 由 ch05_propensity_score.py 生成
sp.aipw(d, "y", "t", ["x"], cross_fit=False, trim=0).se                         # 0.0786118
sp.aipw(d, "y", "t", ["x"], cross_fit=False, trim=0, se_method="sandwich").se   # 0.0732978
```

- `teffects aipw (y x) (t x, logit), ate` 给出 0.0732978，与 `se_method="sandwich"` 一致。
- 默认的影响函数 SE 大 7.2%。
- 点估计两者相同。

《Brave and True》报告中的 B2 是同一件事，但那里只差 1.9e-4。本书的数据说明：干扰模型设定错误时，差别可以很大。

建议：当 `cross_fit=False` 时，默认使用 `"sandwich"`；或者在 docstring 中写明两者的差别以及与 Stata 对应的选项。

## B. 与 Stata 约定不同（数字本身没错）

### B1 `sp.ivreg` 默认（`nonrobust`）标准误用 N − K，Stata `ivregress 2sls` 默认用 N（低）

第 11 章的 `pv ~ (prime_card ~ prime_elegible)`：

| 程序 | 标准误 |
|---|---|
| `sp.ivreg` | 80.5367，t 分布 |
| `ivregress 2sls` 默认 | 80.5287，z 分布 |
| linearmodels `cov_type="unadjusted"`（书中的数字） | 80.5287 |

`sp.ivreg` 与 `ivregress 2sls ..., small` 一致。这是一个合理的约定，但与 Stata 默认不同，建议在迁移文档中写明 `small` 的对应关系。

本书比对时 Stata 加了 `small`；稳健标准误（`robust="hc0"` 对 `vce(robust)`）则不受影响。

## C. API

### C1 结果对象没有 `.resid`、`.rsquared`（低，文档）

statsmodels 用户习惯写 `model.resid` 和 `model.rsquared`。StatsPAI 中对应的是 `model.residuals()` 和 `model.r2`：

- `.rsquared` 的报错信息已经指向 `.r2`，很友好；
- `.resid` 只报 `AttributeError`。

建议加只读别名，或让 `.resid` 的报错也给出 `.residuals()`。

### C2 `sp.dml(store_oof=True)` 只支持 `model="irm"`（低，已在《Brave and True》报告 C1 中提出）

第 7 章需要交叉拟合残差做 R-learner 的 CATE 模型，只能再手写一遍 `cross_val_predict`。不过 `sp.dml(fold_indices=...)` 的 θ 与手写结果完全一致（差 0），标准误是 HC0。

## D. 不是 StatsPAI 的问题

### D1 Stata `csdid` 的 `estat simple` 会丢掉估计值恰为 0 的 ATT(g, t) cell

第 8 章 `ex8_23`（⚠️），区域 W 的交错 DiD：

| 来源 | simple ATT |
|---|---|
| `sp.callaway_santanna(..., parity="stata")` | 2.094117 |
| `csdid` + `estat simple` | 2.111665 |

273 个 ATT(g, t) 两边一致（差 < 2e-7，来自导出精度）。原因在 `csdid_estat.ado` 的 Mata 函数 `csdid_simple`：

```
if ((tlvl[j]-glvl[i]>=from) & (b[k]!=0) ) { ii[k] = 1 }
```

估计值恰为 0 的 cell 不进入平均。downloads 是计数变量，有一个处理后 cell 的 ATT 恰为 0。去掉这个 cell 后，按组规模加权的平均正好是 2.111665。StatsPAI 的数字符合定义（也与 R `did::aggte` 一致）。

### D2 Stata `logit` 的默认收敛精度会改变 PSM 的匹配

第 5 章：在默认收敛精度下，倾向得分与 StatsPAI 相差约 1e-8，`teffects nnmatch` 有个别匹配因此不同（ATE 0.287640 对 0.287774）。加上 `tol(1e-12) ltol(1e-14) nrtol(1e-14)` 后，结果与 `sp.match` 完全一致。

### D3 增益曲线没有 Stata 命令，需要自写 `gaincurve.ado` 对齐 StatsPAI 约定

`sp.cate_gain_curve` 的约定如下，`gaincurve.ado` 按同样的规则写成：

- 步长 `np.round(np.linspace(n/100, n, 100))` 按"四舍六入五成双"取整，例如 640.5 → 640；Stata 的 `round()` 会给 641。
- 分位数分组用 `pd.qcut`：线性插值的分位点、右闭区间，重复的分位点会被去掉。
- 分组内处理变量为常数时，斜率给 NaN，而 Stata `regress` 给 0（omitted）。

此外，线性 CATE 只有少数几个不同的值，两个程序的浮点噪声会把并列的得分分得不一样。比对前两边都四舍五入到 1e-8。

这些都是约定上的差异，不是错误。

### D4 patsy 的项顺序

与《Brave and True》报告 C2 相同：

- `C()` 与布尔项排在数值项之前，Stata 的变量表要按同样的顺序写；
- `sp.ivreg` 把内生变量放在最后，而 `ivregress` 把它放在最前。

第 4 章最初出现的 5 个 ❌、第 11 章的 1 个 ❌，都是这个原因造成的误判，调整顺序后全部 ✅。
