# StatsPAI 问题汇总：Wooldridge《Econometric Analysis of Cross Section and Panel Data》

本文件汇总用 StatsPAI 复现 Wooldridge《横截面与面板数据的计量经济分析》中的例子，并与 Stata 18 MP 逐个数字比对时发现的问题。Stata 代码来自 UCLA OARC 的教材示例页面，数据来自 Stata Press 的 `eacsap`。UCLA 代码和数据对应**第 1 版（2002）**，所以下面的例号和页码按第 1 版。

- **StatsPAI 版本**：发现于 1.46.6（PyPI）；2026-11-29 在 **1.47.0** 上逐条复测
- **Stata 版本**：18 MP；第 6、9 章用 `ivreg2`（SSC）。
- **复现时间**：2026-11-29
- **代码**：[books/wooldridge-cross-section-panel](../books/wooldridge-cross-section-panel/)

## 1.47.0 复测结果

仍存在 4（其中 D1、D2 是使用说明，不是缺陷）、已修 1、部分修复 1、撤销 0、未复测 0。各章脚本在 1.47.0 上重跑，仍是 121 ✅ · 1 ❌。
C3 里有半句原说法不准确（按方程命名的结果 1.46.6 就有），见该条。

| 编号 | 问题（一句话） | 状态 | 1.47.0 实测 |
|---|---|---|---|
| B1 | `sp.panel(method="be")` 遇到组均值上共线的回归元时报错 | 仍存在 | linearmodels 原始 `ValueError: The regressors are collinear in the means of the entities ...` |
| C2 | `sp.survreg` 只有 AFT 形式，没有 `stset` / `streg` 入口 | 仍存在 | `ph=`、`nohr=` 为 `TypeError`；没有 `sp.stset`、`sp.streg` |
| D1 | 使用说明：`small=` 与 `ivreg2` / `ivreg` 的对应 | 仍存在 | `educ` 标准误 `small=False` 0.021672，`small=True`（默认）0.021774 |
| D2 | 使用说明：`sp.iv` 的系数顺序与 Stata 不同 | 仍存在 | `['Intercept', 'exper', 'expersq', 'educ']` |
| C3 | `sureg` 结果做不了跨方程检验 | 部分修复 | 新增 `params` / `std_errors`（`方程:变量`）；仍无联合协方差矩阵，跨方程 `sp.test` 报 `MethodIncompatibility`；常数项仍排最前 |
| C1 | `sp.panel(method="re")` 不报告 σ_u、σ_e、ρ、θ | 已修 | `model_info`：1.3900287、0.4977442、0.8863498、0.7975426，与 Stata 一致（1.46.6 没有这些键） |

## 处理结果（StatsPAI main，2026-12-02）

随 1.47.0 之后的下一个版本发布。测试在 StatsPAI 的 `tests/test_book_problems_dec02.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | `method="be"` 删掉在个体均值上共线的列并告警，记入 `model_info["omitted"]`；`re`、`pooled` 遇到完全共线的列同样处理。系数与手动删列后相同 |
| C2 | 已修 | `sp.survreg(..., metric="ph")` 给出 `streg, nohr` 的比例风险形式（Weibull、指数），含 `ln_p`，与 Stata 18 一致到 2e-10。没有另设 `stset` / `streg` 入口 |
| C3 | 已修 | `SURResult.vcov` 是全系统的联合协方差，`sp.test` / `sp.lincom` / `sp.nlcom` 可做跨方程约束（`nlcom [y1]x1/[y2]x1` 与 Stata 一致到 1e-10）。常数项仍在每个方程最前 |
| D1 | 说明 | 使用说明，已在迁移表 |
| D2 | 已修（2026-11-29，26c2d19cb） | IV 系数顺序改为 Intercept、内生、外生 |
| C1 | 已修（1.47.0） | 见原条目 |

## 总体结果

| 章 | 内容 | ✅ | ❌ |
|---|---|---:|---:|
| 4 | OLS、LM 检验、代理变量 | 13 | |
| 5 | 工具变量 | 7 | |
| 6 | 控制函数、Sargan/Hansen、RESET、DiD | 12 | |
| 7 | SUR、面板 GLS、序列相关 | 7 | |
| 9 | 联立方程 | 11 | |
| 10 | RE、FE、FD、稳健标准误、Hausman | 13 | 1 |
| 11 | 一阶差分 IV | 3 | |
| 15 | LPM、logit、probit、mlogit、oprobit | 19 | |
| 16 | Tobit | 9 | |
| 17 | Heckit、内生回归元 | 8 | |
| 18 | 处理效应 | 10 | |
| 19 | Poisson 拟最大似然 | 6 | |
| 20 | Weibull 生存模型 | 3 | |
| **合计** | 122 项 | **121** | **1** |

唯一的 ❌ 是例 10.6 中残差对其滞后回归的常数项：按构造为 0，Stata 得 8.1e-10，StatsPAI 得 4e-17，相对差没有意义。斜率和标准误完全一致。

---

## A. 结果与 Stata 不一致

本书的例子中没有发现 StatsPAI 算错的数字。

（同一 StatsPAI 版本在 Cameron & Trivedi 一书中发现过若干错误数值，例如 `panel_fgls` 的相关面板选项和 `ivprobit` 的标准误。本书没有触发这些路径：第 7 章只用了同方差、无自相关的 `panel_fgls`，结果与 `xtgls` 一致。）

---

## B. 报错或行为与 Stata 不同

### B1 `sp.panel(method="be")` 遇到组均值上共线的回归元时报错〔1.47.0：仍存在〕

时间虚拟变量在平衡面板的个体均值上是常数。Stata 的 `xtreg, be` 会删掉它们并继续估计，`sp.panel` 直接抛出 linearmodels 的原始 `ValueError`。

```python
import statspai as sp
from wcs_data import read_data
jt = read_data("jtrain1").dropna(subset=["lscrap"])
sp.panel(jt, "lscrap ~ d88 + d89 + union + grant + grant_1",
         entity="fcode", time="year", method="be")
# ValueError: The regressors are collinear in the means of the entities ...
```

Stata：`note: d88 omitted because of collinearity`（d89 同样），union = .6391308，grant = 2.177574，grant_1 = −1.392861。手动去掉 d88、d89 后，`sp.panel` 给出完全相同的系数。

建议：与 `method="fe"` 的处理一致，删除共线列并记录在 `model_info["omitted"]` 中。

1.47.0 实测：上面的代码在 `books/wooldridge-cross-section-panel/` 下可直接运行，仍抛同一个 `ValueError`；手动去掉 d88、d89 后系数与 Stata 一致。
另外，`method="pooled"` 和 `method="re"` 遇到完全共线的列（例如 `g2 = 2*grant`）也抛 linearmodels 的原始
`ValueError: exog does not have full column rank`（1.46.6 相同），而 `fe`、`fd` 会删列并记录。修复时可一并处理。

---

## C. 功能缺口

- **C1** `sp.panel(method="re")` 不报告 σ_u、σ_e、ρ、θ（例 10.4 由 FE 和 BE 拟合手工计算）。〔1.47.0：已修〕

  1.47.0 实测：`model_info["sigma_u" / "sigma_e" / "rho" / "theta"]` = 1.390028703370、0.497744210988、0.886349835849、0.797542617284，与 Stata `xtreg, re theta` 一致。`summary()` 仍不打印这四个数。
- **C2** `sp.survreg` 只有加速失效时间（AFT）参数化，没有 `streg, nohr` 的比例风险形式；需要用 `sp.nlcom` 计算 −b/σ（例 20.5，标准误与 Stata 一致）。也没有 `stset`/`streg` 风格的入口。〔1.47.0：仍存在〕

  1.47.0 实测：`sp.survreg` 签名未变；`sp.from_stata("streg ..., dist(weibull) nohr")` 返回 `ok=False` 并提示改用 AFT 形式再换算，`stset` 不支持。
- **C3** `sp.sureg` 的 `params_all` 把每个方程的常数项放在最前，且没有按方程命名的结果对象和联合协方差矩阵，跨方程检验做不了（例 7.3 只比较系数和标准误）。〔1.47.0：部分修复〕

  1.47.0 实测：`SURResult` 新增 `params` / `std_errors` / `tvalues` / `pvalues`，按 `方程:变量` 命名，单系数 `sp.test(sur, "hrearn:educ = 0")` 可用（chi2 = 45.00）。仍缺：联合协方差矩阵（`sur.py` 算出 `var_cov` 后没有保存），`sp.test` / `sp.lincom` 的跨方程约束报 `involves several coefficients, which needs their full covariance matrix`；`params_all` 和 `params` 的常数项仍在每个方程最前。原文“没有按方程命名的结果对象”不准确：`sur.equations["hrearn"]["params"]` 在 1.46.6 就有。各方程回归元相同时可用 `sp.suest` 做稳健的跨方程检验（协方差与 `sureg` 后的 `test` 不同）。

## D. 使用上的注意事项

- **D1** `ivreg2` 默认大样本统计量，对应 `sp.iv(..., small=False)`；`ivreg` 对应 `small=True`。〔1.47.0：仍存在（使用说明）〕
- **D2** `sp.iv` 把内生变量排在外生变量之后，与 Stata 的顺序不同，按名称取数即可。〔1.47.0：仍存在（使用说明）〕

## E. 结果完全一致、值得一提

`sp.mlogit`、`sp.oprobit`、`sp.tobit`、`sp.heckman`（两步法，含选择方程）、`sp.survreg` 的对数似然、`sp.iv` 的 Sargan 与 Hansen J、`sp.hausman`、聚类稳健的 RE/FE，全部与 Stata 一致到 1e-10 量级。
