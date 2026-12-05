# StatsPAI 问题汇总 — Adams《Learning Microeconometrics with R》

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`），对照 Stata 18 MP；2026-12-03。
- 范围：全书（引言、第 1–11 章、附录 A–B）中所有产生估计值的 R 代码；数据不公开或作者自写随机起点算法的部分除外（见书目录 README）。脚本在 `books/adams-learning-microeconometrics-r/`。
- 结果：**136 ✅ · 2 ⚠️ · 0 ❌**。两个 ⚠️ 都是 Stata 一侧提前停止（见下文 C1、C2），不是 StatsPAI 的问题。
- 已查 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`：下文 B1 不在其中。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 5 条逐条处理完毕：1 条已修，4 条无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ldv.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| B1 | 已修 | `sp.probit` / `sp.logit` / `sp.cloglog` 确认完全或准完全分离时，`model_info["converged"]` 为 `False`，新增 `model_info["separation"]` 记录判定（本例为 `"complete"`）。默认仍是告警，不报错 |
| C1、C2、C3 | 无需改动 | 均为 Stata 一侧的收敛标准、二次规划容差或共线检查，StatsPAI 的结果是对的 |
| C4 | 无需改动 | 使用提示，不是缺陷 |

## A. 算错的数值

本书范围内**没有发现** StatsPAI 算错的数值。OLS、probit、logit、条件 logit（`sp.clogit`）、Tobit（`sp.tobit`）、Heckman ML（`sp.heckman(method="ml")`，含选择方程、ρ、σ）、2SLS（`sp.ivreg`）、双向固定效应、Manski 界（`sp.manski_bounds`）、经典合成控制（`sp.synth`）都与 Stata 一致（相对误差 < 1e-4）。

## B. 运行报错 / 静默行为

### B1. 完全分离的 probit：返回系数且 `converged=True`，Stata 拒绝估计 · 严重：低

- **最小复现**（附录 B 的模拟数据，`c > -1500` 恰好等价于 `a <= 500`）：
  ```python
  import numpy as np, pandas as pd, statspai as sp
  rng = np.random.default_rng(131313)
  x = pd.DataFrame({"a": np.arange(1, 1001, dtype=float), "e": rng.normal(size=1000)})
  x["hi"] = (2 - 3*x.a + x.e > -1500).astype(float)
  r = sp.probit("hi ~ a", data=x)
  # UserWarning: Complete separation detected ... should not be interpreted.
  r.params.values        # [5875.66, -11.7396]
  r.std_errors.values    # [2546771., 5088.45]
  r.model_info["converged"], r.model_info["n_perfect_prediction_dropped"]   # True, 0
  ```
- **Stata 对应**：`probit hi a` → `outcome = a <= 500 predicts data perfectly`，`r(2000)`，不给任何估计。
- **说明**：StatsPAI 的警告文字是清楚的（“MLE 不存在，系数由优化器停止规则决定”），但同时 `model_info["converged"]` 为 `True`，`perfect_prediction="drop"`（默认）对“连续自变量造成的完全分离”不起作用（丢弃 0 个观测）。下游只看 `converged` 或直接读 `params` 的代码会把 5875.66 当作有效估计。
- **建议**：检测到完全分离时把 `converged` 设为 `False`（或新增 `separation=True` 字段），并考虑与 Stata 一致地默认报错、用参数显式允许返回。

## C. 不是 StatsPAI 的问题（记录备查）

### C1. Stata `heckman` 默认收敛标准偏松（`sec5_5_heckman_aux`，⚠️ 1.9e-4）

性别工资差距的 Heckman ML 中 ρ 很平（se 0.39）。Stata 默认停在 ρ = 0.0707539；加 `nrtol(1e-12) ltol(1e-14)` 后为 0.0707677，与 StatsPAI 完全一致（StatsPAI 梯度范数 4e-10）。

### C2. Stata `synth` 的二次规划容差（`sec10_3_sc`，⚠️ 1.7e-4）

书中 `f_sc` 是“所有处理前结果作预测变量、等权”的 Abadie 估计量。`sp.synth(method="classic")` 无协变量时正是如此（`v_method="equal"`）。Stata `synth` 会先把每个预测变量除以其跨单位标准差，所以 `customV(1 … 1)` 并不是同一目标函数（处理前 RMSE 0.0796 > StatsPAI 的 0.0725）；改为 `customV(各期方差)` 后处理前 RMSE 完全一致（0.0724693），处理后预测差 ≤ 1.7e-4，原因是部分供体权重方向上目标函数几乎平坦。

### C3. Stata `ivregress` 在 Hotelling 模拟中报“equation not identified”

均衡价格满足 `pL + pR = cL + cR`。`ivregress 2sls xL1 (pL1 pR1 = cL1 cR1)` 把内生变量和工具变量放在一起检查共线性，删掉 `cR1` 后报 r(481)；但 `Z'X` 可逆，2SLS 有定义。`sp.ivreg` 正常给出估计；do-file 用 Mata 按 `ivregress, small` 的公式手算，结果与 StatsPAI 一致。

### C4. 使用提示（非缺陷）

- 公式中的 `C()` 哑变量排在其他自变量之前（`y ~ treat + C(t)` 的参数顺序为 `Intercept, C(t)[…], treat`）；与 Stata 逐项比较时需写成 `regress y i.t treat`。
- `sp.heckman` 默认 `method="twostep"`，要对应 Stata 默认的 `heckman`（ML）须显式写 `method="ml"`。
- R 的三值逻辑（`FALSE & NA` 为 `FALSE`，`TRUE | NA` 为 `TRUE`）在 pandas 中需要手写；直接比较 NaN 得 `False`，会把缺失误判为 0（第 5、9 章）。
