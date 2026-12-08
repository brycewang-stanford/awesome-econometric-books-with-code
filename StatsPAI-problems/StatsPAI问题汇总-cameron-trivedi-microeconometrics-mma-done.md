# StatsPAI 问题汇总：Cameron & Trivedi《Microeconometrics: Methods and Applications》（2005）

本文件汇总用 StatsPAI 复现 Cameron & Trivedi《Microeconometrics: Methods and Applications》（MMA，2005），并与 Stata 18 MP 逐个数字比对时发现的问题，按严重程度排序。

- **StatsPAI 版本**：1.47.0（仓库 `.venv`）；已对照 StatsPAI `CHANGELOG.md` 的 `[Unreleased]` 一节，已修的问题单独注明。
- **Stata 版本**：18 MP。
- **比对方法**：`tools/compare.py`，相对误差不超过 1e-4 记为一致（✅），不超过 1e-2 记为 ⚠️。
- **随机数**：bootstrap 重抽样、蒙特卡洛和多重插补的随机数由 `mma_sim.py` / 章节脚本用固定种子生成，两边读同一份文件。
- **复现时间**：2026-12-03
- **比对结果**：第 4–27 章共 508 个结果，497 个完全一致，9 个相差在 1e-2 以内（全部是约定差异：C4、C7 和 E 节的两项），2 个不一致（A2，`lpoly` 均匀核边界）。
- **代码与数据**：[cameron.econ.ucdavis.edu/mmabook](https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html)（`mma10252005.zip`，第 26–27 章另行下载）

## 处理结果（StatsPAI main，2026-12-05）

本报告的 18 条逐条处理完毕：14 条已修，1 条不改（2026-12-08 决定），3 条无需改动；D、E 两节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_stats.py`、`tests/test_book_dec05_ldv.py`、`tests/test_book_dec05_count.py`、`tests/test_book_dec05_panel.py`、`tests/test_book_dec05_mlsel.py` 和 `tests/test_book_dec05_spatialfx.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | `sp.probit` / `sp.logit` / `sp.cloglog` 确认完全或准完全分离时，`model_info["converged"]` 为 `False`，并新增 `model_info["separation"]` 记录判定，Monte Carlo 循环不必再捕获告警。默认仍是告警，不报错 |
| A2 | 已修 | `sp.lpoly` 和 `sp.kdensity` 的 uniform 核改用 \|u\| < 1，与 Stata 的 rectangle 核一致：lpoly 1.145 / .394 / 2.506666666666667，kdensity .125 / .1041666 / .0625 |
| A3 | 已修 | 新增 `CoxResult.baseline_hazard(survival="kp")`，等于 Stata `stcox, breslow` 后 `predict, basesurv`，t = 4 时 .739080121966124，一致到 1e-6。默认仍是 exp(−H0) |
| B1 | 已修 | `sp.survreg(frailty="invgaussian")` 适用于各分布，AFT 和 PH 口径都可以。书中数据（ema1996，41 个回归元，`streg ... d(weibull) frailty(invgauss) robust`）的 ll 为 −2616.321601542143，与 Stata 相同；ln_p .5611666806、ln_the 1.8526957859 及其 SE 与 Stata 一致到约 1e-10。拟合会从两个起点出发取较好的一个，避开报告里提到的局部极大值。这个拟合约需 35 秒 |
| B2 | 已修 | 新增 `sp.xtpoisson`（gamma 随机效应 Poisson）。不加和加 `exposure()` 两种设定下，系数、SE、ll、alpha 和 chibar2 检验统计量与 Stata `xtpoisson, re` 相对差都小于 1e-7 |
| B3 | 已修 | `sp.survreg` 新增 `dist="gompertz"`（只有 PH 口径）和 `metric="ph"`。书中 `streg $xlist, nohr robust dist(gompertz)` 的 ll −2700.6049751544、gamma .00265803454（SE .00677591396）与 Stata 一致到 1e-10。PH 口径也能加脆弱项，Weibull PH 加 gamma 脆弱项的 ln_p .38398893334 与 Stata 相同 |
| B4 | 已修 | `kaplan_meier` 的表新增 `cumhaz` 和 `cumhaz_se`（Aalen 方差），等于 Stata `sts generate na` / `se(na)`，t = 4 时 .361270692926781 和 .105202242501065 |
| B5 | 已修 | 此前已加 `sp.nls(weights=)`。新增 `sp.mle`，用户给出逐观测的对数似然，方差可取 oim、opg、robust、cluster，与 Stata `mlexp` 一致到 1e-6；Weibull 例子与 `streg, dist(weibull) nohr` 一致 |
| B6 | 已修 | 新增 `sp.lowess`。Stata 口径与 Stata `lowess` 一致到 1e-14，含 bwidth、mean、noweight、adjust、logit 和 x 有并列的情形；R 口径与 R `lowess` 一致到 2e-15。k 近邻滑动平均用 `mean=True, noweight=True`，与书中做法相同 |
| C0 | 已修 | 只改文档。`sp.fepois(ssc={"k_adj": False})` 即 Stata `xtpoisson, fe` 的口径，se(x1) .060388551322663 一致到 1e-9（需 `iwls_tol=1e-12`）。`sp.feols` / `sp.fepois` 的 docstring 现在列出 `ssc=` 的各个键和与 Stata 命令的对应关系 |
| C7 | 已修 | `sp.gee` 新增可选的 `ssc="stata"`，把稳健协方差乘以 G/(G−1)，se(black) 0.048798273508 与 Stata `xtgee, vce(robust)` 一致。默认仍按 geepack，docstring 不再称默认是 Stata 的 |
| C8 | 不改（2026-12-08 决定） | `sp.panel(method="be")` 已有 `model_info["n_rows"]` 和 `model_info["n_groups"]`。`nobs` 仍是组数，这是模块文档里的既定设计。是否改成 Stata `e(N)` 的口径，需要负责人决定。负责人决定（2026-12-08）：`nobs` 保持个体数，与 R plm 2.6.7 的 `nobs()` 相同（Grunfeld 给 10 而不是 200）；Stata `e(N)` 的行数在 `model_info["n_rows"]` |
| C1 | 无需改动 | 有文档的选项：`variables="fitted", version="normal"` 即 Stata 默认，输出抬头写明所用版本 |
| C2 | 无需改动 | 有文档的约定，与 R `coxph` 一致；`ssc="stata"` 与 `stcox, vce(robust)` 一致 |
| C3 | 已修 | 只改文档。S(t) = 0 处 log-log 置信限没有定义，结果为 NaN，docstring 已写明 |
| C4 | 已修 | 只改文档。Notes 写明标准差用 N−1 作除数，与 Stata `zip, vuong` 和 `pscl::vuong` 相同，用 N 作除数时差 √(N/(N−1)) |
| C5 | 已修 | `sp.mlogit`（以及 `sp.ologit`、`sp.oprobit`）可以拟合两类别结果，与 logit 一致到 1e-8 |
| C6 | 无需改动 | 有意的设计：工作相关矩阵非正定时拒绝估计，Stata 此时也报不收敛，没有可用的结果 |
| D、E | 无需改动 | 此前已修的项，以及 Stata 一侧、书中程序和数据的问题 |

## A. 静默给出错误结果

### A1. `sp.probit` 在完全分离的数据上报告"已收敛"，返回有限的系数

- **章节**：第 7 章（蒙特卡洛、bootstrap 中的小样本 probit，N = 40）。
- **最小复现**：
  ```python
  import numpy as np, pandas as pd, statspai as sp
  x = np.arange(1, 41) / 5.0
  d = pd.DataFrame({"x": x, "y": (x > 3.5) * 1.0})
  r = sp.probit("y ~ x", data=d)
  r.params            # Intercept -205.603, x 58.744
  r.model_info["converged"]   # True
  ```
- **Stata**：`probit y x` → `outcome = x > 3.4 predicts data perfectly`，`r(2000)`，不给出估计。
- **影响**：蒙特卡洛和 bootstrap 中，分离样本的系数会被当作正常结果计入，均值、标准差全部被污染，且没有任何警告。本书第 7 章的 do 文件依赖 Stata 报错（`capture` 后记缺失），Python 版必须自己检测分离。
- **可能原因**：`perfect_prediction` 只检查指示变量（0/1 回归元）把结果完全分开的情形，不检查连续回归元的线性分离；牛顿迭代在似然趋于 0 时步长变小，被判为收敛。建议在拟合后检查 max|xβ| 或拟合概率是否都贴近 0/1，并报错或至少警告。

### A2. `sp.lpoly(kernel="uniform")` 的窗口包含 |z| = 1，文档却说与 Stata `lpoly` 一致

- **章节**：第 9 章（`mma09p3kernels.do`，矩形核局部常数、局部线性回归），2 个 ❌。
- **最小复现**：
  ```python
  x = np.arange(1, 101.); d = pd.DataFrame({"x": x, "y": x ** 2})
  sp.lpoly(d, y="y", x="x", kernel="uniform", bandwidth=12, degree=0,
           grid=np.array([10.0]), ci=False).fitted     # [172.5]
  ```
- **Stata**：`lpoly y x, kernel(rectangle) bwidth(12) degree(0) at(g) gen(fh)` → `157.666667`（x = 1…21 的均值）；StatsPAI 把 x = 22（|z| = 1）也放进窗口，得 172.5。
- **影响**：x 取整数或有结点（ties）时，只要窗口边界正好落在数据点上，结果就不同；书中 x = 1…100、h = 12 正是这种情况。
- **可能原因**：均匀核写成 `|z| <= 1`，Stata 的 rectangle 核是 `|z| < 1`。建议改为开区间，或在文档中注明两者的差别。

### A3. `CoxResult.baseline_hazard()` 的基线生存函数是 exp(−H0)，不是 Stata `stcox, basesurv()` 的 Kalbfleisch–Prentice 估计

- **章节**：第 19 章（竞争风险，三种失业结局的 Cox 模型）。
- **复现**：`sp.cox(..., ties="breslow")` 后 `baseline_hazard()["baseline_survival"]`，与 Stata `stcox ..., basesurv(s0)` 比较。
- **数字**：风险 1，t = 28：Stata 0.63617，StatsPAI 0.64850。累积基线风险（`basechazard`）两边一致。
- **影响**：docstring 写的是"与 Stata 一致"，但只有累积风险一致，生存函数不一致；依赖它画生存曲线或做预测会有偏差（t 越大越明显）。
- **处理**：脚本里用 brentq 逐个失败时点解 Kalbfleisch–Prentice 的 α_j，结果与 Stata 完全一致。建议增加 `method="kalbfleisch-prentice"` 选项，或在文档中写明是 exp(−H0)。

## B. 缺少的功能（脚本中手写实现，结果与 Stata 一致）

| 编号 | 缺少的功能 | Stata 命令 | 章节 | 脚本中的替代 |
|---|---|---|---|---|
| B1 | inverse-Gaussian frailty | `streg, frailty(invgauss)` | 18、19 | `mma_duration.ph_ml`：解析得分 + 数值 Hessian + 夹心，与 Stata 完全一致。注意：从 ln θ = 0 出发的牛顿法会停在局部极大值（log L −2650.48，Stata −2616.32），先用 BFGS 即可 |
| B2 | gamma 随机效应 Poisson | `xtpoisson, re` | 23、24 | `mma_panel.xtpoisson_re`：闭式似然 + BFGS + 观测信息矩阵，完全一致（`xtpoisson, fe` 用 `sp.fepois(vcov="iid")` 即可，完全一致） |
| B3 | `sp.survreg` 没有 Gompertz 分布，也没有比例风险（PH）参数化 | `streg, dist(gompertz)`；`streg, dist(weibull)` 默认 PH | 5、17 | Gompertz 手写牛顿法；Weibull / 指数用 AFT 结果按 delta 法换算成 PH 形式，完全一致 |
| B4 | Nelson–Aalen 累积风险 | `sts gen na`、`sts list, na` | 17 | 由 `kaplan_meier().survival_table` 的 `n_event / n_risk` 累加，SE = sqrt(Σ d/n²)，完全一致 |
| B5 | `sp.nls` 不支持权重；没有通用的用户自定义似然（`ml`） | `nl ... [aweight=]`、`ml model` | 5 | 权重用 sqrt(w) 变换；`nlsbyml` 的标准误手算 |
| B6 | 没有 lowess 和 k 近邻滑动平均 | `lowess`、`knnreg` | 9 | 书中图 9.4–9.6 未复现 |

## C. 默认设置或约定与 Stata 不同（非错误，文档已说明或应说明）

### C0. `sp.fepois(vcov="iid")` 的方差带 fixest 的小样本调整 (n−1)/(n−K)，K 包含固定效应个数；没有关掉的办法

- **章节**：第 23、24 章（`xtpoisson, fe`）。
- **最小复现**（专利数据，346 家企业 × 5 年，去掉专利全为 0 的 22 家后 n = 1620）：
  ```python
  sp.fepois("PAT ~ LOGR | id", pat, vcov="iid").std_errors["LOGR"]          # 0.0363968
  pos = pat[pat.groupby("id").PAT.transform("sum") > 0]
  sp.poisson("PAT ~ LOGR + C(id)", data=pos).std_errors["LOGR"]           # 0.0325518
  ```
- **Stata**：`xtpoisson PAT LOGR, fe` → 0.0325518（与哑变量 Poisson 完全一致）。系数两边都是 −0.0377642。
- **差异**：0.0363968 / 0.0325518 = 1.1181 = sqrt(1619/1295)，即 (n−1)/(n−K)，K = 1 + 323 个固定效应。组多、每组观测少时差异很大（这里 11.8%）。
- **可能原因**：沿用 R `fixest` 的 `ssc(adj = TRUE, fixef.K = "nested")` 默认；`ssc=` 参数只接受 pyfixest 对象，原生后端（未安装 pyfixest 时）直接拒绝，用户无法得到 Stata `xtpoisson, fe` / 条件似然的标准误。建议提供 `ssc="stata"` 或 `fixef_k="none"` 之类的选项，并在文档中注明 iid 方差包含此调整。
- **处理**：脚本中改用带哑变量的 `sp.poisson`（与 Stata 完全一致）；bootstrap 中只用 `sp.fepois` 的系数。

| 编号 | 问题 | 章节 | 说明 |
|---|---|---|---|
| C7 | `sp.gee(vce="robust")` 没有 Stata `xtgee, vce(robust)` 的 G/(G−1) 因子，而 docstring 说它就是 Stata 的 `vce(robust)` | 21、23 | 标准误差 sqrt(G/(G−1))：G = 532 时 1.00094（3 个 ⚠️），G = 346 时 1.00145（2 个 ⚠️）。例：第 23 章 PA Poisson 的 `LOGR` 稳健标准误 StatsPAI 0.0325964，Stata 0.0326436。`dof_correction=True` 改变的是矩估计的除数，会连系数一起改变，不能代替 |
| C8 | `sp.panel(method="be").nobs` 返回个体数（532），Stata `xtreg, be` 的 `e(N)` 是观测数（5320，`e(N_g)` 才是 532） | 21 | 系数和标准误完全一致，只是 N 的口径不同 |
| C1 | `sp.estat(res, "hettest")` 默认用全部回归元、Koenker NR² 版本 | 4、16 | Stata `estat hettest` 默认用拟合值、正态版本；设 `variables="fitted", version="normal"` 后完全一致 |
| C2 | `sp.cox(robust=...)` 默认不乘 N/(N−1) | 17、19 | 与 R `coxph` 一致；`ssc="stata"` 后与 `stcox, vce(robust)` 完全一致（MUS 汇总的 B9 已记录） |
| C3 | `kaplan_meier` 在 S(t) = 0 处置信限为 NaN | 17 | Stata `sts gen lb() ub()` 沿用前一个值；脚本中前向填充 |
| C4 | `sp.vuong` 的方差除以 N − 1 | 8 | 书和 Vuong (1989) 除以 N，统计量差 sqrt(N/(N−1)) = 1.005（N = 100），1 个 ⚠️ |
| C5 | `sp.mlogit` 拒绝只有两个类别的因变量 | 15 | Stata `mlogit` 接受（等同 logit）；脚本中直接用 `sp.logit` |
| C6 | `sp.gee(corstr="unstructured")` 在工作相关矩阵非正定时拒绝估计 | 21 | Stata `xtgee, corr(unstructured)` 给出系数，同时报 `convergence not achieved`（rc 430）；两边都没有可用的结果，表 21.4 的这一列未比较 |

## D. `[Unreleased]` 中已修复或已改动

- **IV 系数顺序**（第 4 章）：1.47.0 的 `sp.ivreg` 把内生变量排在外生变量之后，与 Stata 相反（只影响按位置比较）。`[Unreleased]` 已改为 Intercept、内生、外生。
- **常数项名称**：1.47.0 中 `sp.poisson`、`sp.nbreg` 的常数项叫 `_cons`，`sp.panel` 叫 `const`，`sp.regress` 叫 `Intercept`。`[Unreleased]` 统一为 `Intercept`（旧名到 1.49 前仍可用）。本书脚本用 `mmafit.coefs` 读取常数项，两个版本都能运行。

## E. 不是 StatsPAI 的问题

- **`sp.mepoisson(nAGQ=12)` 与 Stata `mepoisson, intpoints(12)` 差 2e-4**（第 23 章，2 个 ⚠️）：对数似然 −5554.01604 vs −5554.01515，差异来自两者不同的自适应求积规则。用 Stata 自己的似然在 StatsPAI 的估计值处求值得 −5554.0151420，高于 Stata 自己的最大值 −5554.0151440：系数差异是 Stata 在平坦似然上提前停止所致。
- **Stata `xtpoisson, re normal` 在专利数据上失败**（第 23 章，"initial values not feasible"）。改用 `mepoisson PAT LOGR || id:, intpoints(12)`，与 `sp.mepoisson(nAGQ=12)` 比较。
- **第 25 章倾向得分 logit 中 RE75SQ 的系数相差 2e-4**（1 个 ⚠️）：该回归元是美元收入的平方（系数约 1.6e-10），尺度很差，两个优化器停在略微不同的点；其余系数一致到 3e-6，匹配结果全部一致。
- **书中 Becker–Ichino 的 `attnd` / `attr` / `attk` 随机打破结点、并用 bootstrap 求标准误**，两边无法逐数比较。改用确定性的 `teffects psmatch`（`sp.match`）和 `psmatch2`（`sp.psmatch2`），全部一致。
- **第 21、23、24 章 Stata 8 程序 `bootstrap, cluster()` 的旧语义**：重复抽中的个体被合成一个面板。本复现用 `idcluster` 语义（抽中两次即两个面板），两边相同。
- **第 26 章作者注明其程序结果与书中表 26.1 不同**（作者认为书中数字有误）；本复现与作者的程序一致，不与书中表格比较。
- **第 27 章完整数据（未缺失）那一列**：作者只公开了带缺失值的数据，完整数据由 Stata `drawnorm` 生成，无法在 Python 中复现，故不比较。
