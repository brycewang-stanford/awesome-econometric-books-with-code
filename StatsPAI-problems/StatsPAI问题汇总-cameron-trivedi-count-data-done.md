# StatsPAI 问题汇总 — Cameron & Trivedi《Regression Analysis of Count Data》（第 2 版，2013）

- 测试版本：StatsPAI **1.47.0**（仓库 `.venv`，PyPI 最新版），2026-12-08 逐条复现；对照 Stata 18 MP。
  另用 StatsPAI main（2026-12-08，commit 5f4db8efc，`PYTHONPATH=~/Documents/GitHub/StatsPAI/src`）重跑了每一条；
  `CHANGELOG.md` 的 `[Unreleased]` 已对照。下文每条注明 main 上的状态。
- 范围：作者 do-file `racd01.do` … `racd13.do`（第 6 章分为 `racd06p1`–`p4`）。脚本在
  [`books/cameron-trivedi-count-data/`](../books/cameron-trivedi-count-data/)，逐例报告见
  [`parity/PARITY.md`](../books/cameron-trivedi-count-data/parity/PARITY.md)。
- 复现数据：`read(...)` 来自 `books/cameron-trivedi-count-data/racd_data.py`（从作者主页下载
  `racd2_june072013.zip`，保留 12 个 .dta 到 `~/.cache/racd-data`）。第 3、6、8、12、13 章的模拟数据由脚本用
  NumPy（种子 10101）生成并写入同一缓存，Stata 读同一份 CSV。
- 下文的 `d`、`rt`、`swiss` 等数据框与章节脚本中的定义相同；`X` 等变量表见对应脚本。

| 编号 | 问题（一句话） | 类别 | 章节 |
|---|---|---|---|
| A1 | `sp.nls` 对 float32 列（`.dta` 读入的默认类型）直接用 float32 计算，提前停止：`AGE` 3.6815 vs Stata 3.6260（差 1.5%），无警告（main 仍为 3.6144） | 算错的数值 | 3 |
| A2 | main 回归：`sp.hurdle(robust="robust")` 在零部分完全分离时给出有限且很小的稳健标准误（`hurdle_FC3` 34.13，SE 1.02，z = 33），不再发出 1.47 有的平坦似然警告 | 算错的标准误（main） | 6 |
| A3 | `sp.regress` 1.47 不剔除严格共线的列（六个格子差之和恒为 0），系数 ±3.5e14、残差平方和 78.34 vs 77.34，N·R² 47.66 vs 48.66（main 已修） | 算错的数值 | 5 |
| B1 | `sp.zip_model` / `sp.zinb` 1.47 的稳健标准误依赖回归元的量纲（数值 Hessian 步长）：含 `agesq`（到 2500）时 `age` SE 0.020504 vs 0.020671（差 0.8%）；`agesq/100` 后与 Stata 一致（main 已修） | 算错的标准误 | 6 |
| B2 | `sp.nls` 1.47 在平坦方向上停得略早：残差平方和高 1e-8 到 1e-5，系数差最多 2.5e-3（main 已修） | 收敛 | 3, 8, 10 |
| B3 | `sp.gmm` 1.47 结果不存协方差矩阵，`sp.lincom` / `test` 拒绝多系数组合（main 已修） | 缺功能 / 不便 | 9 |
| B4 | `sp.gee` 1.47 没有 Stata `xtgee, vce(robust)` 的 G/(G−1) 因子，标准误小 0.14%（main 有 `ssc="stata"`，与 Stata 一致） | 约定差异 | 9 |
| B5 | `sp.fepois(vcov={"CRV1": "id"})` 的小样本因子 G/(G−1)·(N−1)/(N−K) 与 `xtpoisson, fe vce(robust)` 不同（SE 大 0.47%），改 `ssc=` 需要 pyfixest | 约定差异 | 9 |
| B6 | `sp.mepoisson(nAGQ=12)` 与 `xtpoisson, re normal`（12 点自适应）对数似然差 1.4e-4，最小系数相对差 1.2e-4 | 数值积分 | 9 |
| C1 | 1.47 没有 `vce(opg)`（main 有 `robust="opg"`，与 Stata 一致） | 缺功能 | 3 |
| C2 | 1.47 `sp.margins` 没有弹性 `eyex`（main 有 `slope="eyex"`，与 Stata 一致） | 缺功能 | 3 |
| C3 | `sp.fmm` 没有负二项分量（NB1、NB2）；书中第 4、6、11 章约 30 个模型无法复现 | 缺功能 | 4, 6, 11 |
| C4 | 没有用户自定义似然的极大似然（Stata `ml model lf`）：NB 二元、二元 NB、NB2-P1、Poisson 多项式均无法写 | 缺功能 | 6, 8, 11 |
| C5 | 其他缺失：`glm` 负二项固定 α、GLM 的 hat / Anscombe / 标准化残差、NB1 hurdle 与 NB 二元首段、`xtpoisson, re`（gamma）、`xtgee` NB 固定 α、`nlsur`、`mtreatreg`、`rcal` / `qvf` / `cme` | 缺功能 | 3, 5, 6, 8, 9, 10, 13 |
| C6 | 只有截距的 `sp.oprobit("y ~ 1")` 报错 "need at least one array to concatenate"（main 同） | 缺功能 / 报错 | 3, 6 |
| D1 | `sp.glm(robust="hac")` 不接受 `lags=`，只能改用 `sp.GLMRegression(...).fit(robust="hac", lags=L)`（main 同） | 不便 | 7 |
| D2 | 命名不一致：`sp.zip_model` / `sp.zinb` 用 `const`、`inflate_const`、`ln_alpha`，`sp.poisson` 用 `_cons`；`inflate=["1"]` 不被接受，只有截距的膨胀方程要写 `inflate=[]`；1.47 的 `MEGLMResult` 没有 `std_errors`（只有 `bse`，main 已有） | 不便 | 5, 6, 9 |
| 不是 StatsPAI 的问题 | Stata 18 `fmm` 默认初值停在较低的局部极大；`gmm` 数值导数使两个内生变量模型的稳健 SE 偏差 5%；`gmm` 默认收敛准则停得早；作者 do-file 的笔误；零膨胀模型的发散参数 | 记录备查 | 3, 6, 7, 9, 10 |

## 处理结果（StatsPAI main，2026-12-08）

本报告的 17 条逐条处理完毕：3 条已修，3 条部分修复，8 条此前已修，2 条不是问题，1 条未做；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec08_nls_misc.py`、`tests/test_book_dec08_count.py`、`tests/test_book_dec08_glm.py` 和 `tests/test_book_dec08_ldv.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.nls` 在入口把 float16 / float32 列升为 float64（只有可调用函数的路径受影响，公式路径原本就升）。float32 数据现在给出 float64 的答案，`AGE` 从 3.6144 变为 3.6260，等于 Stata。模拟数据上 b0 −1.5043910547，Stata `nl ..., eps(1e-12)` 为 −1.5043913149，e(rss) 160.501949487755 一致到 1e-15 |
| A2 | 部分修复（StatsPAI 495cad4e2，未发布） | zip、zinb、hurdle 的平坦似然检查现在无论 `robust=` 取什么都看模型（OIM）标准误。书中 trips 数据加 `robust` 时对 `hurdle_FC3` 重新发出警告，其余系数等于 Stata `logit` 在未分离行上的结果（x .2082881，_cons .5112268）。没修好的情形：`count_model="negbin"` 且 α 在边界时，优化器可能提前停止，模型 SE 约 2e3，低于 1e4 的阈值，不会警告 |
| A3 | 此前已修 | 主分支 `sp.regress` 剔除严格共线的列（Difference5），N·R² 48.660 |
| B1 | 此前已修 | 主分支 `sp.zip_model` 的稳健 SE 不再依赖量纲：age 0.0206712，agesq 0.0001686，_cons 0.6228479 |
| B2 | 此前已修 | 主分支 `sp.nls` 在 3.7 节的模型上 AGE 3.6260408，等于 Stata |
| B3 | 此前已修 | 主分支两步 `sp.gmm` 存协方差矩阵，`sp.lincom` 返回估计和 SE |
| B4 | 此前已修 | 主分支 `sp.gee(ssc="stata")` 带 G/(G−1)，LOGR SE 0.0619310 |
| B5 | 不是问题 | 默认是 fixest 的小样本约定，docstring 已写明。现在不装 pyfixest 也能改：`ssc={"k_adj": False, "G_adj": False}` 得 0.0807546；本轮另加了预设 `sp.ssc("xtpoisson")` |
| B6 | 不是问题 | 数值积分的近似误差。`nAGQ=30` 时 ll −5245.01265，差随积分点增加而缩小，不是实现错误 |
| C1 | 此前已修 | 主分支有 `robust="opg"`，AGE SE 0.7498656，与 Stata 一致 |
| C2 | 此前已修 | 主分支 `sp.margins(slope="eyex")`，AGE 0.429265（SE 0.554502），与 Stata 一致 |
| C3 | 未做 | 新功能（`sp.fmm` 的 NB1 / NB2 分量），留待后续一轮 |
| C4 | 此前已修 | 主分支有 `sp.mle(loglik, start, data, vce=...)`（上一轮加入，尚未发布），可以写 NB 二元、NB2-P1 等自定义似然 |
| C5 | 部分修复（StatsPAI 495cad4e2，未发布） | 本轮新增 `sp.glm(family="negative_binomial", nb_alpha=)`（固定 α），与 Stata `family(nbinomial 0.5)` 一致。主分支已有 `sp.xtpoisson`（gamma 随机效应）、`sp.tpoisson` / `sp.tnbreg` 和 Anscombe 残差。GLM hat / 标准化残差、NB1 hurdle、`gee` 的 NB α、`nlsur`、`mtreatreg`、`rcal` / `qvf` / `cme` 是新功能，留待后续 |
| C6 | 已修（StatsPAI 495cad4e2，未发布） | `sp.oprobit("y ~ 1")`、`oprobit(y=, x=[])` 和 `ologit("y ~ 1")` 只估计切点。测试数据上 `oprobit y` 的切点 −0.797776846125、−0.094137414324、1.213339622489，ll −102.811579420900，与 Stata 一致到 1e-6 |
| D1 | 已修（StatsPAI 495cad4e2，未发布） | `sp.glm` 接受 `lags=`，也接受 Stata 写法 `vce="hac nwest L"` / `"hac bartlett L"`。Poisson 4 阶与 Stata `vce(hac nwest 4)` 一致：x1 .0936223399341268 |
| D2 | 部分修复（StatsPAI 495cad4e2，未发布） | `inflate=` 和 `zero=` 接受 `["1"]`、`["Intercept"]`、`"_cons"` 或 `[]` 表示只有常数项，与 Stata `zip y x, inflate(_cons)` 一致（ll −505.421132788）。`MEGLMResult.std_errors` 主分支已有。`const` / `inflate_const` 改名要走弃用流程，留给负责人决定。负责人决定（2026-12-08）：`const` / `inflate_const` 不改名，改名要走弃用流程，而 `inflate=["_cons"]` 等写法已可用 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A. 算错的数值

1. **A1 `sp.nls` 对 float32 数据用 float32 计算，结果错而无警告。** 书中 3.7 节，`nl (DVISITS = exp({xb: $XLIST one})), vce(robust)`：
   ```python
   import numpy as np, statspai as sp
   from racd_data import read
   X = ["SEX", "AGE", "AGESQ", "INCOME", "LEVYPLUS", "FREEPOOR", "FREEREPA", "ILLNESS",
        "ACTDAYS", "HSCORE", "CHCOND1", "CHCOND2"]
   d = read("racd03data")                     # .dta 的列是 float32
   nl = sp.nls(lambda c, data: np.exp(sum(c[v] * data[v] for v in X) + c["one"]), d,
               y="DVISITS", start={**{v: 0.0 for v in X}, "one": 0.0}, vce="robust")
   nl.params["AGE"]                           # 3.68151；残差平方和 2714.375803
   d = read("racd03data").astype(float)       # 同样的数，只是换成 float64
   # 再拟合：AGE 3.62605；残差平方和 2714.371391
   ```
   Stata：`nl (DVISITS = exp({xb: $XLIST one})), vce(robust)` 给出 `AGE` 3.626041、残差平方和 2714.37139091。
   float32 下 `converged` 仍为真，没有任何警告。**main 仍存在**：float32 下 `AGE` 3.61441、残差平方和 2714.374388。
   怀疑原因：回调函数拿到的是 float32 的 `data[v]`，均值函数和雅可比都在 float32 下计算，平方和的精度只有 1e-4 左右，
   优化在精度底线处停下。建议在进入 `sp.nls` 时把数值列升为 float64（`sp.regress`、`sp.poisson` 都已这样做，
   结果与 Stata 一致）。

2. **A2（main 回归）`sp.hurdle` 的稳健标准误掩盖零部分的完全分离。** 书中 6.4 节，娱乐出行的 NB2 hurdle；
   所有 `FC3 = 1` 的 13 人都有出行：
   ```python
   rt = read("racd06data2rectrips").astype(float)
   XR = ["SO", "SKI", "I", "FC3", "C1", "C3", "C4"]
   h = sp.hurdle("TRIPS ~ " + " + ".join(XR), data=rt, count_model="negbin", robust="robust")
   h.params["hurdle_FC3"], h.std_errors["hurdle_FC3"]
   # 1.47:  63.49, 3.50e6，ConvergenceWarning "the likelihood is flat along ['hurdle_FC3'] ..."，converged=False
   # main:  34.13, 1.024，无警告，converged=True（z = 33）
   ```
   Stata：`logit DTRIPS $XLIST, vce(robust)` 提示 "FC3 != 0 predicts success perfectly"，去掉 `FC3` 和 13 个观测，
   其余系数与 StatsPAI 一致（`SO` 1.437079，SE .1130781）。main 上不加 `robust` 时仍有警告（SE 1.5e7），
   加了 `robust` 后警告消失：发散参数处得分接近 0，夹心估计的"肉"也接近 0，所以稳健 SE 很小，但这个系数并未识别。
   `sp.logit` 本身按 Stata 规则剔除 `FC3`（1.47 和 main 都对）。建议平坦似然的检查用模型（OIM）Hessian 做，
   与所报告的方差类型无关；或者 hurdle 的二元部分沿用 `sp.logit` 的完全预测规则。

3. **A3 `sp.regress` 1.47 不剔除严格共线的列。** 书中 5.3.4 节，Andrews 的卡方拟合优度检验（收购出价数据）：
   ```python
   from scipy.stats import poisson as pois
   d = read("racd05data").astype(float)
   # mu：sp.poisson 的拟合值；gof 见 ch05_model_evaluation.py
   gof = pd.DataFrame({f"Difference{j}": (y == j) - pois.pmf(j, mu) for j in range(5)})
   gof["Difference5"] = (y > 4) - pois.sf(4, mu)          # 六个差之和恒为 0
   ... # 再加 score 与 score × x
   cg = sp.regress("ones ~ -1 + " + " + ".join(...), data=gof)
   n * cg.r2      # 47.66；Difference 系数 ±3.5e14，残差平方和 78.34
   ```
   Stata：`regress ones Difference0-Difference5 score scorefor*, noconstant` 剔除 `Difference5`
   （"omitted because of collinearity"），残差平方和 77.34，N·R² = 48.66。1.47 没有警告。**main 已修好**：剔除
   `Difference5`，与 Stata 一致。

## B. 标准误、收敛与约定

1. **B1 `sp.zip_model` 稳健标准误依赖回归元量纲（main 已修）。** 书中 6.5 节，瑞士生育数据的带回归元 ZIP：
   ```python
   # swiss、XS 见 ch06_empirical_illustrations.py（age, agesq, 教育/语言/宗教虚拟变量）
   z = sp.zip_model("children ~ " + " + ".join(XS), data=swiss, inflate=XS, robust="robust")
   z.std_errors[["age", "agesq", "const"]]       # 0.020504, 0.000167, 0.618590
   swiss["agesq"] /= 100                          # 重拟合后换算回原尺度
   # age 0.020671, agesq 0.0001686, const 0.622848
   ```
   Stata：`zip children $XLIST, inflate($XLIST) vce(robust)`：`age` .0206712、`agesq` .0001686、`_cons` .6228478。
   系数一致到 3e-5，对数似然一致。膨胀方程的 `age`、`agesq`、`_cons` 标准误也差 0.5%–0.7%。同一数值 Hessian 也让
   `sp.zinb`（6.4 节出行数据）的标准误差 0.4%。**main 已修好**：不缩放也给出 Stata 的数（zinb 差 0.07%，余下来自发散参数）。

2. **B2 `sp.nls` 1.47 在平坦方向上停得略早（main 已修）。** 数据已转为 float64：
   - 3.7 节（上面 A1 的模型）：残差平方和比 Stata 高 1e-8，系数最大相对差 7.7e-4；
   - 8.9 节急诊 / 住院次数的 `nl`：残差平方和高 6e-8 / 2e-8，系数差 2.5e-3 / 2.3e-4；
   - 10.5 节 Terza 两步法（`nl (docvis = exp(...)*(private*normal({theta}+hat)/normal(hat) + ...))`）：
     残差平方和 136191.375505 vs Stata 136191.375495，`age` 0.281652 vs 0.281620，常数 −9.61745 vs −9.61627。
   **main 上三处都到达 Stata 的最小值**。

3. **B3 `sp.gmm` 1.47 不存协方差矩阵（main 已修）。** 书中 9.8 节，Chamberlain 准差分矩的两步 GMM 之后
   `lincom _b[LOGR:_cons]+_b[LOGR1:_cons]+_b[LOGR2:_cons]`：
   ```python
   g2 = sp.gmm(moments, theta0, method="twostep", W=W0, vcov="cluster", cluster=ids,
               small=False, sandwich_weight="estimation", param_names=XG)
   sp.lincom(g2, "LOGR + LOGR1 + LOGR2")
   # MethodIncompatibility: ... this result carries only standard errors ...
   ```
   `vcov()` 同样报错。脚本里用重新参数化（把和当作一个参数再估一次）绕过，结果与 Stata 的 −.95177（SE 1.44952）一致。
   **main 已修好**：`data_info["var_cov"]` 已存，`lincom` 可用。

4. **B4 `sp.gee` 没有 Stata 的 G/(G−1) 因子（main 已有选项）。** 书中 9.4、9.8 节：
   ```python
   g = sp.gee(f, data=d, id="id", time="YEAR", family="poisson", corstr="exchangeable",
              dof_correction=False, tol=1e-12, maxiter=1000)
   g.std_errors["LOGR"]      # 0.0618414
   ```
   Stata：`xtgee PAT $XLIST, family(poisson) corr(exch) vce(robust)` 给出 .0619310，即 sqrt(346/345) 倍。`xtpoisson, pa`
   同样。**main**：`ssc="stata"` 给出 0.0619310，与 Stata 一致；1.47 无此选项。

5. **B5 `sp.fepois` 的聚类小样本因子。** 9.4 节，`xtpoisson PAT $XLISTTIMEVARYING, fe vce(robust)`：
   ```python
   sp.fepois("PAT ~ " + " + ".join(XTV) + " | id", dfe, vcov={"CRV1": "id"}).std_errors["LOGR"]   # 0.0811306
   ```
   Stata：.0807547。每个系数的比都是 1.004655 = sqrt((324/323)(1619/1609))，即 fixest 的 G/(G−1)·(N−1)/(N−K)，
   而 Stata 这里不加因子。系数一致到 1e-10。想关掉因子要传 `ssc=`，但 1.47 下这需要 pyfixest（"pyfixest is required
   for high-dimensional fixed effects estimation"）。建议在文档里写明与 `xtpoisson, fe vce(robust)` 的换算。

6. **B6 `sp.mepoisson` 的 12 点求积与 Stata 略有差别。** 9.5 节，`xtpoisson PAT $XLIST, re normal`：
   `sp.mepoisson(d, "PAT", X, "id", nAGQ=12)` 对数似然 −5245.01261，Stata −5245.01275（`nrtolerance(1e-9)` 不变）；
   系数最大相对差 1.2e-4（`LOGR4` 0.012666 vs 0.0126664）。`nAGQ=30` 时 −5245.01265。影响很小，记录备查：
   两边的自适应求积中心 / 尺度取法可能不同。

## C. 缺少的功能（暂不开发，仅记录）

1. **C1 `vce(opg)`**（3.2 节 Poisson、NB2 的 OPG 标准误）：1.47 报 "Unknown robust option: 'opg'"。
   **main 已有**：`sp.poisson(..., robust="opg")` 的 `AGE` SE 0.7498656、`sp.nbreg` 1.2341801，与 Stata `vce(opg)` 一致。
2. **C2 弹性 `margins, eyex(*)`**（3.6 节）：1.47 的 `sp.margins` 没有该选项。**main 已有** `slope="eyex"`：
   `AGE` 0.429265（SE 0.554502）、`INCOME` −0.119735、`ILLNESS` 0.267707，与 Stata 一致。
3. **C3 负二项有限混合**：`sp.fmm(family="negbin")` 报 "family must be one of ['gaussian', 'logit', 'poisson']"
   （main 同）。书中第 4 章的两个 NB 混合、第 6 章 Tables 6.3–6.7 的 2/3 分量 NB1 / NB2（含约束版）及方向梯度、
   第 11 章的两分量 NB2 都因此无法复现。
4. **C4 用户自定义似然**：没有 Stata `ml model lf` 的对应物。书中作者用它写了 NB1 / NB2 二元模型（hurdle 的首段）、
   二元负二项（8.9 节）、NB2 乘平方多项式 NB2-P1 与 Poisson 多项式 PP1–PP3（11.3 节）。
5. **C5 其他缺失**（1.47 与 main 都没有）：
   - `glm, family(nbinomial a)` 的固定 α 负二项拟似然（`sp.glm` 总是估计 α）；
   - GLM 的 hat、Anscombe、标准化 / 学生化残差（`predict ..., hat | anscombe | standardized`；只有 `residuals`）；
   - NB1 的 hurdle 计数部分和 NB 二元首段（`sp.hurdle` 的首段只有 logit，计数部分只有 Poisson / NB2）；
   - 零截断 NB1（`tnbreg, dispersion(constant)`）；
   - Poisson–gamma 随机效应 `xtpoisson, re` 及其相关随机效应、动态版本（Table 9.3、9.5、9.6）；
   - `xtgee, family(nbinomial .78)`：`sp.gee` 把负二项 α 固定为 1；
   - `nlsur`（Table 8.3 的非线性 SUR）；
   - `mtreatreg`（10.5.3 节多项处理效应模型）；
   - 测量误差：回归校准 `rcal`、`qvf` 的 IV 近似、结构 ML `cme`（`sp.simex` 有 Poisson，但 Stata 端未安装 `simex`，未比对）。
6. **C6 只有截距的有序 probit 报错。** 6.1 节（及 3.7 节的思路）：
   ```python
   sp.oprobit("DVISITS ~ 1", data=d.assign(DVISITS=d.DVISITS.clip(upper=8)))
   # ValueError: need at least one array to concatenate     （main 同）
   ```
   Stata `oprobit y` 只估切点，没有问题。

## D. 不便

1. **D1 `sp.glm(robust="hac")` 不能设滞后阶。** 7.3 节需要 `vce(hac nwest 4 / 8 / 12 / 16)`；`sp.glm(..., lags=8)` 报
   "unexpected keyword argument(s): 'lags'"（main 同），固定为 ⌊4(n/100)^(2/9)⌋ = 4。类 `sp.GLMRegression(...).fit(robust="hac", lags=L)`
   可以，结果与 Stata 一致（`sp.regress` 则有 `hac_lags=`）。
2. **D2 命名与接口不一致。**
   - `sp.zip_model`、`sp.zinb` 的系数名是 `const`、`inflate_const`、`ln_alpha`，而 `sp.poisson`、`sp.nbreg`、`sp.logit`
     用 `_cons`；`sp.hurdle` 用 `hurdle_const`、`count_const`。同一书里要写多套改名。
   - 只有截距的膨胀方程：`inflate=["1"]` 报 "['1'] not found among the columns"，要写 `inflate=[]`。
   - 1.47 的 `sp.mepoisson` 结果（`MEGLMResult`）没有 `std_errors`，只有 `bse`，通用代码要分支（main 已补 `std_errors`）。

## 不是 StatsPAI 的问题（记录备查）

1. **Stata 18 `fmm` 默认初值停在较低的局部极大。** 6.4 节两分量 Poisson 混合（`fmm 2, vce(robust) difficult: poisson TRIPS $XLIST`）：
   默认初值对数似然 −938.806918；作者（Deb 的 `fmm`）报告 −938.66。StatsPAI `sp.fmm(seed=10101)` 得到 −938.660036；
   以它为初值（`from()`）Stata 停在 −938.660036，系数和稳健 SE 与 StatsPAI 一致。`startvalues(randomid / randompr, draws(30))`
   只到 −956.84 / −976.66。参照 do-file 记录了两次运行。
2. **Stata `gmm` 的数值导数使稳健 SE 偏差 5%。** 10.5.3 节两个内生变量（`private`、`medicaid`）的加性 GMM：
   `gmm (docvis - exp({xb:private medicaid $XLISTEXOG2}+{b0})), instruments(income ssiratio $XLISTEXOG2) onestep vce(robust)`
   给出 `age` SE .0703048；加上解析导数 `deriv(/xb = -exp({xb:}+{b0})) deriv(/b0 = ...)` 或改用 `ivpoisson gmm ..., additive onestep`
   都给出 .0669379，与 `sp.ivpoisson` 一致（系数两边相同）。书中 Table 10.2 用的是数值导数版。参照 do-file 用解析导数。
3. **Stata `gmm` 默认收敛准则停得早。** 9.8 节 Chamberlain 两步 GMM 默认停在离最小值约 1e-4（相对）处（`LOGR` −.92126 vs −.92135，
   J 2.56688 vs 2.56661）；加 `conv_ptol(1e-10) conv_vtol(1e-12)` 后与 StatsPAI 一致。10.5 节的两步 GMM 同样处理。
4. **作者 do-file 的笔误（照原样保留或说明）。** 3.3 节 NB2 QGPMLE 的 `gmm` 给 `AGE` 和 `AGESQ` 用了同一个参数 `{b2}`
   （13 个矩识别 12 个参数，移植保留）；7.11 节 `nl ..., initial(rho1 0.3 rho2 0.1 rho1 0.1)` 把 `rho1` 写了两次（应是 `rho3`；Stata 取后一个值，
   实际初值为 rho1 0.1、rho2 0.1、rho3 0，移植照此设置；初值不影响收敛点）。
5. **零膨胀 / 截断模型的发散参数。** 6.4 节 ZIP 的 `inflate_FC3`、ZINB 的 `inflate_SO`、`inflate_SKI`、`inflate_FC3`、`inflate__cons`、
   只有截距的 ZINB 的 `inflate__cons` 在两边都跑向 ±∞（似然平坦），停点随算法而异；6.5 节瑞士生育的正计数欠离散，
   `tnbreg` 的 ln α 跑向 −∞，Stata 报 "not concave"（加 `iterate(50)`）。这些参数不比对，只比对其余参数和对数似然（一致）。
6. **hurdle 计数部分的稳健 SE 约定。** 6.4 节 Stata 对 242 个正计数单独跑 `tnbreg, vce(robust)`，因子 242/241；
   `sp.hurdle` 两部分一起估计，用全部 659 个观测的 659/658，稳健 SE 小 0.13%。这是联合估计与分开估计的约定差别，不是错误。
