# StatsPAI 问题汇总：Facure《Causal Inference for the Brave and True》

- StatsPAI 版本：**1.47.0**（`.venv`），2026-12-02 测试；已对照 StatsPAI `CHANGELOG.md` 的 `[Unreleased]`，下列问题都不在其中
- 对照：Stata 18 MP；do 文件见 `books/facure-brave-and-true/stata/`
- 结果见 `books/facure-brave-and-true/parity/PARITY.md`。除下面 B 节说明的 4 项 ⚠️ 外，其余全部一致；没有发现 StatsPAI 算错的数字

按严重程度排列。A 节是行为问题，B 节是与 Stata 约定不同的地方（造成 ⚠️），C 节是 API 与性能，D 节与 StatsPAI 无关。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 9 条逐条处理完毕：6 条已修，2 条此前已修，1 条无法复现；D 节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_matching.py`、`tests/test_book_dec05_causal.py` 和 `tests/test_book_dec05_spatialfx.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A1 | 已修 | ⚠️ 行为变化。`vce="robust"` 时，在 Stata 18 拒绝的两种情形下（`exact=` 下找不到精确匹配、同组单位不足 `vce_nn` 个）`sp.match(method="nnmatch")` 也报 `DataInsufficient`，列出行标签，`.unmatched` 标出的行与 Stata `osample()` 相同。`vce="iid"` 时 ATT 2450（SE 3082.117），与 Stata 一致 |
| B1 | 此前已修 | `sp.rdrobust(rdrobust_version=...)` 可选新版本的口径。默认仍锚定 4.0.0，这是既定决定 |
| B2 | 此前已修 | 已有 `se_method="sandwich"`，docstring 写明它对应 `teffects aipw` |
| B3 | 已修 | 只改文档。`sp.dml` 的 Notes 写明 PLR 最后一步不含截距、用 HC0，`ddml` 含截距、用 HC1，并给出用保留的残差复现 `ddml` 的写法：1.2229769031877 / 0.0711848048316375，与 Stata `ddml estimate, robust` 一致到 1e-10 |
| B4 | 已修 | `sp.cate_gain_curve` 对常数结果中心化后求斜率，结果恰为 0 |
| C1 | 已修 | `sp.dml(store_oof=True)` 支持 `model="plr"` 和 `"pliv"`，`get_residuals()` 返回每折的预测与残差。`model="iivm"` 仍不支持 |
| C2 | 已修 | IV 系数顺序此前已改为 Intercept、内生、外生，并在 `MIGRATION.md` 登记。`C()` 因子项排在数值项之前是 patsy 的规则，`sp.feols` 和 Stata 都保持书写顺序。给 `MIGRATION.md` 的说明句已拟好（例如 `sales ~ price + temp + C(weekday) + cost` 给出 Intercept、weekday 哑变量、price、temp、cost，应按名字而不是位置比较系数），已写入 `MIGRATION.md` |
| C3 | 无法复现 | 33 万行、61 个虚拟变量的模拟数据上，`sp.regress` 每次 1.3 秒、`sp.ivreg` 4.3 秒，50 次模拟约 2.5 分钟与此相符，没有发现异常的慢 |
| C4 | 已修 | `sp.feols` / `sp.fepois` 接受 `vcov="twoway"`，即按前两个吸收的固定效应双向聚类，与 R fixest 0.14.0 一致到 1e-6；固定效应不足两个时报错并提示 `{"CRV1": "a + b"}` |
| D | 无需改动 | 记录备查 |

## A. 行为问题

### A1 `sp.match(exact=...)` 在 Stata 拒绝的数据上照常给出结果，也不提示（低–中）

Stata 的 `teffects nnmatch ..., ematch(age)` 要求每个单位（包括用来估计方差的对照组单位）都能找到精确匹配。trainees 数据里有一个非受训者，找不到同龄的受训者，Stata 直接报错 r(459)。StatsPAI 不报错也不警告，返回的标准误和不加 `exact` 时不同。

```python
import statspai as sp, pandas as pd
d = pd.read_csv("trainees.csv")          # Facure 的数据，见 fb_data.py
sp.match(d, y="earnings", treat="trainees", covariates=["age"],
         method="nnmatch", estimand="ATT", exact=["age"])
# ATT = 2450.0, se = 2384.50；不加 exact：ATT = 2450.0, se = 3040.78
```

```stata
teffects nnmatch (earnings age) (trainees), atet nneighbor(1) ematch(age)
* 报错 r(459)：有观测找不到精确匹配
```

疑似原因：StatsPAI 只检查处理组单位能否精确匹配，没有检查方差估计时对照组单位的同组匹配，所以 `teffects` 在这里给不出的标准误，StatsPAI 却给出了。建议与 Stata 一样报错，或者至少警告，并在 `model_info` 中列出没有精确匹配的单位。本书移植时去掉了 `ematch`，两边都不加。

## B. 与 Stata 约定不同（造成 ⚠️，数字本身没错）

### B1 `sp.rdrobust` 的最近邻标准误跟随 rdrobust 4.0.0，与 Stata rdrobust 11.1.1 不同（低，已知）

第 16 章 `ex16_5`：`sp.rdrobust(drinking, y="all", x="agecell", c=0, h=1)`。点估计相同；常规标准误与稳健标准误为 StatsPAI 2.394330 / 3.682623，与 R rdrobust 4.0.0 一致（差 1e-11），而 Stata 11.1.1 为 2.393801 / 3.673425。这与 `StatsPAI问题汇总-practical-introduction-rd-done.md` 中的 A1 是同一件事（StatsPAI main 已加 `rdrobust_version="4.1.1"` 选项，默认仍为 4.0.0）。本书未在 main 上复测。

### B2 `sp.aipw` 的标准误不考虑干扰模型的估计误差（低）

第 12 章 `ex12_1`：`sp.aipw(df, y, t, X, cross_fit=False, trim=0)` 的点估计与 `teffects aipw (y X) (t X, logit), ate` 相同（差 1e-14），标准误相对差 1.9e-4。StatsPAI 用影响函数、把倾向得分和结果模型当作已知；`teffects aipw` 用 M 估计（GMM）方差，计入了这两个模型的估计误差。建议加一个 `se_method="mestimation"`（或在文档迁移表中写明这一差异）。

### B3 `sp.dml(model="plr")` 的最后一步不含截距、用 HC0；Stata `ddml estimate, robust` 含截距、用 HC1（低）

第 22 章 `ex22_5`：线性学习器、固定 `fold_indices`（与 `ddml` 的 `foldvar()` 相同）时，两边的 θ 相同（差 4e-8），标准误 StatsPAI 0.1475474，Stata 0.1475643（相对差 1.1e-4）。原因：StatsPAI 做无截距的残差回归、HC0；`ddml` 做含截距的残差回归、HC1（n/(n−2)）。都是正确的约定，建议在 docstring 的 Stata 对照中写明。

### B4 `sp.cate_gain_curve` 在结果为常数的子样本中给出 −1e-16 而不是 0（极低）

第 23 章 `ex23_8_inc`：收入最高的 1,000–5,000 名客户全部转化，处理效应应为 0。`sp.cate_gain_curve` 的闭式斜率给出约 −1e-16，Stata `regress` 给出 0；其余 95 步相差在 1e-11 以内。只影响比较工具的相对误差，数值上无意义。可以在 `_slope` 中把 `|y − ȳ|` 全为 0 的情形直接返回 0。

## C. API 与性能

### C1 `sp.dml(store_oof=True)` 只支持 `model="irm"`（低）

`sp.dml(df, "sales", "price", X, model="plr", store_oof=True)` 报 `NotImplementedError: OOF scoring is currently implemented only for model='irm'`。书中第 22 章要画交叉拟合的残差，只能用 `cross_val_predict` 再算一遍（或读私有的 `model_info["_y_resid"]`）。建议 PLR 也返回 `y_resid` / `d_resid`。

### C2 公式项的顺序与 Stata 不同（文档）

- `sp.regress` 按 patsy 的规则把 `C()` 因子项排在数值项之前，例如 `sales ~ price + temp + C(weekday) + cost` 的系数顺序是 `C(weekday)[T.*]`、`price`、`temp`、`cost`。逐项比对时 Stata 的变量表要写成 `i.weekday price temp cost`。
- `sp.ivreg` 把内生变量放在最后，Stata `ivregress` 放在最前。

两者都不是错误，但从 Stata 迁移时容易误判为系数不一致，建议在迁移文档中写明。

### C3 大样本、多虚拟变量时 `sp.regress` / `sp.ivreg` 较慢（低）

第 8 章（Angrist–Krueger 33 万观测，约 60 个虚拟变量）中 50 次弱工具变量模拟的回归，整章脚本约 2.5 分钟。没有做精确的性能剖析，也没有与 Stata 计时比较。

### C4 `vcov="twoway"` 需要 pyfixest（极低）

`sp.feols(..., vcov="twoway")` 在没有安装 pyfixest 时报错；`vcov={"CL": "nr+year"}` 可用，结果与 `reghdfe ..., vce(cluster nr year)` 一致。

## D. 不是 StatsPAI 的问题

- **Stata `synth` 输出的权重四舍五入到小数点后三位**，`e(Y_synthetic)` 也是用四舍五入后的权重算的（第 15、30 章）。比较时两边都用四舍五入后的权重；`e(RMSPE)` 用的是未四舍五入的权重。
- **最小二乘合成控制的权重不唯一**：第 30 章只用 18 个处理前年份拟合 38 个权重，`sp.synth` 与 `synth` 的拟合误差相同（RMSPE 都是 1.59975），权重也一致。
- **R `scinference` 在加州数据上失败**：`limSolve::lsei` 报 "inequalities contradictory"，p 值与区间不可用（把结果缩放 1/100 后仍然失败），无法作为 `sp.conformal_synth` 的对照。
- **statsmodels 的 WLS 保留权重为 0 的观测**，自由度因此偏大；Stata 与 StatsPAI 都丢弃这些观测，所以书中核加权回归的标准误略小（第 16 章）。
- **linearmodels `PanelOLS` 的聚类标准误没有小样本校正**，Stata 与 StatsPAI 都有（第 14 章）。
- **Stata 的 `import delimited, asdouble` 不改变整数列的类型**，`replace price = price + 0.01` 会把它变成 float，导致有限差分只有单精度。本书的 `fbcsv.ado` 把所有数值列转为 double。
- **两个预测之差含浮点噪声**（BLAS 按行分块），会把特征相同的观测拆开，影响排序时的并列。第 19、22、26 章把预测的敏感度四舍五入到 1e-8 后再排序，两边一致。
