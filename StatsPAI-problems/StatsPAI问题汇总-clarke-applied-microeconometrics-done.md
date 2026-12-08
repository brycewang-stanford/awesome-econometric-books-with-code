# StatsPAI 问题汇总：Damian Clarke《Applied Microeconometrics》

本文件汇总用 StatsPAI 复现 Damian Clarke《Applied Microeconometrics》（MIT Press，2026）第 2–9 章，并与作者 Stata 代码在 Stata 18 MP 中的运行结果逐个数字比对时发现的问题。问题按严重程度排序。

- **StatsPAI 版本**：1.47.0（`.venv`）；已查 StatsPAI `CHANGELOG.md` 的 [Unreleased]：其中已处理 `sp.qreg` 等常数项命名（`const`/`_cons`），本文不再列出。
- **Stata 版本**：18 MP；`ivqte`、`synth`、`did_multiplegt_dyn`、`swindex`、`rwolf2`、`boottest` 用 SSC 当前版本。
- **比对方法**：`tools/compare.py books/clarke-applied-microeconometrics`，结果见 [`books/clarke-applied-microeconometrics/parity/PARITY.md`](../books/clarke-applied-microeconometrics/parity/PARITY.md)。随机数（自助法、置换、模拟数据）在 Python 中抽一次存成 `.dta`，Stata 读同一份抽样。
- **复现时间**：2026-12-03

| 编号 | 问题（一句话） | 严重程度 |
|---|---|---|
| A0 | `sp.regress(..., cluster=)` 在有共线回归元、且回归元多于聚类数时抛出 `TypeError` | 高 |
| A1 | `sp.qte(method="firpo_qte")` 把越界倾向得分截断到边界后保留，Stata `ivqte` 删除这些观测 | 高 |
| A2 | `sp.did_multiplegt_dyn` 的效应期数编号比 Stata 小 1，且 `dynamic=L` 多给一个效应 | 中 |
| A3 | `sp.synth` 的供体权重与 Stata `synth` 不同 | 中 |
| A4 | `sp.lpoly` 没有 Stata 的经验法则带宽；`epanechnikov` 核与 Stata 同名不同义 | 中 |
| A5 | `sp.rlasso` 没有 Stata 官方 `lasso, selection(plugin)` 的口径（文档未说明差别）；`sp.lasso_select(method="cv")` 在 171 个控制变量上 10 分钟内未结束 | 中 |
| B1 | 缺少函数：`lprobust`、`mtefe`（MTE）、~~`swindex`（Anderson 指数）~~（撤销：`sp.summary_index(method="anderson")` 在 1.47.0 已有）、给定 λ 的 Stata 口径 lasso | 低 |
| B2 | 接口易误用：`regress(...).vcov` 是方法、`pca(...).scores` 需要传数据、`QTEResult` 没有 `table`/`detail` | 低 |

---

## 处理结果（StatsPAI main，2026-12-05）

本报告的 8 条逐条处理完毕：4 条已修，1 条部分修复，1 条不改，1 条无需改动，1 条无法复现；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_ols.py`、`tests/test_book_dec05_causal.py`、`tests/test_book_dec05_stats.py`、`tests/test_book_dec05_mlsel.py` 和 `tests/test_book_dec05_systems.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| A0 | 已修 | 共线项被省略、又有非有限标准误时，`sp.regress(cluster=...)` 不再抛 `TypeError`，仍发 `ConvergenceWarning`。枪支数据上剔除哪些近共线列仍与 Stata 不同（`logfssl` 0.310175 对 Stata 0.310769），这是共线判断容差的问题。负责人决定（2026-12-08）：不追 Stata `_rmcoll` 的容差，近共线时剔除哪一列本来就取决于容差和列序，结果已注明被省略的列 |
| A1 | 不改 | 新增 `sp.qte(trim=0.001, trim_method="drop")`，按 `ivqte` 的规则删除越界观测，删除的行数与 `ivqte` 完全相同（0.001 时 12 行）。分位数仍差约 1%：差别来自 `ivqte` 保存的权重经过平移，用它的权重我们能逐位复现其 `e(b)`；不照搬：`ivqte` 的平移权重是其实现细节而非估计量定义，默认继续用未平移的权重，删除规则已与 `ivqte` 一致 |
| A2 | 无需改动 | 有文档的接口约定：`dynamic=k-1` 对应 Stata 的 `effects(k)`，docstring 已写明 |
| A3 | 无法复现 | 6 个非零权重与 Stata 打印的三位小数一致（最大差 0.0004），1.3e-2 是 0.0148 对四舍五入后 0.015 的相对差 |
| A4 | 已修 | 新增 `kernel="epan"`（Stata 的 epan，支撑 ±√5），`sp.lpoly` 和 `sp.kdensity` 与 Stata 一致到 1e-9；文档写明 `"epanechnikov"` 是 Stata 的 epan2。新增 `sp.lpoly(bandwidth="rot")`，与 Stata `r(bwidth)` 在 degree 1 一致到 7e-13（degree 3 为 2.5e-10）。关键是 Stata 的核常数用梯形法数值积分，网格已黑箱测定；`se_method="stata"` 的 `pwidth` 默认取 1.5 倍 ROT，与 `r(pwidth)` 一致到 1e-12。默认带宽不变 |
| A5 | 已修 | `sp.rlasso` 的 Notes 写明它与官方 `lasso, selection(plugin)` 的区别（官方 x1 0.3441，lassopack 0.3482）。`sp.lasso_select` 改用编译的坐标下降，171 个控制变量下 `method="cv"` 79 秒完成，结果与旧代码一致到 1.4e-8 |
| B1 | 部分修复 | 新增 `sp.lprobust`（网格求值、自动选带宽、`covgrid`），4 组调用与 Stata nprobust 一致到 1e-12；第 8 章 area==3 的调用 h 为 11.1904465317564，与 Stata 差约 1e-11。新增顶层名字 `sp.mte`、`sp.MTEResult`、`sp.ivmte_bounds`、`sp.IVMTEBounds`。剩下的是速度。选带宽的最近邻方差是 O(n²)，area==3 用时 245 秒，area==1 的 covgrid 情形（n = 172k）预计 30 分钟以上，没有跑完，也没有与 Stata 比 |
| B2 | 已修 | `regress(...).vcov` 等方法被当数据用时报清楚的 `TypeError`；`pca().scores()` 和 `factor().scores()` 默认用估计样本；`QTEResult` 新增 `detail` 属性 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## A0 `sp.regress(..., cluster=)` 在共线且回归元多于聚类数时崩溃（高）

**现象**：Belloni、Chernozhukov、Hansen（2014）的犯罪数据，600 个观测，50 个州（聚类），回归元为处理变量、约 336 个构造的控制变量和年份虚拟变量。部分控制变量共线。

```python
sp.regress("Dyviol ~ Dviol + " + " + ".join(controls + years), data=bl, cluster="statenum")
# statspai/core/results.py:643  _flag_nonfinite_se
#   omitted = set((self.model_info or {}).get("omitted", ()) or ())
# TypeError: unhashable type: 'dict'
```

```stata
reg Dyviol Dviol `Allviol' _year3-_year13, cluster(statenum)   // 正常运行，略去共线变量
```

**原因**：`model_info["omitted"]` 是由字典组成的列表，`_flag_nonfinite_se` 却把它当作项名集合，直接 `set(...)`。只有在出现非有限标准误时才会走到这一行（回归元多于聚类数时，聚类方差矩阵是奇异的），所以小模型上测不出来。本书改用手工 OLS 加 CR1 标准误。

**建议**：从 `omitted` 中取项名，例如 `{d["term"] for d in omitted}`，并补一个回归元多于聚类数的测试。

## A1 `sp.qte(method="firpo_qte")` 的倾向得分截断方式与 Stata `ivqte` 不同（高）

**现象**：NSW 处理组 + CPS1 对照组（16,177 个观测，13 个协变量），Firpo（2007）无条件分位数处理效应。

| 分位数 | StatsPAI | Stata `ivqte` | 按 Stata 方式手工删观测 |
|---|---:|---:|---:|
| 0.25 | −1233.9 | 4004.6 | 4040.1 |
| 0.50 | −11073.0 | −1367.3 | −1302.3 |
| 0.75 | −15471.8 | −3633.8 | −3565.8 |
| 0.80 | −13006.7 | −2863.5 | −2801.5 |

**最小复现**（`obs` 为第 8 章脚本中的样本，`xvars` 为 13 个协变量）：

```python
fq = sp.qte(obs, y="re78", treatment="treat", quantiles=[.25, .5, .75, .8],
            method="firpo_qte", controls=xvars, se="analytic")
fq.effects   # [-1233.9, -11073.0, -15471.8, -13006.7]
```

```stata
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) ///
    continuous(age age2 age3 education educ2 re74 re75 edure74) ///
    dummy(black hisp marr u74 u75) variance
* 12032 observations have been trimmed. 4145 observations are left after trimming
```

**原因**：`statspai/qte/_firpo.py::logit_pscore` 用 `np.clip(p, trim, 1-trim)` 把得分截到 [0.001, 0.999] 后**保留**全部观测。`ivqte` 的 `trim(0.001)` 则**删除**得分越界的观测，本例删掉 12,032 个。CPS 对照组中大量观测的得分接近 0，截断后它们仍以约 1 的权重留在对照组，所以 StatsPAI 的结果几乎等于原始分位数差（中位数 −11073）。

已核对：StatsPAI 的 logit 与 statsmodels 的全局 logit 相关系数为 0.99998。用同一得分、按 Stata 方式删观测后，保留 4,145 个，与 Stata 相同；`trim(0.05)` 时保留 571 个，也与 Stata 相同，前两个分位数逐位一致（647.205、1862.038）。剩下的小差异来自 `ivqte` 的加权分位数取法。

**建议**：增加 `trim=` 参数，并提供 `trim_method="drop"`（Stata `ivqte` 的做法），或至少在文档中写明是截断而不是删除。默认的截断方式在共同支撑差的数据上与 Stata 差距很大。

## A2 `sp.did_multiplegt_dyn` 的效应期数编号比 Stata 小 1（中）

**现象**：Stevenson–Wolfers 单方面离婚数据，`dynamic=15, placebo=6`。StatsPAI 的 `.detail` 中 `horizon=0` 的数值（1.2093，s.e. 3.0174）等于 Stata 的 `Effect_1`；StatsPAI 的 `horizon=l` 对应 Stata 的 `Effect_{l+1}`。StatsPAI 一共给出 16 个效应（horizon 0–15），Stata `effects(15)` 只有 `Effect_1`–`Effect_15`；StatsPAI 的 `horizon=15`（−13.4446）在 Stata 中没有对应。安慰剂部分 `horizon=-l` 等于 Stata 的 `Placebo_l`，编号一致。

```python
dc = sp.did_multiplegt_dyn(sw, "asmrs", group="stfips", time="year", treatment="post",
                           dynamic=15, placebo=6, cluster="stfips")
dc.detail   # horizon 0..15，共 16 个效应
```

```stata
did_multiplegt_dyn asmrs stfips year post, effects(15) placebo(6) cluster(stfips)
```

对齐后，15 个效应和 6 个安慰剂的点估计与标准误全部与 Stata 一致。

**建议**：效应从 1 开始编号，并让 `dynamic=L` 只返回 L 个效应，与 `effects(L)` 和 R `DIDmultiplegtDYN` 保持一致。或者把参数语义写进文档：0 起编号、包含 L。

## A3 `sp.synth` 的供体权重与 Stata `synth` 不同（中）

**现象**：Abadie、Diamond、Hainmueller（2010）加州控烟数据，预测变量为 1970–1988 年每年的 `cigsale`。供体权重最大相差 0.013。Stata 的非零权重为：3 号 0.015、4 号 0.109、18 号 0.232、20 号 0.205、21 号 0.045、33 号 0.394。`e(W_weights)` 只保留 3 位小数，舍入误差最多 0.0005，远小于 0.013。预处理期 RMSPE 一致。

```stata
synth cigsale cigsale(1970) cigsale(1971) ... cigsale(1988), trunit(3) trperiod(1989)
```

```python
sp.synth(ad, outcome="cigsale", unit="state", time="year", treated_unit=3,
         treatment_time=1989, method="classic")
```

**原因（推测）**：Stata `synth` 默认先用回归估计 V 作为起点，再做嵌套优化。`sp.synth` 的 V 优化路径不同，停在另一个近似最优点上。V 的目标函数很平坦，W 对 V 敏感。

**建议**：提供与 Stata `synth` 相同的 V 起点和优化选项（`nested`、`allopt`），或者在结果中报告所选的 V，便于比对。

## A4 `sp.lpoly` 没有 Stata 的经验法则带宽；`epanechnikov` 核与 Stata 同名不同义（中）

- Stata `lpoly` 不指定 `bwidth()` 时使用经验法则带宽：本书 RD 例子中，三角核为 0.227，`epan` 为 0.0925。`sp.lpoly` 没有这个默认值，书中 3 个用默认带宽的结果（`ex6_2_default_bw`、`ex6_2_default`、`ex6_3_sides`）无法复现。
- Stata 的 `epanechnikov`（`kdensity` 和 `lpoly` 的默认核）是单位方差版本，支撑为 ±√5；StatsPAI 的 `epanechnikov` 支撑为 ±1，相当于 Stata 的 `epan2`。同名不同义，用户照搬 Stata 带宽会得到不同的平滑结果。本书脚本用 StatsPAI 的核配 √5 倍带宽，结果逐点一致。

**建议**：`sp.lpoly` 增加 Stata 的 ROT 带宽（`bw_method="stata"`，`sp.kdensity` 已有同名参数）；增加 `kernel="epan_stata"`，或在文档中写明换算关系。

## A5 lasso：插入式惩罚的口径与 Stata 官方 `lasso` 不同，交叉验证很慢（中）

- **插入式惩罚**：Farrell（2015）PSID 样本，先去掉 4 个共线控制变量，剩 167 个。
  - 默认的 `sp.rlasso(..., post=True, control={"iteration": "lassopack"})` 选出 7 个变量：v4 v8 v9 v19 v40 v48 v163。
  - Stata `lasso linear y v3-v173, selection(plugin)` 选出 6 个：v4 v8 v9 v19 v40 v48，λ = 0.0842。
  - 改用 `post=False`，即用 lasso 残差而不是 post-lasso 残差更新惩罚载荷，结果与 Stata 完全相同。
  - `sp.rlasso` 的文档说 `"lassopack"` 迭代"follows Stata's rlasso"，指的是社区命令 lassopack，不是 Stata 官方 `lasso`；两者更新载荷的残差不同，文档没有说明。
  - **建议**：在文档中写明这一差别，或增加 `iteration="stata"`。
- **Belloni 等人的例子**（420 个候选变量，约 100 个共线）：用同样的设置，处理变量方程的 lasso 选出 8 个变量，个数与 Stata 相同，但其中 5 个是近似共线变量组中的不同成员。原因未查明，暂不认定为 StatsPAI 的问题。
- **交叉验证**：同一 Farrell 数据上，`sp.lasso_select(psid, y="y", x=controls, method="cv")` 运行 10 分钟仍未结束，本书只好跳过。

## B1 缺少的函数（低）

| Stata 命令 | 用途（本书位置） | StatsPAI |
|---|---|---|
| `lprobust` | 在 RD 断点以外外推效应（第 8 章） | 无 |
| `mtefe` | 边际处理效应（第 8 章） | 无；本书改为手工参数 MTE 加 delta 法标准误，与 Stata `margins` 一致 |
| `swindex` | Anderson（2008）加权指数（第 7 章） | `sp.summary_index(method="anderson")`（本书已改用） |
| `lasso linear ..., selection(none)` 加 `lassoselect lambda=` | 给定 λ 的 lasso（第 9 章）；本书用 scikit-learn，λ 取 Stata 网格上最接近的值，并先去掉共线变量，选出的变量与 Stata 完全相同 | 无 Stata 口径（标准化后除以 N）的固定 λ lasso；本书用 scikit-learn |
| `cate` | 条件平均处理效应（第 9 章） | Stata 19 命令，本书未比对 |

第 9 章 Belloni 等人的例子见下文“不是 StatsPAI 的问题”。

## B2 接口易误用（低）

- `sp.regress(...).vcov` 是方法，要写 `vcov()`；而 `params`、`std_errors` 是属性。写成 `np.asarray(r.vcov)` 会得到 0 维对象数组，之后在 `einsum` 处报一个难以理解的错误。
- `sp.pca(df, cols).scores` 是方法，而且必须再传一次数据：`scores(df)`。
- `sp.qte` 返回的 `QTEResult` 没有 `table`/`detail`，只有 `effects`、`se`、`quantiles` 三个数组，与其他估计量的结果对象不一致。

---

## 不是 StatsPAI 的问题

- **第 9 章 Belloni 等人的控制变量**：书中的循环写的是 `if "`var2'"=="`var1'" break`。Stata 没有用于跳出循环的 `break` 命令（应写 `continue, break`），所以这一行什么也不做，56 个有序交互项全部生成，每个乘积出现两次。本书的 Python 代码照此生成，共 420 个控制变量。
- **第 9 章含全部控制变量的回归（`ex9_3_controls_*`）**：设计矩阵近似奇异，去掉完全重复的列后条件数仍约为 3e10。Stata `regress` 略去 105 列，其中包括 4 个近似共线的收入、枪支法趋势项；按顺序检查共线性只略去 101 列。用与 Stata 完全相同的略去集合重新拟合，暴力犯罪的系数为 0.128052，Stata 为 0.128049。所以差异只在于略去了哪些近似共线的列，与数据无关。
- **第 8 章分组比例（`ex8_3_bins`）**：`egen cut` 先把变量复制为 float 型再分组，43.99999996 因此进入 44 那一组。已在 Python 中照做，现在一致。
- **第 7 章 Anderson 指数（`ex7_4_anderson*`）**：只有常数项不同。常数项是对照组均值归一化为 0 的指数在对照组的均值，精确算术下为 0（Stata 为 3e-16 / 2e-15，这里为 3e-17 / 6e-17）。处理效应系数和标准误一致到 7e-7：`swindex` 的均值、标准差、z 分数和权重存在 float 变量里，`sp.summary_index` 用 double；改用 `sp.summary_index` 后结论不变（两项仍为 ⚠️，原因只是常数项）。
- **第 3 章共同支撑（`ex3_4_support`）**：Stata 宏 `local m = r(min)` 只保留约 15 位有效数字（.0247430689632893），比 float 型倾向得分略大，所以 Stata 排除了 1 个处理组出生观测。这是 Stata 宏精度造成的，已用 Stata 验证。
- **第 8 章分位数回归（`ex8_1_qreg80`、`ex8_2_sqreg`、`ex8_2_cqte`、`ex8_2_ivqte_cond75`）**：线性规划有多个最优解。StatsPAI 系数与 Stata 系数处的检验函数目标值相同（到 1e-6），两个求解器停在不同的顶点上。
- **第 4 章 dCDH 权重（`ex4_2_dcdh_weights`）**：最后 4 个权重在精确算术下为 0，两边给出的只是各自的舍入噪声。
- **第 5 章 IV 标准误**：`ivregress` 不加 `small` 时不做小样本校正，需用 `sp.ivreg(..., small=False)`，属已知的口径差异。
- **第 4 章 dCDH 矩阵中 −1 处的 0**：书中代码把 `Effect_0` 放进矩阵，而该估计量没有 `Effect_0`，所以这一行为 0。这是书中代码的问题。
- **蒙特卡洛结果**（`boottest`、`rwolf2`、置换 p 值、拒绝率）：两边各用自己的随机数，差异都在 3 个蒙特卡洛标准误以内。
