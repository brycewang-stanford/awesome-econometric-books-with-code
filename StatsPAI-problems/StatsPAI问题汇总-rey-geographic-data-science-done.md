# StatsPAI 问题汇总 — Rey, Arribas-Bel & Wolf《Geographic Data Science with Python》

- 原书：<https://geographicdata.science/book/>（代码用 geopandas、libpysal、esda、spreg、inequality、scikit-learn）。
- 本仓库：[`books/rey-geographic-data-science`](../books/rey-geographic-data-science/)，第 4、6、7、9、10、11、12 章与 Stata 比对，第 8 章只运行。
- 测试版本：StatsPAI **1.47.0**（2026-12-03 核对过 StatsPAI 仓库 CHANGELOG `[Unreleased]`，下面的问题都还没有修），对照 Stata 18 MP。
- 比对方法：W 由 Python 构造一次，以边列表写入缓存，Stata 读入同一个 W（Mata 稠密矩阵 / `spmatrix spfrommata`）；所以两边的差别只来自估计量本身。
- 结果：**41 项中 29 项完全一致，1 项置换 p 值在蒙特卡洛误差内，4 项 ⚠️（约定或自由度不同，≤ 3e-3），7 项 ❌**，见 [`PARITY.md`](../books/rey-geographic-data-science/parity/PARITY.md)。
  7 个 ❌ 全部来自下表第 1–3 条。

## 处理结果（StatsPAI main，2026-12-05）

本报告的 9 条逐条处理完毕：7 条已修，2 条此前已修；末节记为无需改动。修复在 StatsPAI main 上，随 1.47.0 之后的下一个版本发布。测试在 `tests/test_book_dec05_spatialfx.py` 和 `tests/test_book_dec05_stats.py`。

| 编号 | 结果 | 说明 |
|---|---|---|
| 1 | 已修 | ⚠️ correctness fix。`sp.sar` / `sp.sem` 在 n ≤ 5000 时用完整的复特征值算对数行列式，n > 5000 时用精确的稀疏 LU，随机近似只在内存不足时兜底并告警；大样本的方差用精确迹和完整信息矩阵。300 个单位的数据上 SAR rho 0.50236904（se 0.0489442）、SEM lambda 0.59605032，与 Stata `spregress, ml` 一致；Airbnb 数据 rho 0.36207、se 0.013163，与 Stata 一致。代价是 Airbnb 规模的拟合每次约 20 秒 |
| 2 | 此前已修 | 新增可选的 `sp.sem_gmm(method="gs2sls", robust="het")`，λ 有标准误；默认 `method="kp"` 的行为已在文档中写明 |
| 3 | 已修 | `sp.getis_ord_g` 的方差、z 和正态 p 值改用 Getis–Ord 解析的随机化方差，不再依赖种子，`permutations=0` 时也不是 NaN；置换矩移到 `extras`。V 5.085934012441333e-07、z 3.18109582，与 R spdep `globalG.test` 一致到 1e-10 |
| 4 | 此前已修 | `sp.sar_gmm` 已有 `sig2n_k=`，`sig2n_k=False` 即除以 n。默认仍是 n − k |
| 5 | 已修 | `sp.getis_ord_local` 新增 `G`（比值本身）、`EG` 和 `VG` 键，Gi 的值与 spdep `localG(return_internals=TRUE)` 一致。`Gs` 仍是 z 值，现有测试依赖它，docstring 已写明；负责人决定（2026-12-08）：`Gs` 保持 z 值不改名，esda 的比值在新增的 `G` 键里 |
| 6 | 已修 | `sp.inequality_index(index="gini")` 新增 `gini="population"`（plug-in），默认 `"corrected"` 不变，docstring 写明 n/(n−1) 的关系；两者都与 R `ineq::Gini` 一致 |
| 7 | 已修 | `sp.queen_weights` / `sp.rook_weights` 除 GeoDataFrame / GeoSeries 外，还接受逐单位的 shapely 多边形、坐标环数组或嵌套列表，不需要 geopandas。3×3 网格中心单位有 8 个 queen 邻居、4 个 rook 邻居 |
| 8 | 已修 | 新增 `sp.spatial_gini`，确定性部分与 PySAL `Gini_Spatial` 一致到约 1e-15。6×6 rook 格点上 g 0.09987318502918942，wcg 9637.530999999988，polarization 2.7127402143084582；非对称 kNN 权重下也一致 |
| 9 | 已修 | 新增 `sp.centrography`（平均中心、Manhattan 与欧氏中位数、标准距离、标准差椭圆）、`sp.quadrat_test` 和 `sp.ripley`（G / F / K / L 加 CSR 包络），与 pointpats 2.6.0 一致到约 1e-11，例如标准距离 404.67516823551426，3×3 样方 chi2 55.6。欧氏中位数的总距离比 pointpats 的 BFGS 解还小约 2e-7。书中没用到的 MBR、凸包、最小外接圆、alpha shape、DBSCAN 没有移植 |
| 不是 StatsPAI 的问题 | 无需改动 | 记录备查 |

## 总览（按严重程度）

| # | 问题 | 类型 | 章 |
|:-:|---|---|:-:|
| 1 | `sp.sar` / `sp.sem`（ML）的对数行列式：n ≤ 5000 时只用 W 特征值的**实部**，n > 5000 时**静默**改用随机近似，而且大样本路径没有信息矩阵标准误；ρ 的标准误小 12 倍 | 结果错误 ❌ | 11 |
| 2 | `sp.sem_gmm(robust="het")` 的 λ 用的是 Kelejian–Prucha (1999) 同方差矩条件、OLS 残差、一步；不是文档所说的 Arraiz et al. (2010) / `spreg.GM_Error_Het`；λ 也没有标准误 | 结果错误 ❌ | 11 |
| 3 | `sp.getis_ord_g` 的 `variance` / `z_score` / `p_norm` 是置换样本的方差，不是 Getis–Ord (1992) 解析方差；`permutations=0` 时全是 NaN | 结果不一致 ❌ | 6 |
| 4 | `sp.sar_gmm` 的 σ² 除以 n − k（没有 `sig2n_k` 选项），Stata `spregress, gs2sls` 和 `spreg.GM_Lag` 默认除以 n | 默认值 ⚠️ | 11 |
| 5 | `sp.getis_ord_local` 返回的 `"Gs"` 其实是 z 值（与 `"z"` 相同），拿不到 G_i 本身；esda 的 `Gs` 是比值 | 命名 / 缺功能 | 7 |
| 6 | `sp.inequality_index("gini")` 只给偏差校正 Gini（× n/(n−1)），没有选项给出 plug-in Gini（inequality 包、Stata `ineqdeco`、原书的定义） | 缺选项 ⚠️ | 9 |
| 7 | `sp.queen_weights` / `sp.rook_weights` 只接受 GeoDataFrame，没有 geopandas 就无法由多边形坐标建邻接矩阵 | 缺功能 | 4 |
| 8 | 没有空间 Gini（Rey & Smith 2013，`inequality.gini.Gini_Spatial`） | 缺功能 | 9 |
| 9 | 没有点模式分析函数（中心性、样方检验、Ripley G/K/L） | 缺功能 | 8 |

---

## 1. `sp.sar` / `sp.sem` 的最大似然：对数行列式不精确，大样本标准误错误（严重）

**原书 / Stata：** 第 11 章 Airbnb 数据（n = 6110，20 近邻、行标准化）。

```stata
spregress log_price `vars', ml dvarlag(Wr)     // ρ = .36207, se(ρ) = .01316, se(_cons) = .06514
spregress log_price `vars', ml errorlag(Wr)    // λ = .64142, se(λ) = .02017
```

**StatsPAI：**

```python
m9 = sp.sar(knn, data=db, formula="log_price ~ ...", row_normalize=True)
# rho = 0.36232, se(rho) = 0.00112, se(const) = 0.01516
m10 = sp.sem(knn, data=db, formula="log_price ~ ...", row_normalize=True)
# lambda = 0.64321, se(lambda) = 0.02098
```

用稀疏 LU 精确计算 log|I − ρW| 再最大化集中似然，得到 ρ = 0.362070、λ = 0.641419，与 Stata 一致到 1e-7。
所以 Stata 是精确的最大似然估计，StatsPAI 不是。

**最小复现**（随机点、10 近邻、真值 ρ = 0.4；`exact` 由稀疏 LU 计算）：

```python
import numpy as np, pandas as pd, statspai as sp
from scipy import sparse
from scipy.sparse.linalg import splu, spsolve
from scipy.optimize import minimize_scalar
for n in (4900, 6000):
    rng = np.random.default_rng(0)
    xy = rng.random((n, 2)); w = sp.knn_weights(xy, k=10)
    W = sparse.csr_matrix(w.sparse.toarray() / 10)
    x = rng.normal(size=n)
    y = spsolve((sparse.identity(n) - 0.4 * W).tocsc(), 1 + x + rng.normal(size=n))
    m = sp.sar(w, data=pd.DataFrame({"y": y, "x": x}), formula="y ~ x")
    X = np.column_stack([np.ones(n), x]); P = np.linalg.pinv(X); Wy = W @ y
    I = sparse.identity(n, format="csc")
    def nll(r):
        e = (y - r * Wy) - X @ (P @ (y - r * Wy))
        return -(np.log(np.abs(splu((I - r * W).tocsc()).U.diagonal())).sum() - n / 2 * np.log(e @ e / n))
    print(n, m.params["rho"], m.std_errors["rho"],
          minimize_scalar(nll, bounds=(0, .9), method="bounded", options={"xatol": 1e-10}).x)
# 4900  sp.sar ρ = 0.366358  se 0.02058  | 精确 ρ = 0.366961
# 6000  sp.sar ρ = 0.382159  se 0.00703  | 精确 ρ = 0.381917
```

**可能原因：**

- `_EXACT_LOGDET_MAX_N = 5000`。n ≤ 5000 时，`_eigvals_for_bounds` 返回 `np.real(np.linalg.eigvals(W))`，对数行列式再用这些实部计算 `sum(log|1 − ρ·Re λ|)`。
  kNN 权重不对称，特征值是复数，只取实部，对数行列式就错了，偏差约 6e-4。正确的是 `sum(log|1 − ρλ|)`，λ 取复数。
- n > 5000 时改用 `log_det_approx`（Barry–Pace，100 次抽样、40 阶），不给任何警告。
  大样本路径也没有信息矩阵标准误。ρ 和常数项的标准误明显偏小（ρ：0.0011 对 0.0132；常数：0.0152 对 0.0651），看起来是把 ρ 当成已知、或只用了集中似然的数值 Hessian；CHANGELOG 说这正是 1.39 修过的问题，在小样本路径上修好了。
- **建议：** 对数行列式用稀疏 LU（`splu(I − ρW)`，取 U 对角线），对 n 在几万以内都又快又精确。信息矩阵中的 tr(G)、tr(G'G)、tr(GG) 可以用 LU 求解或精确迹计算；如果仍保留近似，应当给出警告，并在 `model_info` 中注明。

---

## 2. `sp.sem_gmm(robust="het")` 不是异方差稳健的 GMM 空间误差模型（严重）

**Stata：**

```stata
spregress log_price `vars', gs2sls errorlag(Wr) heteroskedastic   // λ = .64355
spregress log_price `vars', gs2sls errorlag(Wr)                   // λ = .63972
```

**StatsPAI：**

```python
m7 = sp.sem_gmm(knn, data=db, formula="log_price ~ ...", row_normalize=True, robust="het")
# λ = 0.56467，λ 的 se = NaN；系数与 Stata 最多差 1.7e-2（相对），标准误差 2e-3
```

**原因**（看源码可以确认）：

- λ 由 Kelejian–Prucha (1999) 的三个同方差矩条件（含 σ²）在 OLS 残差上做一步非加权最小化得到，再做一次 FGLS；`robust="het"` 只把 β 的协方差改成 HC0 夹心。
- docstring 写的是 “Arraiz et al. 2010 / `spreg.GM_Error_Het`”。但 Arraiz 等人用的是去掉 σ² 的异方差稳健矩条件，在 GS2SLS（FGLS）残差上做第二步、并用最优权重矩阵；Stata 的 `heteroskedastic` 也是如此。
  在异方差下，KP1999 的 λ 不一致；本例中 λ 比 Stata 同方差版本（0.6397）和异方差版本（0.6435）都小 0.08。
- **建议：** 实现 Arraiz et al. (2010) 的两步估计（`spreg.GM_Error_Het` 的 step 1b → 2a → 2b），并给出 λ 的标准误；至少不要在 docstring 中声称与 `GM_Error_Het` 一致。

---

## 3. `sp.getis_ord_g` 报告的方差是置换方差（中等）

**最小复现**（第 6 章，Brexit，二值距离带 W，n = 380）：

```python
gao = sp.getis_ord_g(db["Pct_Leave"].to_numpy(), w_db, permutations=999, seed=12345)
gao.value, gao.expectation        # 0.4340299, 0.4241772   —— 与 Stata 一致
gao.variance, gao.z_score         # 1.0698e-05, 3.0123     —— np.var(sims, ddof=1)
```

**Stata（Mata，Getis & Ord 1992 解析方差，即 esda 的 `VG` / `z_norm`）：** VG = 1.2151e-05，z = 2.8265。

**问题：**

- `variance` 和 `z_score` 的取值随种子变化；`permutations=0` 时是 NaN。summary 中却标为 “p (normal)”。
- 这和 `sp.moran`、`sp.geary` 不一致：它们给的是解析方差，`permutations=0` 时也有值。

**建议：** 用 Getis–Ord (1992) 的 E[G²] 公式（B0–B4 系数）给出解析方差；如果保留置换方差，就另设字段（如 `variance_sim`、`z_sim`）。

---

## 4. `sp.sar_gmm` 的 σ² 自由度（轻微）

```stata
spregress log_price `vars', gs2sls dvarlag(Wr) impower(1)
```

系数与 StatsPAI `sp.sar_gmm(..., w_lags=1)` 一致到 1.5e-10，但所有标准误都大 sqrt(n/(n−k)) = 1.00098 倍。
`sp.sarar_gmm` 有 `sig2n_k` 参数，`sp.sar_gmm` 没有，而且固定用 n − k；`spreg.GM_Lag`（原书）默认 `sig2n_k=False`，即除以 n。
**建议：** 给 `sar_gmm` 加 `sig2n_k`，默认与 spreg / Stata 一致。

## 5. `sp.getis_ord_local` 的返回值命名（轻微）

`{"Gs": z, "z": z}`：两个键是同一个数组，都是 Ord–Getis (1995) 的标准化统计量（与 Stata Mata 一致到 4e-14）。
esda 的 `Gs` 是 G_i 比值（Σ_j w_ij y_j / Σ_{j≠i} y_j），StatsPAI 拿不到。
**建议：** `Gs` 返回比值，另加 `EGs`、`VGs`。

## 6. Gini 只有偏差校正版本（轻微，有文档）

`sp.inequality_index(y, "gini")` = plug-in Gini × n/(n−1)，与 `ineq::Gini(corr=TRUE)` 相同；docstring 写明了这是默认，所以不是错误。
但原书（`inequality.gini.Gini`）、Stata `ineqdeco` 和大多数教材都用 plug-in Gini，而函数没有参数可以关掉这个校正。
第 9 章 3076 个县，差 3.25e-4（⚠️）。**建议：** 加 `corrected=True/False`。

## 7–9. 缺少的函数（已用 `hasattr` 与 `sp.search_functions` 核实）

- **邻接矩阵：** `sp.queen_weights(gdf)` / `sp.rook_weights(gdf)` 必须传 GeoDataFrame。建议也接受多边形坐标列表（按共享顶点 / 共享边判定，本书用 30 行代码实现）。
- **空间 Gini：** 没有（`search_functions("spatial gini")` 只返回回归模型）。第 9 章用 NumPy 计算邻居对与非邻居对的分解，置换 p 值没有复现。
- **点模式分析：** 没有中心性（平均中心、欧氏中位数、标准距离、标准差椭圆）、样方检验和 Ripley 函数；第 8 章只用 NumPy/SciPy 运行，不比对。

---

## 不是 StatsPAI 的问题

- **局部 Moran 的尺度（第 7 章 ⚠️）：** `sp.moran_local` 用 m2 = Σz²/n（Anselin 1995，与 `spdep::localmoran` 一致）；esda（原书）用 Σz²/(n−1)。两者差 (n−1)/n，是约定不同。Stata 参考按原书的定义。
- **Geary's C 的 z 的符号：** `sp.geary` 报告 (E[C] − C)/sd，同 `spdep::geary.test`；esda 报告 (C − E[C])/sd。数值相同、符号相反，Stata 参考按 StatsPAI 的方向写。
- **残差 Moran 检验：** Stata `estat moran` 是 Kelejian–Prucha (2001) 的大样本 χ²（Brexit 719.1）；`sp.moran_residuals(X=...)` 是 Cliff–Ord 精确矩（743.7，同 `spdep::lm.morantest`）。
  两者是不同的统计量，所以与 Stata Mata 中实现的 Cliff–Ord 版本比对（一致到 3e-16）。
- **原书用 libpysal 的 `Kernel` 时把自身算作权重为 1 的邻居；** `sp.kernel_weights` 不含自身。这是定义不同，不影响任何比对。
- **环境限制：** geopandas、libpysal、esda、spreg、pointpats、scikit-learn 不在本仓库的 requirements 中。GeoJSON / GeoPackage / shapefile 解析、质心和投影（Web Mercator、英国国家网格 + Helmert、California Albers）都在 `gds_data.py` 中手写。
