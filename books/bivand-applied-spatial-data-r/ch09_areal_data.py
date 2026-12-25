# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 9 — Modelling Areal Data
#
# Bivand, Pebesma and Gómez-Rubio, *Applied Spatial Data Analysis with R*
# (2nd ed., 2013), Chapter 9: the 281 census tracts of eight New York
# counties with the leukaemia cases of Waller and Gotway, their neighbour
# list, tests for spatial autocorrelation and the spatial regression models,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | Book (R) | StatsPAI | Stata 18 |
# |---|---|---|
# | `read.gal`, `nb2listw(style=)` | `sp.read_gal`, `sp.W(nb, weights=)` | Mata from the edge list, `spmatrix spfrommata, normalize(none)` |
# | `knearneigh`, `dnearneigh` | `sp.knn_weights`, `sp.distance_band` | Mata distance matrix |
# | `moran.test`, `moran.mc` | `sp.moran` (randomisation or normality variance; permutations) | Mata (Cliff and Ord) |
# | `lm.morantest` | `sp.moran_residuals(e, W, X=X)` | Mata (Cliff and Ord residual moments) |
# | `sp.correlogram`, `localmoran` | `sp.spatial_correlogram`, `sp.moran_local` | Mata |
# | `lm`, `lm(weights=)`, `bptest`, `vcovHC(type="HC4")` | `sp.regress`, `weights=`, `sp.het_test`, `robust="hc4"` | `regress`, `[aw=]`, `estat hettest, rhs iid`, Mata HC4 |
# | `lm.LMtests` | `sp.lm_tests` | Mata (Anselin et al. 1996) |
# | `spautolm` (SAR), `errorsarlm` | `sp.sem` | `spregress, ml errorlag()` |
# | `lagsarlm`, `type="mixed"`, `impacts` | `sp.sar`, `sp.sdm`, `sp.impacts` | `spregress, ml dvarlag() ivarlag()`, `estat impact` |
# | `errorsarlm(etype="emixed")` | `sp.sdem` | `spregress, ml errorlag() ivarlag()` |
# | — (Stata's OIM standard errors) | `sp.sem` / `sp.sar` / `sp.sdm` with `vce="oim"` | `spregress, ml` |
# | `sphet::spreg(model="lag"/"error")` | `sp.sar_gmm(w_lags=2)`, `sp.sem_gmm(method="sphet")` (and `sig2n_k=False`, `method="gs2sls"` for Stata's conventions) | `spregress, gs2sls` |
# | `glm(family=poisson)` with offset | `sp.glm(family="poisson", offset=)` | `glm, family(poisson) offset()` |
#
# **The book's numbers.** The data, the neighbour list and every
# deterministic statistic are the book's own, so the fits reproduce the
# printed values (for example `nylag`: ρ = 0.22518, log likelihood
# −274.85). The examples that draw random numbers (simulated variables on
# Syracuse, permutation and parametric bootstrap tests) use NumPy draws,
# which Stata reads from CSV; they agree with Stata exactly but not with the
# book's R draws.
#
# Coordinates: the book takes the tract centroids from the polygons
# (`coordinates(Syracuse)`); the attribute table carries the same tract
# centroids (`Xshift`, `Yshift`, UTM metres), which are used here, so no
# geometry reader is needed.
#
# **Standard errors of the ML spatial models.** `sp.sem`, `sp.sar` and
# `sp.sdm` report, as `spatialreg` does, the analytical information matrix
# (Anselin 1988). Stata's `spregress, ml` reports the observed information
# (OIM), which differs by 1–6% here; the Stata reference therefore
# recomputes the analytical matrix at Stata's own estimates. With
# `vce="oim"` the three StatsPAI fits report the OIM standard errors, which
# are compared with Stata's own (`_oim` examples). `sp.sdem` reports OIM standard errors, as
# Stata does (they agree to 1e-7), while the book's `errorsarlm(etype=
# "emixed")` reports the analytical ones (λ s.e. 0.0875 against 0.0922).
#
# **Not covered:** the APLE statistic (`aple`); the saddlepoint and exact
# Moran tests (`lm.morantest.sad`, `.exact`, `localmoran.sad`, `.exact`);
# the weighted SAR, CAR and SMA models of `spautolm` and its profile
# likelihood (no StatsPAI or Stata counterpart); McSpatial's `sarml` and
# `qregspiv` (removed from CRAN); `MCMCsamp`; the GAMs with `s(x, y)`
# (mgcv's penalised thin-plate spline has no counterpart); the distance-band
# correlogram of `pgirmess::correlog`; all maps and plots.
#
# Original code for this chapter: [`lat.R`](original/lat.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
from scipy import stats

import statspai as sp
from asdar_data import path, read
from asdarfit import Fit, dense, nums, row_std, s012, spatial, sub, subset_nb, to_stata, w_to_stata

warnings.filterwarnings("ignore", category=UserWarning)

# %%
NY8 = read("lat/NY8_utm18.shp")
NY_nb = sp.read_gal(path("lat/NY_nb.gal")).neighbors
n = len(NY8)
B = dense(NY_nb)
Wm = dense(NY_nb, row_std(NY_nb))
w_B = sp.W(NY_nb)
w_W = sp.W(NY_nb, weights=row_std(NY_nb))
print(n, len(NY_nb), int(B.sum()))
to_stata(NY8.drop(columns=["AREANAME", "AREAKEY"]).assign(syr=(NY8.AREANAME == "Syracuse city").astype(int)), "ny8")
w_to_stata(B, "ny_b")

# %% [markdown]
# ## 9.2 Spatial neighbours and weights
#
# `summary(NY_nb)`: 281 regions, 1,522 links. The Syracuse subset keeps the
# 63 tracts of the city and the links among them (`subset.nb`).

# %%
card = B.sum(1)
sy = np.flatnonzero(NY8.AREANAME == "Syracuse city")
Sy0_nb = subset_nb(NY_nb, sy)
SyB = dense(Sy0_nb)
ex9_1_card = nums(n=n, links=B.sum(), mean=card.mean(), min=card.min(), max=card.max(),
                  n_min=(card == card.min()).sum(), sy_n=len(Sy0_nb), sy_links=SyB.sum())
pd.Series(ex9_1_card.params)

# %% [markdown]
# `print(Sy0_lw_W)` reports the constants S0, S1, S2 of the weights; the
# book compares row-standardised (W), binary (B) and inverse-distance (IDW,
# 1/km, binary style) weights.

# %%
coords = NY8[["Xshift", "Yshift"]].to_numpy()
sy_xy = coords[sy]
SyW = dense(Sy0_nb, row_std(Sy0_nb))
idw = {i: [1.0 / (np.hypot(*(sy_xy[i] - sy_xy[j])) / 1000) for j in js] for i, js in Sy0_nb.items()}
w_sy_idw = sp.W(Sy0_nb, weights=idw)
SyI = w_sy_idw.sparse.toarray()
ex9_1_sy_w = nums(**dict(zip(["S0", "S1", "S2"], s012(SyW))))
ex9_1_sy_b = nums(**dict(zip(["S0", "S1", "S2"], s012(SyB))))
ex9_1_sy_idw = nums(**dict(zip(["S0", "S1", "S2"], s012(SyI))))
pd.DataFrame({"W": ex9_1_sy_w.params, "B": ex9_1_sy_b.params, "IDW": ex9_1_sy_idw.params})

# %% [markdown]
# k-nearest neighbours (k = 1, 2, 4) and the distance band out to 0.75
# times the largest first-neighbour distance (`dnearneigh`), which leaves
# some tracts without neighbours (`zero.policy=TRUE` in the book). For the
# k-nearest neighbours the check is the number of links that are not
# returned (j is a neighbour of i but i is not a neighbour of j).

# %%
def knn_counts(k):
    M = sp.knn_weights(sy_xy, k=k).sparse.toarray() > 0
    return nums(links=M.sum(), asym=(M & ~M.T).sum())


ex9_2_sy_knn1 = knn_counts(1)
ex9_2_sy_knn2 = knn_counts(2)
ex9_2_sy_knn4 = knn_counts(4)
d1 = sp.knn_weights(sy_xy, k=1).sparse.toarray()
dmax = max(np.hypot(*(sy_xy[i] - sy_xy[j])) for i, j in zip(*np.nonzero(d1)))
w_band = sp.distance_band(sy_xy, threshold=0.75 * dmax)
Mb = w_band.sparse.toarray() > 0
ex9_2_sy_dband = nums(threshold=0.75 * dmax, links=Mb.sum(), islands=(Mb.sum(1) == 0).sum())
pd.DataFrame({k: v.params for k, v in [("k=1", ex9_2_sy_knn1), ("k=2", ex9_2_sy_knn2),
                                        ("k=4", ex9_2_sy_knn4)]})

# %%
pd.Series(ex9_2_sy_dband.params)

# %% [markdown]
# ## 9.3 Testing for spatial autocorrelation
#
# Simulated variables on Syracuse (`set.seed(987654)` in the book; NumPy
# here): an uncorrelated N(0, 1) draw, an autocorrelated one
# `(I − 0.5 W)^{-1} x`, the k = 2 nearest-neighbour weights, and a trend
# `x + 0.00025 · (easting − min)` with and without the trend regressed out
# (`lm.morantest`). Stata reads the draw and builds the other variables
# itself.

# %%
rng = np.random.default_rng(987654)
uncorr_x = rng.standard_normal(len(sy))
to_stata(pd.DataFrame({"uncorr_x": uncorr_x, "x": sy_xy[:, 0]}), "sy_draw")
w_SyW = sp.W(Sy0_nb, weights=row_std(Sy0_nb))
autocorr_x = np.linalg.solve(np.eye(len(sy)) - 0.5 * SyW, uncorr_x)
knn2 = sp.knn_weights(sy_xy, k=2)
w_knn2 = sp.W(knn2.neighbors, weights={i: [0.5] * len(js) for i, js in knn2.neighbors.items()})
et = sy_xy[:, 0] - sy_xy[:, 0].min()
trend_x = uncorr_x + 0.00025 * et


def moran_nums(y, w):
    m = sp.moran(y, w, permutations=0)
    return nums(I=m.value, EI=m.expectation, VI=m.variance, z=m.z_score)


ex9_3_moran_u = moran_nums(uncorr_x, w_SyW)
ex9_3_moran_a = moran_nums(autocorr_x, w_SyW)
ex9_3_moran_a1 = moran_nums(autocorr_x, w_knn2)
ex9_3_moran_t = moran_nums(trend_x, w_SyW)
fit_t = sp.regress("trend_x ~ et", data=pd.DataFrame({"trend_x": trend_x, "et": et}))
Xt = np.column_stack([np.ones(len(sy)), et])
e_t = trend_x - Xt @ fit_t.params[["Intercept", "et"]].to_numpy()
I_t1, p_t1 = sp.moran_residuals(e_t, w_SyW, row_normalize=False, X=Xt)
ex9_3_moran_t1 = nums(I=I_t1, p=p_t1)
pd.DataFrame({k: v.params for k, v in [("uncorr_x", ex9_3_moran_u), ("autocorr_x", ex9_3_moran_a),
                                        ("autocorr_x k=2", ex9_3_moran_a1), ("trend_x", ex9_3_moran_t)]}).T

# %% [markdown]
# Moran's I of the leukaemia cases with row-standardised and with binary
# weights (`moran.test`, variance under randomisation). The test under
# normality (`randomisation=FALSE`) is `sp.moran(assumption="normality")`;
# its `p_norm` is two-sided (R's is one-sided, "greater": half of it here).

# %%
cases = NY8["Cases"].to_numpy()
ex9_4_moran_w = moran_nums(cases, w_W)
ex9_4_moran_cases = moran_nums(cases, w_B)
m_n = sp.moran(cases, w_B, permutations=0, assumption="normality")
ex9_4b_moran_norm = nums(I=m_n.value, p=m_n.p_norm)
pd.DataFrame({k: v.params for k, v in [("W", ex9_4_moran_w), ("B", ex9_4_moran_cases)]}).T

# %% [markdown]
# Permutation test, 999 permutations (`moran.mc`). StatsPAI and Stata draw
# their own permutations, so the pseudo p-values agree within Monte Carlo
# error only (🎲). StatsPAI's `p_sim` folds the tail toward the observed
# side, as Stata's Mata reference does.

# %%
m_mc = sp.moran(cases, w_B, permutations=999, seed=1234)
ex9_5_moran_mc = float(m_mc.p_sim)
ex9_5_moran_mc

# %% [markdown]
# Parametric bootstrap under constant risk: 999 Poisson draws with mean
# r · POP8, r the overall rate (`boot(..., sim="parametric")`), Moran's I of
# each draw with binary weights, and the book's normal approximation of
# the p-value. The draws are shared with Stata, so the numbers are exact.
# The same draws (the book draws them twice from `set.seed(1234)`, so its
# two sets are identical too) serve the constant-risk local Moran below.

# %%
r = cases.sum() / NY8["POP8"].sum()
rni = r * NY8["POP8"].to_numpy()
draws = np.random.default_rng(1234).poisson(rni, size=(999, n)).astype(float)
to_stata(pd.DataFrame(draws.T, columns=[f"d{k + 1}" for k in range(999)]), "cr_draws")
boot_t = np.array([sp.moran(y, w_B, permutations=0).value for y in draws])
t0 = ex9_4_moran_cases.params["I"]
ex9_6_boot = nums(t0=t0, mean=boot_t.mean(), sd=boot_t.std(ddof=1),
                  p=stats.norm.sf((t0 - boot_t.mean()) / boot_t.std(ddof=1)))
pd.Series(ex9_6_boot.params)

# %% [markdown]
# Empirical-Bayes Moran's I (Assunção and Reis 1999, `EBImoran.mc`): the
# rates Cases/POP8 standardised with Marshall's global EB moments, then
# Moran's I of the standardised rates. StatsPAI has no EB
# standardisation, so the z-scores are computed in NumPy (as `spdep::EBest`
# does) and `sp.moran` gives the statistic and its permutation p-value
# (🎲 against Stata's own permutations).

# %%
pop = NY8["POP8"].to_numpy()
p_raw = cases / pop
b_eb = cases.sum() / pop.sum()
s2 = np.sum(pop * (p_raw - b_eb) ** 2 / pop.sum())
a_eb = max(s2 - b_eb / pop.mean(), 0.0)
v_eb = a_eb + b_eb / pop
v_eb = np.where(v_eb < 0, b_eb / pop, v_eb)
z_eb = (p_raw - b_eb) / np.sqrt(v_eb)
m_eb = sp.moran(z_eb, w_B, permutations=999, seed=1234)
ex9_7_eb_moran = nums(I=m_eb.value, a=a_eb, b=b_eb)
ex9_7_eb_moran_p = float(m_eb.p_sim)
pd.Series(ex9_7_eb_moran.params)

# %% [markdown]
# Spatial correlogram to lag order 8 (`sp.correlogram(..., style="C")`):
# the neighbours of order k are the tracts k contiguity steps away
# (`nblag`). Moran's I does not change when the weights are rescaled, so
# the globally standardised style C gives the same I, E(I) and Var(I) as
# binary weights; `sp.spatial_correlogram` takes the styles R, B, V and D,
# so it is run with B.

# %%
cor = sp.spatial_correlogram(cases, w_B, 8, method="I", transform="B")
ex9_8_correlog = nums(**{f"I{k}": v for k, v in zip(cor["lag"], cor["I"])})
ex9_8_correlog_var = nums(**{f"V{k}": v for k, v in zip(cor["lag"], cor["variance"])})
cor

# %% [markdown]
# Local Moran's I_i with globally standardised weights (`localmoran`,
# style C): I_i = z_i (W z)_i / m2 with m2 = Σz²/n. `sp.moran_local`
# returns I_i and permutation p-values, not the analytic E(I_i), Var(I_i)
# and Z_i the book maps, so those are not compared. Compared: I_i of the
# first ten tracts, ΣI_i and ΣI_i².

# %%
S0 = B.sum()
w_C = sp.W(NY_nb, weights={i: [n / S0] * len(js) for i, js in NY_nb.items()})
Ii = sp.moran_local(cases, w_C, permutations=0)["Is"]
ex9_9_localmoran = nums(**{f"I{i + 1}": Ii[i] for i in range(10)}, sum=Ii.sum(), sumsq=(Ii ** 2).sum())
pd.Series(Ii[:10], name="I_i")

# %% [markdown]
# Constant-risk local Moran (I_CR = sd_i · (W sd)_i with
# sd = (Cases − r·POP8)/√(r·POP8), style C) and its 999-draw Poisson
# simulation p-values, ranked as in the book. These are arithmetic on the
# shared draws (no StatsPAI function); compared: I_CR of the first ten
# tracts, its sum, and the p-values of the first ten tracts and their sum.

# %%
C = n / S0 * B
sdCR = (cases - rni) / np.sqrt(rni)
I_CR = sdCR * (C @ sdCR)
sd_sims = (draws - rni) / np.sqrt(rni)
sims = (sd_sims * (sd_sims @ C.T)).T                     # n x 999
allv = np.column_stack([I_CR, sims])
xrank = (allv[:, 1:] < I_CR[:, None]).sum(1) + 1 + 0.5 * (allv[:, 1:] == I_CR[:, None]).sum(1)
diff = np.maximum(999 - xrank, 0)
pval = (diff + 1) / 1000
ex9_10_cr_local = nums(**{f"I{i + 1}": I_CR[i] for i in range(10)}, sum=I_CR.sum())
ex9_10_cr_local_p = nums(**{f"p{i + 1}": pval[i] for i in range(10)}, sum=pval.sum())
pd.DataFrame({"I_CR": I_CR[:10], "p": pval[:10]})

# %% [markdown]
# ## 9.4 Spatial regression
#
# The book's model: Z, the transformed incidence of Waller and Gotway, on
# exposure to TCE sites, the share aged 65 and over and the share owning
# their home.

# %%
f = "Z ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME"
xvars = ["PEXPOSURE", "PCTAGE65P", "PCTOWNHOME"]
X = np.column_stack([np.ones(n), NY8[xvars].to_numpy()])
nylm = sp.regress(f, data=NY8)
ex9_11_ols = nylm
nylm.summary()

# %% [markdown]
# Moran's I of the OLS residuals with binary weights (`lm.morantest`):
# I and the two-sided p-value of the normal approximation.

# %%
e_ols = NY8["Z"].to_numpy() - X @ np.linalg.lstsq(X, NY8["Z"].to_numpy(), rcond=None)[0]
I_lm, p_lm = sp.moran_residuals(e_ols, w_B, row_normalize=False, X=X)
ex9_12_lmmoran = nums(I=I_lm, p=p_lm)
pd.Series(ex9_12_lmmoran.params)

# %% [markdown]
# The simultaneous autoregressive model of `spautolm` (family "SAR") is the
# spatial error model; with binary weights (`row_normalize=False`). The
# likelihood ratio test of λ = 0 is against OLS by maximum likelihood.

# %%
coef = ["const"] + xvars
nysar = sp.sem(B, data=NY8, formula=f, row_normalize=False)
nysar.summary()
ex9_13_sar_B = sub(nysar, coef, nobs=n)
ex9_13_sar_B_lambda = spatial(nysar, "lambda")
# Stata's own (OIM) standard errors: vce="oim"
nysar_oim = sp.sem(B, data=NY8, formula=f, row_normalize=False, vce="oim")
ex9_13_sar_B_oim = sub(nysar_oim, coef, nobs=n)
ex9_13_sar_B_oim_lambda = spatial(nysar_oim, "lambda")
ll_ols = -n / 2 * (np.log(2 * np.pi) + np.log(e_ols @ e_ols / n) + 1)
ex9_13b_lr = 2 * (nysar.diagnostics["Log-Likelihood"] - ll_ols)
ex9_13b_lr

# %% [markdown]
# Weighted least squares with the tract populations as weights
# (`lm(..., weights=POP8)`; Stata `[aw=POP8]`), and Moran's I of its
# residuals: `lm.morantest` works with the weighted residuals √w·e and the
# weighted regressors √w·X.

# %%
nylmw = sp.regress(f, data=NY8, weights="POP8")
ex9_14_wols = nylmw
nylmw.summary()

# %%
sw = np.sqrt(NY8["POP8"].to_numpy())
bw = np.linalg.lstsq(X * sw[:, None], NY8["Z"].to_numpy() * sw, rcond=None)[0]
ew = (NY8["Z"].to_numpy() - X @ bw) * sw
I_w, p_w = sp.moran_residuals(ew, w_B, row_normalize=False, X=X * sw[:, None])
ex9_14b_lmmoranw = nums(I=I_w, p=p_w)
pd.Series(ex9_14b_lmmoranw.params)

# %% [markdown]
# Heteroskedasticity of the OLS fit: the studentized Breusch–Pagan test
# (`bptest`) and HC4 standard errors (`vcovHC(type="HC4")`, Cribari-Neto
# 2004; Stata has no HC4, so the reference is computed in Mata).

# %%
bp = sp.het_test(NY8, "Z", xvars)
ex9_18_bp = nums(chi2=bp["statistic"])
ex9_19_hc4 = sp.regress(f, data=NY8, robust="hc4")
pd.DataFrame({"BP": [bp["statistic"], bp["pvalue"]]}, index=["statistic", "p"])

# %%
ex9_19_hc4.summary()

# %% [markdown]
# Lagrange multiplier diagnostics of the OLS fit with row-standardised
# weights (`lm.LMtests(test="all")`).

# %%
lm = sp.lm_tests(f, data=NY8, W=Wm, row_normalize=False)
ex9_20_lmtests = nums(lm_err=lm["LM_err"][0], lm_lag=lm["LM_lag"][0], rlm_err=lm["Robust_LM_err"][0],
                      rlm_lag=lm["Robust_LM_lag"][0], sarma=lm["SARMA"][0])
pd.DataFrame(lm, index=["statistic", "p"]).T

# %% [markdown]
# The spatial lag model by maximum likelihood (`lagsarlm`) and the
# Breusch–Pagan test of its residuals (`bptest.sarlm`): StatsPAI has no
# such test, so it is N·R² of the regression of the squared residuals on X
# (`sp.regress`), Koenker's form as in `bptest.sarlm`.

# %%
nylag = sp.sar(Wm, data=NY8, formula=f, row_normalize=False)
nylag.summary()
ex9_21_lag = sub(nylag, coef, nobs=n)
ex9_21_lag_rho = spatial(nylag, "rho")
nylag_oim = sp.sar(Wm, data=NY8, formula=f, row_normalize=False, vce="oim")
ex9_21_lag_oim = sub(nylag_oim, coef, nobs=n)
ex9_21_lag_oim_rho = spatial(nylag_oim, "rho")
y = NY8["Z"].to_numpy()
e_lag = y - nylag.params["rho"] * (Wm @ y) - X @ nylag.params[coef].to_numpy()
aux = sp.regress("e2 ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME", data=NY8.assign(e2=e_lag ** 2))
ex9_21b_bplag = n * aux.diagnostics["R-squared"]
ex9_21b_bplag

# %% [markdown]
# The spatial Durbin model (`lagsarlm(type="mixed")`) and its likelihood
# ratio test against the lag model (`anova`).

# %%
nymix = sp.sdm(Wm, data=NY8, formula=f, row_normalize=False)
nymix.summary()
coef_d = coef + [f"W_{v}" for v in xvars]
ex9_22_mixed = sub(nymix, coef_d, nobs=n)
ex9_22_mixed_rho = spatial(nymix, "rho")
nymix_oim = sp.sdm(Wm, data=NY8, formula=f, row_normalize=False, vce="oim")
ex9_22_mixed_oim = sub(nymix_oim, coef_d, nobs=n)
ex9_22_mixed_oim_rho = spatial(nymix_oim, "rho")
ex9_22b_lr = 2 * (nymix.diagnostics["Log-Likelihood"] - nylag.diagnostics["Log-Likelihood"])
ex9_22b_lr

# %% [markdown]
# Direct, indirect and total impacts of the Durbin model. The book
# simulates their standard errors (R = 1999 draws); Stata's `estat impact`
# uses the delta method, so only the impacts themselves are compared.

# %%
imps = sp.impacts(nymix, n_sim=1999, seed=987654)
ex9_23_impacts = nums(**{f"{c.lower()}_{v}": imps.loc[v, c] for c in ["Direct", "Indirect", "Total"]
                         for v in xvars})
imps

# %% [markdown]
# The spatial error model (`errorsarlm`), its likelihood ratio test against
# the Durbin model (the common-factor test, `LR.sarlm`), and the spatial
# Durbin error model (`etype="emixed"`).

# %%
nyerr = sp.sem(Wm, data=NY8, formula=f, row_normalize=False)
nyerr.summary()
ex9_24_err = sub(nyerr, coef, nobs=n)
ex9_24_err_lambda = spatial(nyerr, "lambda")
nyerr_oim = sp.sem(Wm, data=NY8, formula=f, row_normalize=False, vce="oim")
ex9_24_err_oim = sub(nyerr_oim, coef, nobs=n)
ex9_24_err_oim_lambda = spatial(nyerr_oim, "lambda")
ex9_24b_lr = 2 * (nymix.diagnostics["Log-Likelihood"] - nyerr.diagnostics["Log-Likelihood"])
ex9_24b_lr

# %%
nyerr1 = sp.sdem(Wm, data=NY8, formula=f, row_normalize=False)
nyerr1.summary()
ex9_25_emixed = sub(nyerr1, coef_d, nobs=n)
ex9_25_emixed_lambda = spatial(nyerr1, "lambda")

# %% [markdown]
# Generalised moments: the GM/2SLS lag model with instruments X, WX and
# W²X (`sphet::spreg(model="lag", het=FALSE)`; Stata `gs2sls dvarlag()`
# with its default `impower(2)`) and the GM error model
# (`spreg(model="error", het=FALSE)`), which `sp.sem_gmm(method="sphet")`
# reproduces (λ = 0.2162). These two are compared with R (`r/ch09.R`). Each
# is followed by the version with Stata's conventions: `sig2n_k=False`
# divides σ² by n, as `gs2sls` does, and `method="gs2sls"` is the
# Drukker–Prucha–Raciborski estimator of `spregress, gs2sls errorlag()`
# (λ = 0.2200). The default of `sp.sem_gmm` is the Kelejian–Prucha (1999)
# estimator, `spatialreg::GMerrorsar` in R (λ = 0.1939).

# %%
nyGMlag = sp.sar_gmm(Wm, data=NY8, formula=f, row_normalize=False, w_lags=2)
nyGMlag.summary()
ex9_26_gmlag = sub(nyGMlag, coef, nobs=n)
ex9_26_gmlag_rho = spatial(nyGMlag, "rho")
nyGMlag_n = sp.sar_gmm(Wm, data=NY8, formula=f, row_normalize=False, w_lags=2, sig2n_k=False)
ex9_26_gmlag_n = sub(nyGMlag_n, coef, nobs=n)
ex9_26_gmlag_n_rho = spatial(nyGMlag_n, "rho")

# %%
nyGMerr = sp.sem_gmm(Wm, data=NY8, formula=f, row_normalize=False, method="sphet")
nyGMerr.summary()
ex9_27_gmerr = sub(nyGMerr, coef, nobs=n)
ex9_27_gmerr_lambda = spatial(nyGMerr, "lambda")
nyGMerr_gs = sp.sem_gmm(Wm, data=NY8, formula=f, row_normalize=False, method="gs2sls")
nyGMerr_gs.summary()
ex9_27_gs2sls = sub(nyGMerr_gs, coef, nobs=n)
ex9_27_gs2sls_lambda = spatial(nyGMerr_gs, "lambda")
nyGMerr_kp = sp.sem_gmm(Wm, data=NY8, formula=f, row_normalize=False)
nyGMerr_kp.summary()
ex9_27_gmerrorsar = nums(**nyGMerr_kp.params.rename({"const": "_cons"}))

# %% [markdown]
# ## 9.5 A Poisson model of the case counts
#
# `glm(Cases ~ ... + offset(log(POP8)), family=poisson)`. `Cases` is an
# apportioned count and not an integer; R warns, Stata's `poisson` refuses
# it, and `glm, family(poisson)` fits it.

# %%
NY8["lnPOP8"] = np.log(NY8["POP8"])
nyGLMp = sp.glm("Cases ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME", data=NY8, family="poisson",
                offset="lnPOP8")
ex9_30_pois = nyGLMp
ex9_30b_dev = nums(deviance=nyGLMp.diagnostics["Deviance"], null=nyGLMp.diagnostics["Null deviance"])
nyGLMp.summary()

# %%
PARITY_MC = {"ex9_5_moran_mc": 999, "ex9_7_eb_moran_p": 999}
PARITY_REF = {k: "r" for k in ("ex9_26_gmlag", "ex9_26_gmlag_rho", "ex9_27_gmerr", "ex9_27_gmerr_lambda",
                               "ex9_27_gmerrorsar")}

PARITY_NOTES = {
    "ex9_5_moran_mc": "permutation p-value; StatsPAI and Stata draw their own permutations",
    "ex9_7_eb_moran_p": "permutation p-value; StatsPAI and Stata draw their own permutations",
    "ex9_26_gmlag": "R reference: the book's sphet::spreg(model='lag'), run in r/ch09.R; it divides sigma^2 by n - k, "
                    "Stata's gs2sls by n: the same estimates, and standard errors 0.9% smaller (ex9_26_gmlag_n)",
    "ex9_26_gmlag_rho": "as ex9_26_gmlag",
    "ex9_27_gmerr": "R reference and a StatsPAI option: the book's sphet::spreg(model='error'), run in r/ch09.R, is "
                    "method='sphet' (lambda 0.2162). Stata's gs2sls errorlag() uses other moments and gives 0.2200 "
                    "(ex9_27_gs2sls); the default of sp.sem_gmm gives 0.1939 (ex9_27_gmerrorsar)",
    "ex9_27_gmerr_lambda": "as ex9_27_gmerr",
    "ex9_27_gmerrorsar": "the default of sp.sem_gmm, Kelejian-Prucha (1999): the estimates of "
                         "spatialreg::GMerrorsar in r/ch09.R, whose standard errors are 0.07% larger (another "
                         "estimate of the innovation variance); Stata has no command for it",
}
