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
# # Chapter 26 — Spatial Regression
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 26,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch26.do`](stata/ch26.do) runs the authors'
# `mus226spatial.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Homicide rates in the 159 counties of Georgia.
#
# The contiguity matrix W is built from the shapefile as Stata's
# `spmatrix create contiguity` does: counties that share a vertex are
# neighbors, and the matrix is divided by its largest eigenvalue (it matches
# Stata's to 3e-16). Left out: maps, `spdistance` and Conley's `x_ols`
# (`sp.conley` computes Conley standard errors, but `x_ols` is a user command
# from Conley's site that this repository does not install, so there is no
# Stata reference).
#
# Original code for this chapter:
# [`mus226spatial.do`](original/mus226spatial.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, summ

d = read_data("mus226georgia").sort_values("_ID").reset_index(drop=True)
shp = read_data("mus226georgia_shp").dropna(subset=["_X", "_Y"])
corners = {}
for i, x, y in zip(shp._ID.astype(int), shp._X, shp._Y):
    corners.setdefault((x, y), set()).add(i)
pos = {int(v): k for k, v in enumerate(d._ID)}
W = np.zeros((len(d), len(d)))
for members in corners.values():
    for i in members:
        for j in members - {i}:
            W[pos[i], pos[j]] = 1.0
W /= np.max(np.abs(np.linalg.eigvalsh(W)))
f = "hrate ~ ln_population + poverty"
sec26_3_summ = summ(d, ["hrate", "ln_population", "poverty"])

# %% [markdown]
# ## 26.4–26.5 — The spatial lag and a test for spatial correlation
#
# `estat moran` after `regress` is the Lagrange-multiplier error test
# (`sp.lm_tests`, `LM_err`).

# %%
d["Whrate"] = W @ d.hrate
sec26_4_summ_w = summ(d, ["Whrate"])
sec26_4_corr = d[["hrate", "Whrate"]].corr().iloc[0, 1]
sec26_4_ols_rob = sp.regress(f, data=d, robust="hc1")
sec26_4_ols_w = sp.regress(f + " + Whrate", data=d, robust="hc1")
lm = sp.lm_tests(f, d, W, row_normalize=False)
sec26_5_moran = lm["LM_err"][0]
print(lm)

# %% [markdown]
# ## 26.6 — Spatial lag model
#
# ```stata
# spregress hrate ln_population poverty, gs2sls dvarlag(W) heteroskedastic
# spregress hrate ln_population poverty, ml dvarlag(W)
# estat impact
# ```
# With a W that is not row-normalized, the spatial lag of the constant W·1
# is an informative instrument; Stata uses it and so does `sp.sar_gmm`. The
# same 2SLS written out with `sp.iv` gives Stata's numbers too. Stata's
# `ml` reports the observed-information variance: `vce="oim"`.

# %%
names = ["hrate_ln_population", "hrate_poverty", "hrate__cons", "W_hrate"]


def spat(m, src=("ln_population", "poverty", "const", "rho"), labels=names):
    return Fit(pd.Series(m.params[list(src)].to_numpy(), index=labels),
               pd.Series(m.std_errors[list(src)].to_numpy(), index=labels), nobs=len(d))


o = sp.regress(f, data=d, robust="hc0")
sec26_6_gs2sls_ols = Fit(o.params.rename({"Intercept": "_cons"}), o.std_errors.rename({"Intercept": "_cons"}),
                         nobs=len(d))
sec26_6_sar_gmm = spat(sp.sar_gmm(W, d, f, row_normalize=False, robust="het", w_lags=2))
one = np.ones(len(d))
for k, v in [("one", one), ("lnp", d.ln_population), ("pov", d.poverty)]:
    d[f"W1{k}"], d[f"W2{k}"] = W @ v, W @ (W @ v)
iv = sp.iv(f + " + (Whrate ~ W1one + W1lnp + W1pov + W2one + W2lnp + W2pov)", data=d, robust="hc0", small=False)
sec26_6_sar_iv = spat(iv, ("ln_population", "poverty", "Intercept", "Whrate"))
ml = sp.sar(W, d, f, row_normalize=False, vce="oim")
print(ml.summary())
sec26_6_sar_ml = Fit(pd.Series(np.r_[ml.params[["ln_population", "poverty", "const", "rho"]].to_numpy()], index=names),
                     pd.Series(ml.std_errors[["ln_population", "poverty", "const", "rho"]].to_numpy(), index=names),
                     nobs=len(d))
imp = sp.impacts(ml, n_sim=100, seed=1)
print(imp)
sec26_6_impml_direct_lnpop = float(imp.Direct["ln_population"])
sec26_6_impml_indirect_lnpop = float(imp.Indirect["ln_population"])
sec26_6_impml_total_lnpop = float(imp.Total["ln_population"])

# %% [markdown]
# ## 26.7–26.8 — Spatial error and spatial Durbin–error models
#
# ```stata
# spregress hrate ln_population poverty, gs2sls errorlag(W) heteroskedastic
# spregress hrate ln_population poverty, ml errorlag(W)
# spregress hrate ln_population poverty, gs2sls dvarlag(W) errorlag(W) ///
#     ivarlag(W: ln_population poverty) heteroskedastic
# ```
# `method="gs2sls"` follows `spregress, gs2sls` (Stata's instruments and its
# iterated GMM step for the error parameter); the default `"kp"` is the
# Kelejian–Prucha estimator of R's `spatialreg`.

# %%
names_e = ["hrate_ln_population", "hrate_poverty", "hrate__cons", "W_e.hrate"]
sec26_7_sem_gmm = spat(sp.sem_gmm(W, d, f, row_normalize=False, robust="het", method="gs2sls"),
                       ("ln_population", "poverty", "const", "lambda"), names_e)
sec26_7_sem_ml = spat(sp.sem(W, d, f, row_normalize=False, vce="oim"), ("ln_population", "poverty", "const", "lambda"), names_e)
d["W_ln_population"], d["W_poverty"] = W @ d.ln_population, W @ d.poverty
sar = sp.sarar_gmm(W, d, f + " + W_ln_population + W_poverty", row_normalize=False, robust="het",
                   method="gs2sls")
sec26_8_sarar_durbin = spat(sar, ("ln_population", "poverty", "const", "W_ln_population", "W_poverty", "rho", "lambda"),
                            ["hrate_ln_population", "hrate_poverty", "hrate__cons", "W_ln_population", "W_poverty",
                             "W_hrate", "W_e.hrate"])

# %% [markdown]
# ## 26.8 — Spatial instrumental variables
#
# ```stata
# spivregress hrate ln_population (poverty=gini), gs2sls dvarlag(W) heteroskedastic
# ```
# `sp.spatial_iv` is spatial 2SLS with W·y as a regressor. It instruments
# with the spatial lags WX and W²X of the exogenous regressors only;
# `spivregress` also uses the lags of the excluded instrument (gini) and, as
# W is not row-normalized, of the constant. Those four columns are passed as
# extra instruments, so both use the same instrument set.

# %%
for k, v in [("one", one), ("gini", d.gini)]:
    d[f"W1{k}"], d[f"W2{k}"] = W @ v, W @ (W @ v)
spiv = sp.spatial_iv(d, "hrate", endog=["poverty"], exog=["ln_population"], W=W,
                     instruments=["gini", "W1gini", "W2gini", "W1one", "W2one"])
print(spiv.summary())
c = spiv.coefficients.set_index("variable")
src_iv = ["poverty", "ln_population", "(Intercept)", "rho (WY)"]
names_iv = ["hrate_poverty", "hrate_ln_population", "hrate__cons", "W_hrate"]
sec26_8_spiv = Fit(pd.Series(c.loc[src_iv, "coef"].to_numpy(), index=names_iv),
                   pd.Series(c.loc[src_iv, "se"].to_numpy(), index=names_iv), nobs=spiv.n_obs)
