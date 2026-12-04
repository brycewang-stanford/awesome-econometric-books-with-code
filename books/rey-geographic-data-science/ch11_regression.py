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
# # Chapter 11 — Spatial Regression
#
# Rey, Arribas-Bel and Wolf, *Geographic Data Science with Python*,
# [Chapter 11](https://geographicdata.science/book/notebooks/11_regression.html):
# the log nightly price of 6,110 Airbnb listings in San Diego, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# The book fits its models with `spreg` and builds the weights with libpysal
# from the listings' longitude and latitude (the data stay in EPSG:4326, so
# distances are in degrees). Here `sp.knn_weights` builds them from the same
# coordinates, and the script writes the data and the weights for Stata.
#
# Beside the book's models the chapter adds the maximum-likelihood spatial
# lag and error models and the Lagrange multiplier diagnostics of the OLS
# fit, so that both estimators of each spatial model are compared with
# Stata's `spregress`.
#
# Original code for this chapter:
# [`11_regression.qmd`](original/notebooks/11_regression.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gds_data as gd
from gdsfit import Fit, nums, sub

# %%
db, geoms = gd.read_geojson("airbnb/regression_db.geojson")
coords = np.vstack(geoms)
print(db.shape)
variable_names = [
    "accommodates", "bathrooms", "bedrooms", "beds", "rt_Private_room", "rt_Shared_room",
    "pg_Condominium", "pg_House", "pg_Other", "pg_Townhouse",
]
rhs = " + ".join(variable_names)

# %% [markdown]
# ## Non-spatial regression

# %%
m1 = sp.regress(f"log_price ~ {rhs}", data=db)
sec11_1_m1 = m1
m1.summary()

# %% [markdown]
# Are the residuals of coastal listings different? A two-sample t test with
# equal variances (`scipy.stats.ttest_ind`, as the book).

# %%
db["u"] = db["log_price"] - (m1.params["Intercept"] + db[variable_names] @ m1.params[variable_names])
tt = sp.ttest(db, y="u", by="coastal")
sec11_2_ttest = nums(t=tt.statistic, p=tt.pvalue)
print(tt.statistic, tt.pvalue)

# %%
fig, ax = plt.subplots(figsize=(10, 3))
db.boxplot(column="u", by="neighborhood", rot=90, ax=ax, showfliers=False)
ax.set_title("")
plt.show()

# %% [markdown]
# ## Spatial weights
#
# The book first looks at the residual of each listing's nearest neighbour
# (`KNN` with k = 1), then reweights to the 20 nearest neighbours and
# row-standardises.

# %%
knn1 = sp.knn_weights(coords, k=1)
lag_residual = gd.lag(knn1, db["u"])
print(np.corrcoef(db["u"], lag_residual)[0, 1])

knn = sp.knn_weights(coords, k=20)
W = gd.row_standardize(knn)
gd.export_w(knn, "airbnb_knn20")
gd.export_data(db.drop(columns=["rt_Entire_home/apt", "u"]), "airbnb")

# %% [markdown]
# Moran's I of the OLS residuals (Cliff and Ord's test for regression
# residuals) and the four Lagrange multiplier tests (Anselin et al. 1996).
# Neither appears in the book's code; they are the spatial diagnostics
# `spreg.OLS(..., spat_diag=True)` would print.

# %%
X1 = np.column_stack([np.ones(len(db)), db[variable_names].to_numpy(float)])
I_u, p_u = sp.moran_residuals(db["u"].to_numpy(), knn, row_normalize=True, X=X1)
sec11_2_moran_u = nums(I=I_u, p=p_u)
lm = sp.lm_tests(f"log_price ~ {rhs}", data=db, W=knn, row_normalize=True)
print(I_u, p_u)
lm

# %%
sec11_2_lm = nums(**{k.lower(): v[0] for k, v in lm.items()})

# %% [markdown]
# Local Moran's I of the residuals: the share of listings whose residual
# clusters significantly with its neighbours' (999 conditional
# permutations; the book uses 9,999; not compared with Stata).

# %%
lisa = sp.moran_local(db["u"].to_numpy(), knn, permutations=999, seed=12345)
print("significant at 5%:", (lisa["p_sim"] < 0.05).mean())

# %% [markdown]
# ## Spatial feature: distance to Balboa Park

# %%
m2 = sp.regress(f"log_price ~ {rhs} + d2balboa", data=db)
sec11_3_m2 = m2
pd.DataFrame({"R2": [m1.r2, m2.r2], "Adj. R2": [m1.r2_adj, m2.r2_adj]},
             index=["Baseline", "+ d2balboa"])

# %% [markdown]
# ## Spatial fixed effects
#
# One intercept per neighbourhood (`statsmodels` formula `... + neighborhood - 1`
# in the book; `spreg.OLS_Regimes` with `cols2regi=[False]*10` gives the same
# fit). Stata: `areg ..., absorb(neighborhood)`. The regressors' coefficients
# are compared; the neighbourhood intercepts are printed.

# %%
m3 = sp.regress(f"log_price ~ {rhs} + C(neighborhood) - 1", data=db)
sec11_3_m3 = sub(m3, variable_names, nobs=len(db))
neighborhood_effects = m3.params.filter(like="neighborhood")
neighborhood_effects.sort_values().head()

# %% [markdown]
# ## Spatial regimes: coastal and non-coastal listings
#
# `spreg.OLS_Regimes(..., constant_regi="many", regime_err_sep=False)`: every
# coefficient and the constant differ by regime, with one error variance.
# That is OLS on the regressors interacted with the two regimes.

# %%
for r in (0, 1):
    flag = (db["coastal"] == r).astype(float)
    db[f"r{r}_const"] = flag
    for v in variable_names:
        db[f"r{r}_{v}"] = flag * db[v]
regime_terms = [f"r{r}_{t}" for r in (0, 1) for t in ["const"] + variable_names]
m5 = sp.regress("log_price ~ 0 + " + " + ".join(regime_terms), data=db)
sec11_3_m5 = m5
res = pd.DataFrame({"Coeff.": m5.params, "Std. Error": m5.std_errors})
pd.concat({"Non-coastal": res.iloc[:11].set_axis(["CONSTANT"] + variable_names),
           "Coastal": res.iloc[11:].set_axis(["CONSTANT"] + variable_names)}, axis=1)

# %% [markdown]
# The Chow test that all coefficients are equal across the regimes
# (`m5.chow.joint`, a Wald $\chi^2$ with 11 degrees of freedom).

# %%
chow = sp.test(m5, [f"r0_{t} = r1_{t}" for t in ["const"] + variable_names])
sec11_3_chow = nums(chi2=chow["chi2"])
chow

# %% [markdown]
# ## Exogenous spatial effects (SLX)
#
# The spatial lags of the property-type dummies with the 20-nearest-neighbour
# weights.

# %%
pg = ["pg_Condominium", "pg_House", "pg_Other", "pg_Townhouse"]
for v in pg:
    db[f"w_{v}"] = W @ db[v].to_numpy(float)
m6 = sp.regress(f"log_price ~ {rhs} + " + " + ".join(f"w_{v}" for v in pg), data=db)
sec11_4_m6 = m6
pd.DataFrame({"Coeff.": m6.params, "Std. Error": m6.std_errors}).loc[pg + [f"w_{v}" for v in pg]].round(4)

# %% [markdown]
# The book's scenario: listing 2 turns from an apartment into a condominium,
# which changes its own price and those of the listings that count it among
# their 20 nearest neighbours.

# %%
scenario = db.copy()
scenario.loc[2, ["pg_Apartment", "pg_Condominium"]] = [0, 1]
for v in pg:
    scenario[f"w_{v}"] = W @ scenario[v].to_numpy(float)
names = variable_names + [f"w_{v}" for v in pg]
pred = m6.params["Intercept"] + db[names] @ m6.params[names]
pred_s = m6.params["Intercept"] + scenario[names] @ m6.params[names]
(pred_s - pred).loc[[2] + list(knn.neighbors[2])]

# %% [markdown]
# ## Spatial error and spatial lag models
#
# `spreg.GM_Error_Het` (GMM with heteroskedasticity, Arraiz et al. 2010) is
# Stata's `spregress, gs2sls errorlag(W) heteroskedastic`; `spreg.GM_Lag`
# with its default `w_lags=1` (instruments X and WX) is
# `spregress, gs2sls dvarlag(W) impower(1)`. The regressors are compared
# here and the spatial parameter separately, because Stata keeps it in its
# own equation.

# %%
m7 = sp.sem_gmm(knn, data=db, formula=f"log_price ~ {rhs}", row_normalize=True, robust="het")
m7.summary()

# %%
m8 = sp.sar_gmm(knn, data=db, formula=f"log_price ~ {rhs}", row_normalize=True, w_lags=1)
m8.summary()

# %% [markdown]
# Maximum likelihood (Stata: `spregress, ml`).

# %%
m9 = sp.sar(knn, data=db, formula=f"log_price ~ {rhs}", row_normalize=True)
m10 = sp.sem(knn, data=db, formula=f"log_price ~ {rhs}", row_normalize=True)
m9.summary()
m10.summary()

# %%
coef = ["const"] + variable_names


def spatial(res, name):
    """The spatial parameter alone, under a name compare.py does not set aside."""
    return Fit(pd.Series({"spatial": res.params[name]}),
               pd.Series({"spatial": res.std_errors[name]}))


sec11_5_m7 = sub(m7, coef, nobs=len(db))
sec11_5_m7_lambda = nums(spatial=m7.params["lambda"])     # sp.sem_gmm reports no s.e.
sec11_5_m8 = sub(m8, coef, nobs=len(db))
sec11_5_m8_rho = spatial(m8, "rho")
sec11_6_sar_ml = sub(m9, coef, nobs=len(db))
sec11_6_sar_ml_rho = spatial(m9, "rho")
sec11_6_sem_ml = sub(m10, coef, nobs=len(db))
sec11_6_sem_ml_lambda = spatial(m10, "lambda")
pd.DataFrame({"GMM": [m7.params["lambda"], m8.params["rho"]],
              "ML": [m10.params["lambda"], m9.params["rho"]]}, index=["lambda (error)", "rho (lag)"])

# %%
PARITY_NOTES = {
    "sec11_5_m7": "sp.sem_gmm(robust='het') estimates lambda from Kelejian-Prucha (1999) homoskedastic moments "
                  "on OLS residuals in one unweighted step and only makes the beta covariance HC0; Stata's "
                  "gs2sls heteroskedastic (and spreg.GM_Error_Het) use the Arraiz et al. (2010) "
                  "heteroskedasticity-robust moments and a second step on GS2SLS residuals",
    "sec11_5_m7_lambda": "lambda 0.5647 (StatsPAI) vs 0.6435 (Stata, het) and 0.6397 (Stata, homoskedastic); "
                         "see sec11_5_m7; sp.sem_gmm reports no s.e. for lambda",
    "sec11_5_m8": "estimates identical (1.5e-10); s.e. larger by sqrt(n/(n-k)) = 1.00098: sp.sar_gmm divides "
                  "sigma^2 by n - k, Stata's gs2sls (and spreg.GM_Lag's default) by n",
    "sec11_5_m8_rho": "as sec11_5_m8: s.e. scaled by sqrt(n/(n-k))",
    "sec11_6_sar_ml": "n = 6110 > 5000: sp.sar replaces the exact log-determinant by a stochastic Barry-Pace "
                      "approximation (no warning), so rho is 0.36232 against the exact MLE 0.36207 (Stata; also "
                      "a sparse-LU check), and the large-n path has no information-matrix s.e. "
                      "(constant s.e. 0.0152 vs 0.0651)",
    "sec11_6_sar_ml_rho": "approximate log-determinant (see sec11_6_sar_ml); s.e. of rho 0.0011 vs 0.0132",
    "sec11_6_sem_ml": "n > 5000: approximate log-determinant in sp.sem; lambda 0.64321 vs exact 0.64142",
    "sec11_6_sem_ml_lambda": "approximate log-determinant (see sec11_6_sem_ml); s.e. 0.0210 vs 0.0202",
}
