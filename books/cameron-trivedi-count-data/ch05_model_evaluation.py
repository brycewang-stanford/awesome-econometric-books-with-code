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
# # Chapter 5 — Model evaluation and testing: takeover bids
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 5, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch05.do`](stata/ch05.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: the
# number of bids received by 126 US firms that were targets of tender
# offers (Jaggia and Thosar 1993).
#
# | Stata | StatsPAI |
# |---|---|
# | `glm y x, family(poisson)`; `predict, pearson / deviance` | `sp.glm(...)`; `data_info["pearson_residuals"]`, `["deviance_residuals"]` |
# | `estat gof` | `diagnostics["Deviance"]`, `["Pearson chi2"]` |
# | `hplogit y x` (hurdle Poisson) | `sp.hurdle(f, data, count_model="poisson")` |
# | `zip y x, inflate(x)` | `sp.zip_model(f, data, inflate=x)` |
# | `zip ..., vuong` | `sp.vuong(zip, poisson)` |
#
# The hurdle Poisson is compared part by part: `hplogit` (not installed
# here) is a binary logit for y > 0 and a zero-truncated Poisson for the
# positives, so Stata fits `logit` and `tpoisson ... if y > 0`.
#
# Left out: the Anscombe residuals, the standardized and studentized
# residuals and the leverages (`predict ..., anscombe | standardized |
# hat` after `glm`; `sp.glm` stores the Pearson and deviance residuals
# only, so the leverages used to drop the outliers are computed below from
# the fitted means), `countfit`, the classification table and the graphs.
#
# Original code for this chapter: [`racd05.do`](original/racd05.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import poisson as pois
from racd_data import read
from racdfit import relabel, summ, vec

d = read("racd05data")
X = ["LEGLREST", "REALREST", "FINREST", "WHTKNGHT", "BIDPREM", "INSTHOLD", "SIZE", "SIZESQ", "REGULATN"]
f = "NUMBIDS ~ " + " + ".join(X)
XC = X + ["_cons"]
n, k = len(d), len(XC)

# %% [markdown]
# ## 5.2.5 Data (Tables 5.1–5.2), Poisson, overdispersion
#
# ```stata
# poisson NUMBIDS $XLIST, vce(robust)
# quietly glm NUMBIDS $XLIST, family(poisson)
# display "Var = phi*E[y] where phi = " e(dispers_ps)
# regress ystar mu, noconstant
# regress ystar, vce(robust)
# ```

# %%
sec5_2_summ = summ(d, ["NUMBIDS"] + X)
sec5_2_poisson_rob = sp.poisson(f, data=d, robust="robust")
g = sp.glm(f, data=d, family="poisson")
sec5_2_phi = g.diagnostics["Pearson chi2"] / (n - k)
mu = np.asarray(g.fitted_values(), dtype=float)
y = d.NUMBIDS.to_numpy(float)
od = pd.DataFrame({"mu": mu, "ystar": ((y - mu) ** 2 - y) / mu})
sec5_2_lm_nb2 = sp.regress("ystar ~ -1 + mu", data=od)
sec5_2_lm_nb1_rob = sp.regress("ystar ~ 1", data=od, robust="hc1")
print(sec5_2_poisson_rob.summary())

# %% [markdown]
# ## 5.2.5 Residuals (Table 5.4)
#
# ```stata
# quietly glm NUMBIDS $XLIST, family(poisson)
# predict mu, mu
# generate raw = NUMBIDS - mu
# predict pear, pearson
# predict dev, deviance
# generate devadj = dev + 1/(6*sqrt(mu))
# ```

# %%
res = pd.DataFrame({"raw": y - mu,
                    "pear": np.asarray(g.data_info["pearson_residuals"], dtype=float),
                    "dev": np.asarray(g.data_info["deviance_residuals"], dtype=float)})
res["devadj"] = res.dev + 1 / (6 * np.sqrt(mu))
sec5_2_resid = summ(res, ["pear", "dev", "devadj"])
# the raw residuals average to zero (Stata -7e-10, here -9e-13): not compared
rs = sp.sumstats(res, vars=["raw"], output="numeric", stats=["sd", "min", "max"]).loc["raw"]
sec5_2_resid_raw = vec({"sd": rs["Std. Dev."], "min": rs["Min"], "max": rs["Max"]})
print(sp.sumstats(res, vars=list(res.columns), stats=["mean", "sd", "skewness", "kurtosis", "min", "max"]))

# %% [markdown]
# ### Dropping the high-leverage observations
#
# ```stata
# predict hat, hat
# poisson NUMBIDS $XLIST if hat < 3*kreg/Nobs, vce(robust)
# ```
# The leverage of a Poisson GLM is the diagonal of
# `W½ X (X'WX)⁻¹ X' W½` with `W = diag(μ)`.

# %%
Z = np.column_stack([d[X].to_numpy(float), np.ones(n)])
Wz = Z * np.sqrt(mu)[:, None]
hat = np.einsum("ij,jk,ik->i", Wz, np.linalg.inv(Wz.T @ Wz), Wz)
sec5_2_poisson_nooutliers = sp.poisson(f, data=d[hat < 3 * k / n], robust="robust")

# %% [markdown]
# ## 5.3.4 R-squared and goodness of fit
#
# ```stata
# glm NUMBIDS $XLIST, family(poisson) vce(robust)       // deviance and Pearson
# quietly glm NUMBIDS, family(poisson) vce(robust)      // intercept only
# scalar R2_Dev = 1 - Devfitted/Devintercept
# regress ones Difference* score scorefor*, noconstant  // chi-square GOF: N R²
# estat gof
# ```

# %%
g0 = sp.glm("NUMBIDS ~ 1", data=d, family="poisson")
sec5_3_dev = g.diagnostics["Deviance"]
sec5_3_pearson = g.diagnostics["Pearson chi2"]
sec5_3_r2_dev = 1 - sec5_3_dev / g0.diagnostics["Deviance"]
sec5_3_r2_pears = 1 - sec5_3_pearson / g0.diagnostics["Pearson chi2"]
sec5_3_rho2 = float(np.corrcoef(y, mu)[0, 1] ** 2)
sec5_3_ols_r2 = sp.regress(f, data=d).r2
gof = pd.DataFrame({f"Difference{j}": (y == j) - pois.pmf(j, mu) for j in range(5)})
gof["Difference5"] = (y > 4) - pois.sf(4, mu)
gof["score"] = y - mu
for v in X:
    gof[f"scorefor{v}"] = gof.score * d[v].to_numpy(float)
gof["ones"] = 1.0
cg = sp.regress("ones ~ -1 + " + " + ".join(c for c in gof.columns if c != "ones"), data=gof)
sec5_3_cgof = n * cg.r2
print(f"Chi-square GOF test {sec5_3_cgof:.3f}")

# %% [markdown]
# ## 5.4.2 Non-nested models: AIC, BIC and the Vuong test (Table 5.7)
#
# ```stata
# poisson NUMBIDS $XLIST
# hplogit NUMBIDS $XLIST                        // here: logit and tpoisson
# zip NUMBIDS $XLIST, inflate($XLIST) vuong
# ```

# %%
p = sp.poisson(f, data=d)
sec5_4_poisson_aic, sec5_4_poisson_bic = p.model_info["aic"], p.model_info["bic"]
h = sp.hurdle(f, data=d, count_model="poisson")
sec5_4_hurdle_logit = relabel(h, XC, [f"hurdle:{v}" for v in X] + ["hurdle:_cons"])
sec5_4_hurdle_tpoisson = relabel(h, XC, [f"count:{v}" for v in X] + ["count:_cons"])
sec5_4_hurdle_tpoisson.nobs = None  # sp.hurdle counts all 126 firms; tpoisson the positives
sec5_4_hurdle_ll = h.model_info["ll"]
sec5_4_hurdle_aic, sec5_4_hurdle_bic = h.model_info["aic"], h.model_info["bic"]
z = sp.zip_model(f, data=d, inflate=X)
# the regressors separate four of the nine zeros from all other bids, so the inflation
# part runs off to infinity; only the count part has a limit, and it is compared
sec5_4_zip = relabel(z, XC, X + ["_cons"])
sec5_4_zip_aic, sec5_4_zip_bic = z.model_info["aic"], z.model_info["bic"]
sec5_4_zip_ll = z.model_info["ll"]
sec5_4_vuong = sp.vuong(z, p)["statistic"]
print(pd.Series({"Poisson": sec5_4_poisson_bic, "hurdle": sec5_4_hurdle_bic, "ZIP": sec5_4_zip_bic}, name="BIC"))

# %%
PARITY_NOTES = {
    "sec5_4_zip": "the inflation part has no finite estimate: it separates four of the nine zeros. The Stata reference is "
                  "continued until nothing changes and equals the Poisson fit without those four rows to 1e-14; "
                  "StatsPAI warns that the likelihood is flat and stops up to 6e-5 short, by an amount that differs across "
                  "platforms",
}
