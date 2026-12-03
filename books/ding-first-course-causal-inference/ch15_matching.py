# %% [markdown]
# # Chapter 15 — Matching in observational studies
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 15, redone
# with StatsPAI. The book's R code is
# [`original/chapter15.R`](original/chapter15.R); the Stata reference run is
# [`stata/ch15.do`](stata/ch15.do).
#
# The book matches with `Matching::Match(Y, Tr, X, BiasAdjust = TRUE)`: one
# nearest neighbour per treated unit (the ATT), ties kept, the distance
# weighted by the inverse sample variances of the covariates, with Abadie and
# Imbens' bias correction. `sp.match(method="nnmatch")` reproduces Stata's
# `teffects nnmatch` with the same options: the point estimate is the same as
# `Match()`'s. The standard errors differ by design: `Match()` reports the
# Abadie–Imbens variance under a homoskedastic outcome (`Var.calc = 0`),
# `teffects` and StatsPAI the heteroskedasticity-robust one with two matches
# for the conditional variances; `vce="iid"` is the homoskedastic version.

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")


def ols_table(df: pd.DataFrame, y: str, z: str, xs: list[str]) -> dict:
    """Neyman (y ~ z), Fisher (y ~ z + x) and Lin (y ~ z * scale(x)), HC2 standard errors."""
    neyman = sp.regress(f"{y} ~ {z}", data=df, robust="hc2")
    fisher = sp.regress(f"{y} ~ {z} + " + " + ".join(xs), data=df, robust="hc2")
    lin = sp.lm_lin(df, y, z, xs, vce="hc2")
    return {"neyman": (neyman.params[z], neyman.std_errors[z]),
            "fisher": (fisher.params[z], fisher.std_errors[z]),
            "lin": (lin.estimate, lin.se)}


# %% [markdown]
# ## 15.5.1 The NSW experiment
#
# Stata: `regress re78 treat ..., vce(hc2)`;
# `teffects nnmatch (re78 x*) (treat), atet biasadj(x*) metric(ivariance)`

# %%
lalonde = data("lalonde")
x_nsw = ["age", "educ", "black", "hisp", "married", "nodegr", "re74", "re75"]
tab = ols_table(lalonde, "re78", "treat", x_nsw)
for k, (b, s) in tab.items():
    globals()[f"sec15_5_nsw_{k}"] = scalars(est=b, se=s)
print(pd.DataFrame(tab, index=["est", "se"]).T)

m_nsw = sp.match(lalonde, "re78", "treat", x_nsw, method="nnmatch", estimand="ATT",
                 metric="ivariance", bias_adjust=True)
m_nsw_iid = sp.match(lalonde, "re78", "treat", x_nsw, method="nnmatch", estimand="ATT",
                     metric="ivariance", bias_adjust=True, vce="iid")
sec15_5_nsw_match = scalars(est=m_nsw.estimate, se=m_nsw.se, se_iid=m_nsw_iid.se)
print(m_nsw.estimate, m_nsw.se, m_nsw_iid.se)

# %% [markdown]
# ## 15.5.2 The LaLonde observational data (NSW treated, CPS controls)

# %%
cps = data("cps1re74")
cps["u74"] = (cps["re74"] == 0).astype(float)
cps["u75"] = (cps["re75"] == 0).astype(float)
x_cps = ["age", "educ", "black", "hispan", "married", "nodegree", "re74", "re75", "u74", "u75"]
tab = ols_table(cps, "re78", "treat", x_cps)
for k, (b, s) in tab.items():
    globals()[f"sec15_5_cps_{k}"] = scalars(est=b, se=s)
print(pd.DataFrame(tab, index=["est", "se"]).T)

m_cps = sp.match(cps, "re78", "treat", x_cps, method="nnmatch", estimand="ATT",
                 metric="ivariance", bias_adjust=True)
m_cps_iid = sp.match(cps, "re78", "treat", x_cps, method="nnmatch", estimand="ATT",
                     metric="ivariance", bias_adjust=True, vce="iid")
sec15_5_cps_match = scalars(est=m_cps.estimate, se=m_cps.se, se_iid=m_cps_iid.se)
print(m_cps.estimate, m_cps.se, m_cps_iid.se)

# %% [markdown]
# ### The matched pairs
#
# The book regresses the within-pair differences of the outcome on a constant
# and on the within-pair differences of the covariates. `sp.match` does not
# return the matched sets, so they are found here: for every treated unit the
# control(s) at the smallest inverse-variance-weighted distance, ties kept
# (Stata: `teffects nnmatch ..., generate(nn)`).

# %%
X = cps[x_cps].to_numpy(float)
w = 1 / X.var(axis=0, ddof=1)
treated = np.flatnonzero(cps["treat"] == 1)
controls = np.flatnonzero(cps["treat"] == 0)
pairs = []
for i in treated:
    d = ((X[controls] - X[i]) ** 2 * w).sum(axis=1)
    for j in controls[d <= d.min() * (1 + 1e-12)]:
        pairs.append((i, j))
pairs = np.array(pairs)
print(len(pairs), "matched pairs for", len(treated), "treated units")

y = cps["re78"].to_numpy()
pdf = pd.DataFrame(X[pairs[:, 0]] - X[pairs[:, 1]], columns=x_cps)
pdf["diff"] = y[pairs[:, 0]] - y[pairs[:, 1]]
sec15_5_pairs = sp.regress("diff ~ 1", data=pdf)
sec15_5_pairs_adj = sp.regress("diff ~ " + " + ".join(x_cps), data=pdf)
print(sec15_5_pairs.params["Intercept"], sec15_5_pairs.std_errors["Intercept"])
print(sec15_5_pairs_adj.params["Intercept"], sec15_5_pairs_adj.std_errors["Intercept"])

# %% [markdown]
# ## 15.5.3 Balance before and after matching
#
# A linear probability model of the treatment on the covariates, in the full
# sample and in the matched sample (every matched pair contributes its treated
# and its control unit, units matched more than once appear more than once).

# %%
rhs = " + ".join(x_cps)
sec15_5_balance_before = sp.regress("treat ~ " + rhs, data=cps)
matched = cps.iloc[np.r_[pairs[:, 0], pairs[:, 1]]].reset_index(drop=True)
sec15_5_balance_after = sp.regress("treat ~ " + rhs, data=matched)
print(pd.DataFrame({"before": sec15_5_balance_before.params,
                    "after": sec15_5_balance_after.params}).round(4))
