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
# # Chapter 7 — Difference-in-Differences
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 7, R examples
# 38–41, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) is the author's Stata version
# of the examples; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(Y ~ D + T + D:T)`, `cluster.vcov(cluster = cbd)` | `sp.regress(..., cluster="cbd")` | `regress, vce(cluster cbd)` |
# | `didweight(y, d, t, x, boot = 399, cluster)` (causalweight) | — | — |
# | `att_gt(..., xformla = ~lpop)`, `aggte` (did) | `sp.callaway_santanna(..., estimator="dr")`, `sp.aggte(type="group")` | `csdid`, `estat group` |
# | `CiC(rprice ~ nearinc, ...)` (qte) | `sp.cic(...)` | `cic continuous` |
#
# **How the numbers compare with the book's.** `aggte` and `att_gt` report
# multiplier-bootstrap standard errors in R (random); StatsPAI and `csdid`
# report the analytic influence-function ones, which are compared.
#
# **Not covered.**
# - Example 39: `causalweight::didweight` (inverse probability weighting
#   DiD for repeated cross-sections with covariates, clustered bootstrap).
#   `didweight` reweights each of the three comparison cells (treated
#   before, controls before and after) to the treated-after cell with its
#   own probit score and drops scores beyond 0.05; StatsPAI 1.48.0 has no
#   such estimator (`sp.drdid(est_method="ipw")` is the Abadie /
#   Sant'Anna–Zhao IPW DiD with one logit score of the treatment group), and
#   the author gives no Stata code, so the example is left out.
# - Pictures (`ggdid`, `ggqte`) are drawn with matplotlib.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L375-L414),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L402-L445)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hca_data import read
from hcafit import Fit, nums

# %% [markdown]
# ## Example 38 — The DiD regression
#
# House prices near an incinerator (`kielmc`): `nearinc` marks the houses
# near the site, `y81` the year after it was built (1981 vs 1978). The
# interaction is the DiD estimate; the standard errors are clustered by the
# distance to the city centre (`cbd`), as in the book.

# %%
kielmc = read("kielmc")
kielmc["interact"] = kielmc["nearinc"] * kielmc["y81"]
ex7_38 = sp.regress("rprice ~ nearinc + y81 + interact", data=kielmc, cluster="cbd")
ex7_38.params.index = ["_cons", "D", "T", "interact"]
ex7_38.std_errors.index = ex7_38.params.index
print(pd.DataFrame({"coef": ex7_38.params, "cluster SE": ex7_38.std_errors}).round(2))

# %% [markdown]
# ## Example 40 — Staggered adoption (Callaway and Sant'Anna)
#
# County teen employment (`mpdta`, 500 counties, 2003–2007) and minimum-wage
# increases in 2004, 2006 or 2007; the doubly robust ATT for every cohort
# $g$ and year $t$ with log population as the covariate, the never-treated
# as controls and the varying base period (R `did`'s defaults), standard
# errors clustered by county.

# %%
mpdta = read("mpdta")
cs = sp.callaway_santanna(mpdta, y="lemp", g="first.treat", t="year", i="countyreal",
                          x=["lpop"], estimator="dr", control_group="nevertreated",
                          base_period="varying", clustervars="countyreal")
gt = cs.detail
print(gt[["group", "time", "att", "se"]].round(4).to_string(index=False))


def csdid_name(g: int, t: int) -> str:
    """csdid's column name of ATT(g, t): the base and the current year."""
    base = t - 1 if t < g else g - 1
    return f"g{g}_t_{base}_{t}"


names = [csdid_name(int(g), int(t)) for g, t in zip(gt["group"], gt["time"])]
ex7_40 = Fit(pd.Series(gt["att"].to_numpy(), index=names),
             pd.Series(gt["se"].to_numpy(), index=names), nobs=len(mpdta))

# %% [markdown]
# The ATT averaged within each cohort over its post-treatment years, and
# over the cohorts (`aggte(out)`'s default `type = "group"`). The cohort
# shares are held fixed in the overall standard error (`share_variance=False`),
# which is `estat group`'s convention; R `did` adds their sampling
# variability.

# %%
grp = sp.aggte(cs, type="group", share_variance=False)
print(f"average ATT {grp.estimate:.4f} (SE {grp.se:.4f})")
print(grp.detail.round(4).to_string(index=False))
ex7_40_group = Fit(
    pd.Series([grp.estimate, *grp.detail["att"]],
              index=["GAverage", *[f"G{int(g)}" for g in grp.detail["group"]]]),
    pd.Series([grp.se, *grp.detail["se"]],
              index=["GAverage", *[f"G{int(g)}" for g in grp.detail["group"]]]),
)

fig, ax = plt.subplots(figsize=(7, 4))
for g, d in gt.groupby("group"):
    ax.errorbar(d["time"] + (g - 2005) * 0.05, d["att"], yerr=1.96 * d["se"], fmt="o",
                capsize=2, label=f"cohort {int(g)}")
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("year")
ax.set_ylabel("ATT(g, t)")
ax.legend()
plt.show()

# %% [markdown]
# ## Example 41 — Changes-in-changes
#
# Athey and Imbens (2006) on `kielmc`: the counterfactual 1981 price
# distribution of the houses near the incinerator maps their 1978
# distribution through the change in the distribution of the other houses.
# The average effect on the treated and the quantile effects at 5%, …, 95%.

# %%
kielmc["T"] = (kielmc["year"] == 1981).astype(float)
taus = [round(0.05 * i, 2) for i in range(1, 20)]
cic = sp.cic(kielmc, y="rprice", group="nearinc", time="T", quantiles=taus, n_boot=200, seed=1)
qte = cic.detail
print(f"ATT {cic.estimate:.2f}")
print(qte.round(2).to_string(index=False))
ex7_41 = nums(continuous_mean=cic.estimate,
              **{f"continuous_q{int(round(100 * t))}": v for t, v in zip(taus, qte.iloc[:, 1])})

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(taus, qte.iloc[:, 1], "o-", color="black")
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("tau")
ax.set_ylabel("QTET")
plt.show()

# %% [markdown]
# ## Notes on the comparison

# %%
PARITY_NOTES = {
    "ex7_41": "Changes-in-changes: StatsPAI's ATT 957.35 is the Athey-Imbens estimator computed "
              "directly from the four empirical distributions and equals R qte::CiC in the book "
              "(957.3461); Stata's cic reports 1342.02 for the mean. 17 of the 19 quantile effects "
              "agree; at tau = 0.45 and 0.65, where tau times the size of the treated 1981 group "
              "(40) is a whole number, the programs pick neighbouring order statistics (Stata "
              "1920.12 and 8448.54, StatsPAI -384.03 and 6912.45), a tie convention of the "
              "empirical quantile function. R's CiC uses yet another quantile rule and differs "
              "from both at several quantiles (-384.03 and 11328.73 at these two).",
}
