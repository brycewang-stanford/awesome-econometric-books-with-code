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
# # Chapter 14 — Time-Varying Volatility and ARCH Models
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 14,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch14.do`](stata/ch14.do) runs Adkins and Hill's
# `chap14.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.garch(y, p, q)` has `p` GARCH and `q` ARCH terms (Stata's `garch(p)`
# and `arch(q)`), Stata's start-up of the recursion (`presample="stata"`)
# and, with `vce="opg"`, Stata's default variance of the estimates.
# The threshold model is reported in the GJR form,
# (α + γ·1[ε<0]) ε²: Stata's `tarch` term is on positive shocks, so
# α = arch + tarch and γ = −tarch. The do-file converts Stata's estimates
# to that form (`stata/pgjr.ado`).
#
# Original code for this chapter: [`chap14.do`](original/chap14.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import arch_sim_csv, read_data
from poefit import Fit, summ


def fit_of(r, names, rename=None) -> Fit:
    """The parameters of a GARCH fit in the order of the Stata export."""
    b, s = r.params[names], r.std_errors[names]
    if rename:
        b, s = b.set_axis(rename), s.set_axis(rename)
    return Fit(b, s, nobs=int(r.n))


# %% [markdown]
# ## Example 14.1 — Monthly returns of four stock indices

# %%
ret = read_data("returns5")
ex14_1 = summ(ret, ["nasdaq", "allords", "ftse", "nikkei"])
fig, axes = plt.subplots(2, 2, figsize=(11, 6))
for ax, v in zip(axes.ravel(), ["nasdaq", "allords", "ftse", "nikkei"]):
    ax.plot(ret[v].to_numpy(), lw=0.8)
    ax.set_title(v)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Example 14.2 — Simulated series with and without ARCH errors
#
# e_t ~ N(0, 1) (drawn once by `poe_data.arch_sim_csv`) and
# e_arch_t = e_t (1 + 0.8 e_arch_{t-1}²)^½.
# ```stata
# arch e, arch(1)
# arch e_arch, arch(1)
# ```

# %%
sim = pd.read_csv(arch_sim_csv())
ea = np.zeros(len(sim))
for t in range(1, len(sim)):
    ea[t] = sim.e[t] * np.sqrt(1 + 0.8 * ea[t - 1] ** 2)
sim["e_arch"] = ea
ex14_2_noarch = fit_of(sp.garch(sim.e, p=0, q=1, vce="opg"), ["mu", "alpha[1]", "omega"])
ex14_2_arch = fit_of(sp.garch(sim.e_arch, p=0, q=1, vce="opg"), ["mu", "alpha[1]", "omega"])

# %% [markdown]
# ## Example 14.3 — Testing for ARCH effects in BYD's returns
#
# ```stata
# regress r
# reg ehat2 L.ehat2               // T R² of this regression
# estat archlm, lags(1)
# ```

# %%
byd = read_data("byd")
ols = sp.regress("r ~ 1", data=byd)
byd["ehat2"] = (np.asarray(ols.residuals()).astype("float32").astype(float) ** 2).astype("float32").astype(float)
byd["t"] = np.arange(len(byd), dtype=float)
byd["ehat2_1"] = sp.lag(byd, "ehat2", 1, time="t")
ex14_3_aux = sp.regress("ehat2 ~ ehat2_1", data=byd)
ex14_3_lm = ex14_3_aux.nobs * ex14_3_aux.r2
ex14_3_archlm = sp.estat(ols, "archlm", lags=1, print_results=False)["statistic"]
print(f"LM test for ARCH(1): {ex14_3_lm:.4f} (estat archlm: {ex14_3_archlm:.4f})")

# %% [markdown]
# ## Examples 14.4–14.8 — ARCH(1), GARCH(1,1), T-GARCH and GARCH-in-mean
#
# ```stata
# arch r, arch(1)
# arch r, arch(1) garch(1)
# arch r, arch(1) garch(1) tarch(1)
# arch r, archm arch(1) garch(1) tarch(1)
# ```

# %%
a1 = sp.garch(byd.r, p=0, q=1, vce="opg")
g11 = sp.garch(byd.r, p=1, q=1, vce="opg")
tg = sp.garch(byd.r, p=1, q=1, model="gjr", vce="opg")
tgm = sp.garch(byd.r, p=1, q=1, model="gjr", in_mean=True, vce="opg")
ex14_4, ex14_4_ll = fit_of(a1, ["mu", "alpha[1]", "omega"]), a1.log_likelihood
ex14_6, ex14_6_ll = fit_of(g11, ["mu", "alpha[1]", "beta[1]", "omega"]), g11.log_likelihood
gjr = ["mu", "omega", "alpha[1]", "gamma[1]", "beta[1]"]
# (compare.py sets aside a term called "alpha"; the GJR terms get a trailing underscore)
ex14_7 = fit_of(tg, gjr, ["mu", "omega", "alpha_", "gamma", "beta"])
ex14_7_ll = tg.log_likelihood
ex14_8 = fit_of(tgm, ["mu", "archm"] + gjr[1:], ["mu", "archm", "omega", "alpha_", "gamma", "beta"])
ex14_8_ll = tgm.log_likelihood
print(g11.summary())

ht = pd.DataFrame({"htarch1": a1.sigma2, "htgarch": g11.sigma2, "htmgarch": tgm.sigma2})
ht = ht.astype("float32").astype(float)        # predict ..., variance stores floats
ex14_8_ht = summ(ht, list(ht))
fig, ax = plt.subplots(figsize=(9, 3.5))
ax.plot(ht.htgarch.to_numpy(), lw=0.8)
ax.set(title="Figure 14.7: conditional variance, GARCH(1,1)", xlabel="t")
plt.show()

_ll = ("ML on a flat likelihood: StatsPAI's maximum is at least as high as Stata's ({}), so the "
       "difference in the 4th digit is Stata's arch stopping slightly short of the maximum")
PARITY_NOTES = {
    "ex14_2_noarch": _ll.format("-284.9024121182 vs -284.9024121199"),
    "ex14_2_arch": _ll.format("-366.8990878884 vs -366.8990880429"),
    "ex14_6": _ll.format("-736.0281346433 vs -736.0281367836"),
    "ex14_7": _ll.format("-730.5539667277 vs -730.5539678729"),
    "ex14_8": _ll.format("-724.6549193206 vs -724.6549208441"),
    "ex14_8_ht": "the conditional variances of the ARCH(1), GARCH(1,1) and GARCH-in-mean fits above",
}
