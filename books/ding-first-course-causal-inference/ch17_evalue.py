# %% [markdown]
# # Chapter 17 — Sensitivity analysis: the E-value
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 17, redone
# with StatsPAI. The book's R code is
# [`original/chapter17.R`](original/chapter17.R); the Stata reference run is
# [`stata/ch17.do`](stata/ch17.do).
#
# The E-value of a risk ratio RR > 1 is RR + sqrt(RR (RR − 1)): the strength
# of association an unmeasured confounder would need with both the treatment
# and the outcome to explain the observed RR away. `sp.evalue` computes it
# for an estimate and the confidence limit closer to one.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statspai as sp

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 17.3 Smoking and lung cancer (Hammond and Horn, 1958)
#
# |           | lung cancer | no lung cancer |
# |-----------|------------:|---------------:|
# | smoker    | 397         | 78,557         |
# | nonsmoker | 51          | 108,778        |
#
# Stata: `csi 397 51 78557 108778` gives the risk ratio and its CI.

# %%
p1, p0 = 397 / (397 + 78557), 51 / (51 + 108778)
rr = p1 / p0
se = np.sqrt(1 / 397 + 1 / 51 - 1 / (397 + 78557) - 1 / (51 + 108778))
lower, upper = np.exp(np.log(rr) - 1.96 * se), np.exp(np.log(rr) + 1.96 * se)
ev = sp.evalue(rr, ci=(lower, upper), measure="RR")
sec17_3_smoking = scalars(rr=rr, lower=lower, upper=upper,
                          evalue=ev["evalue_estimate"], evalue_lower=ev["evalue_ci"])
print(rr, lower, ev["evalue_estimate"], ev["evalue_ci"])

# Figure 17.1: the curve RR_ZU * RR_UY / (RR_ZU + RR_UY - 1) = RR
fig, ax = plt.subplots(figsize=(6, 6))
for r, ls in ((rr, "-"), (lower, "--")):
    x = np.arange(r + 0.01, 40, 0.01)
    ax.plot(x, r * (r - 1) / (x - r) + r, ls, color="k")
    h = r + np.sqrt(r * (r - 1))
    ax.plot(h, h, "ko")
    ax.annotate(f"({h:.2f}, {h:.2f})", (h + 1, h))
ax.set(xlim=(0, 40), ylim=(0, 40), xlabel=r"$RR_{ZU}$", ylabel=r"$RR_{UY}$")
plt.show()

# %% [markdown]
# ## 17.4.2 Preterm birth and the mother's age (NCHS 2003)
#
# A logit of preterm birth on whether the mother is above 35 and other
# covariates, 3.9 million births. The outcome is rare, so the odds ratio is
# read as a risk ratio (`measure="OR", rare=True`).
#
# Stata: `logit PTbirth ageabove35 mar smoking drinking somecollege hispanic black nativeamerican asian`

# %%
nchs = data("NCHS2003")
sec17_4_logit = sp.logit("PTbirth ~ ageabove35 + mar + smoking + drinking + somecollege"
                         " + hispanic + black + nativeamerican + asian", data=nchs)
b, s = sec17_4_logit.params["ageabove35"], sec17_4_logit.std_errors["ageabove35"]
or_est, or_lo, or_hi = np.exp(b), np.exp(b - 1.96 * s), np.exp(b + 1.96 * s)
ev = sp.evalue(or_est, ci=(or_lo, or_hi), measure="OR", rare=True)
sec17_4_evalue = scalars(odds_ratio=or_est, lower=or_lo,
                         evalue=ev["evalue_estimate"], evalue_lower=ev["evalue_ci"])
print(or_est, ev["evalue_estimate"], or_lo, ev["evalue_ci"])

fig, axes = plt.subplots(1, 3, figsize=(10, 3))
for ax, top in zip(axes, (1.5, 3, 10)):
    r = np.arange(1, top + 1e-9, 0.01)
    ax.plot(r, r + np.sqrt(r * (r - 1)), "k")
    ax.set(xlabel="RR", ylabel="E-value")
plt.tight_layout()
plt.show()
