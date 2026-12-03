# %% [markdown]
# # Chapter 25 — Mendelian randomization
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 25, redone
# with StatsPAI. The book's R code is
# [`original/chapter25.R`](original/chapter25.R); the Stata reference run is
# [`stata/ch25.do`](stata/ch25.do).
#
# Summary statistics of genetic variants: their associations with BMI (the
# exposure, γ̂) and with systolic blood pressure (the outcome, Γ̂). Each
# variant gives a Wald ratio Γ̂/γ̂; the inverse-variance (Fisher) weighted
# average combines them, and weighted regressions of Γ̂ on γ̂ give the same
# estimate (no intercept) and MR-Egger (with an intercept).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statspai as sp

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")

mr = data("mr_bmisbp")
mr.columns = [c.replace(".", "_") for c in mr.columns]


def fisher_weight(est, se):
    d = np.sum(1 / se ** 2)
    return np.sum(est / se ** 2) / d, np.sqrt(1 / d)


mr["iv"] = mr.beta_outcome / mr.beta_exposure
mr["se_iv"] = mr.se_outcome / mr.beta_exposure
mr["se_iv1"] = np.sqrt(mr.se_outcome ** 2 + mr.iv ** 2 * mr.se_exposure ** 2) / mr.beta_exposure
fw = fisher_weight(mr.iv, mr.se_iv)
fw1 = fisher_weight(mr.iv, mr.se_iv1)
sec25_3_fisher = scalars(est=fw[0], se=fw[1], est1=fw1[0], se1=fw1[1])
print(fw, fw1)

# %% [markdown]
# Weighted least squares with weights 1/se(Γ̂)², without and with an
# intercept (MR-Egger).
#
# Stata: `regress beta_outcome beta_exposure [aweight = w], noconstant` and with a constant

# %%
mr["w"] = 1 / mr.se_outcome ** 2
sec25_3_ivw = sp.regress("beta_outcome ~ 0 + beta_exposure", data=mr, weights="w")
sec25_3_egger = sp.regress("beta_outcome ~ beta_exposure", data=mr, weights="w")
print(sec25_3_ivw.params, sec25_3_egger.params, sep="\n")

c = 3e-7
fig, ax = plt.subplots(figsize=(7, 5))
for _, r in mr.iterrows():
    ax.add_patch(plt.Rectangle((r.beta_exposure - c / r.se_outcome ** 2 / 2, r.beta_outcome - c / r.se_exposure ** 2 / 2),
                               c / r.se_outcome ** 2, c / r.se_exposure ** 2, alpha=.4, color="grey"))
xx = np.linspace(mr.beta_exposure.min(), mr.beta_exposure.max(), 10)
ax.plot(xx, sec25_3_egger.params["Intercept"] + sec25_3_egger.params["beta_exposure"] * xx, "k")
ax.set(xlabel=r"$\hat\gamma$", ylabel=r"$\hat\Gamma$")
ax.autoscale()
plt.show()
