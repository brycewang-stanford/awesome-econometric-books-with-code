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
# # Chapter 13 — Standardization and the Parametric G-formula
#
# Hernán and Robins, *Causal Inference: What If*, Programs 13.1–13.4, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch13.do`](stata/ch13.do) runs `chapter13.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The book copies the data three times and averages predictions in the copies.
# `sp.margins_at(model, data, at={"qsmk": [0, 1]})` does the same, but averages
# over the estimation sample only. In NHEFS the book averages over all 1,629
# subjects, including the 63 censored ones, so there the copies are written out
# as `model.predict(data.assign(qsmk=a))`.
#
# Original code for this chapter:
# [`chapter13.ipynb`](original/python/chapter13.ipynb),
# [`chapter13.R`](original/r/chapter13.R),
# [`chapter13.sas`](original/sas/chapter13.sas) and
# [`chapter13.do`](original/stata/chapter13.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from whatif_data import read_data, boot_samples
from whatiffit import COVARS, COVAR_NAMES, Fit, pick, summ

nhefs = read_data()
model_rhs = f"qsmk + {COVARS} + qsmk:smokeintensity"
names = ["qsmk"] + COVAR_NAMES + ["qsmk:smokeintensity"]

# %% [markdown]
# ## Program 13.1 — The outcome model
#
# ```stata
# glm wt82_71 qsmk <covariates> qsmk##c.smokeintensity
# predict meanY
# ```

# %%
glm1 = sp.glm(f"wt82_71 ~ {model_rhs}", data=nhefs, family="gaussian")
ex13_1_glm = pick(glm1, names)
nhefs["meanY"] = np.asarray(glm1.predict(nhefs), float).astype("float32").astype(float)
ex13_1_meanY = summ(nhefs, ["meanY"])
ex13_1_id24770 = float(nhefs.meanY[nhefs.seqn == 24770].iloc[0])
ex13_1_observed = float(nhefs.wt82_71.mean())
print(f"predicted for subject 24770: {ex13_1_id24770:.4f}; mean prediction {nhefs.meanY.mean():.4f}")

# %% [markdown]
# ## Program 13.2 — Standardizing the data of Table 2.2

# %%
t22 = pd.DataFrame({
    "L": [0] * 8 + [1] * 12,
    "A": [0, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1],
    "Y": [0, 1, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0]})
m2 = sp.regress("Y ~ A + L + A:L", data=t22)
ex13_2_reg = m2
std2 = sp.margins_at(m2, t22, at={"A": [0, 1]})
ex13_2_observed = float(np.mean(np.asarray(m2.predict(t22))))
ex13_2_a0, ex13_2_a1 = (float(v) for v in std2["margin"])
ex13_2_diff = ex13_2_a1 - ex13_2_a0
print(std2)

# %% [markdown]
# ## Program 13.3 — The standardized mean weight gain in NHEFS

# %%
m3 = sp.regress(f"wt82_71 ~ {model_rhs}", data=nhefs)
ex13_3_reg = pick(m3, names)
ex13_3_observed = float(np.mean(np.asarray(m3.predict(nhefs))))
ex13_3_a0, ex13_3_a1 = (float(np.mean(np.asarray(m3.predict(nhefs.assign(qsmk=a))))) for a in (0, 1))
ex13_3_diff = ex13_3_a1 - ex13_3_a0
print(f"E[Y(0)] = {ex13_3_a0:.4f}, E[Y(1)] = {ex13_3_a1:.4f}, difference = {ex13_3_diff:.4f}")
print("among the uncensored (margins_at):")
print(sp.margins_at(m3, nhefs, at={"qsmk": [0, 1]}))

# %% [markdown]
# ## Program 13.4 — Bootstrap
#
# Each of the 10 resamples (the number in the book's code) is drawn once by
# `whatif_data.py`, so Stata and StatsPAI fit the same data.

# %%
def standardize(sample):
    m = sp.regress(f"wt82_71 ~ {model_rhs}", data=sample)
    a0, a1 = (float(np.mean(np.asarray(m.predict(sample.assign(qsmk=a))))) for a in (0, 1))
    return a0, a1, a1 - a0


with warnings.catch_warnings():
    warnings.simplefilter("ignore")      # the same missing-value notice in every resample
    boot = pd.DataFrame([standardize(s) for s in boot_samples("ch13", nhefs)], columns=["a0", "a1", "diff"])
for r, value in enumerate(boot["diff"], start=1):
    globals()[f"ex13_4_rep{r}"] = float(value)
for v in boot:
    globals()[f"ex13_4_mean_{v}"] = float(boot[v].mean())
    globals()[f"ex13_4_se_{v}"] = float(boot[v].std(ddof=1))
pe = pd.Series({"a0": ex13_3_a0, "a1": ex13_3_a1, "diff": ex13_3_diff})
z = 1.959963984540054
print(pd.DataFrame({"estimate": pe, "boot se": boot.std(ddof=1), "lower": pe - z * boot.std(ddof=1),
                    "upper": pe + z * boot.std(ddof=1)}).round(4))

# %%
PARITY_NOTES = {
    "ex13_2_reg": "the effects of A and A x L are exactly zero in Table 2.2: both programs return "
                  "rounding noise of order 1e-16, which compare.py measures relative to its 1e-12 floor; "
                  "standard errors and the other coefficients are identical",
}
