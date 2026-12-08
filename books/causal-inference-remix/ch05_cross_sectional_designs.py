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
# # Chapter 5 — Causal Cross-Sectional Designs
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/05-Causal_Cross_Sectional_Designs.html)),
# Chapter 5, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch05.do`](stata/ch05.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `regress y d` | `sp.regress("y ~ d")` | same |
# | `teffects nnmatch (y x) (d), atet metric(euclidean \| maha)` | `sp.match(..., method="nnmatch", metric=..., estimand="ATT")` | same |
# | `teffects nnmatch ..., biasadj(x)` | `sp.match(..., method="nnmatch", bias_adjust=[...])` | same |
# | `logit d x` | `sp.logit("d ~ x")` | same |
# | `reg y i.d [aw=ipw], robust` | `sp.regress("y ~ d", weights="ipw", robust="hc1")` | same |
# | `teffects psmatch (y) (d x, logit), atet nn(1)` | `sp.match(..., method="psm", n_matches=1, se_method="abadie_imbens_2016")` | same |
# | `teffects ra (y x) (d), atet` | `sp.g_computation(..., estimand="ATT", by_arm=True, se_method="analytic")` | same |
#
# **How the numbers compare with the book's.** The FWL example (5.9) is a
# simulation: it is drawn once with NumPy ([`rmx_data.py`](rmx_data.py)) and
# the do-file reads the same draws, so its numbers are close to the book's
# comments, not equal. Everything else uses the book's data.
#
# Original code for this chapter:
# [`05-Causal_Cross_Sectional_Designs.do`](original/05-Causal_Cross_Sectional_Designs.do)
# and [`.R`](original/05-Causal_Cross_Sectional_Designs.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from rmx_data import draws_fwl, read
from rmxfit import est, nums

# %% [markdown]
# ## 5.4 — Subclassification: the Titanic
#
# Was a first-class ticket a ticket to survival? The simple difference in
# survival between first class and the other classes, and the balance of the
# two groups on age and sex.

# %%
titanic = read("titanic.dta")
titanic["female"] = (titanic["sex"] == 0).astype(float)
titanic["d"] = (titanic["class"] == 1).astype(float)
first = titanic["d"] == 1
sec5_4_sdo = nums(ey1=titanic.loc[first, "survived"].mean(),
                  ey0=titanic.loc[~first, "survived"].mean(),
                  sdo=titanic.loc[first, "survived"].mean() - titanic.loc[~first, "survived"].mean())
sec5_4_reg = sp.regress("survived ~ d", data=titanic)
sec5_4_balance = nums(age_d1=titanic.loc[first, "age"].mean(), age_d0=titanic.loc[~first, "age"].mean(),
                      female_d1=titanic.loc[first, "female"].mean(),
                      female_d0=titanic.loc[~first, "female"].mean())
print(sec5_4_sdo.params.round(4))
print(sec5_4_balance.params.round(4))

# %% [markdown]
# First class carried more women and children, who were saved first. Within
# the four age-by-sex strata, the difference in survival is weighted by the
# share of each stratum in the whole sample (ATE), among first-class
# passengers (ATT) and among the others (ATU).

# %%
strata = {"af": (titanic["sex"] == 0) & (titanic["age"] == 1),
          "am": (titanic["sex"] == 1) & (titanic["age"] == 1),
          "cm": (titanic["sex"] == 1) & (titanic["age"] == 0),
          "cf": (titanic["sex"] == 0) & (titanic["age"] == 0)}
diff = {k: titanic.loc[s & first, "survived"].mean() - titanic.loc[s & ~first, "survived"].mean()
        for k, s in strata.items()}
w_ate = {k: s.sum() / len(titanic) for k, s in strata.items()}
w_att = {k: (s & first).sum() / first.sum() for k, s in strata.items()}
w_atu = {k: (s & ~first).sum() / (~first).sum() for k, s in strata.items()}
sec5_4_strat = nums(ate=sum(w_ate[k] * diff[k] for k in strata),
                    att=sum(w_att[k] * diff[k] for k in strata),
                    atu=sum(w_atu[k] * diff[k] for k in strata))
print(pd.DataFrame({"difference": diff, "w_ATE": w_ate, "w_ATT": w_att, "w_ATU": w_atu}).round(4))
print(sec5_4_strat.params.round(4))

# %% [markdown]
# ## 5.6 — Nearest-neighbour matching in two dimensions
#
# Thirty workers, ten trained. Each trainee is matched to the non-trainee
# closest in (age, GPA). With the raw Euclidean distance, age (measured in
# years) swamps GPA (a few points); the Mahalanobis distance scales by the
# covariance of the two.

# %%
nnd = read("nnmatch_distance.dta")
euc = sp.match(nnd, y="earnings", treat="treat", covariates=["age", "gpa"], method="nnmatch",
               metric="euclidean", estimand="ATT")
maha = sp.match(nnd, y="earnings", treat="treat", covariates=["age", "gpa"], method="nnmatch",
                metric="mahalanobis", estimand="ATT")
sec5_6_euclid = est(euc.estimate, euc.se, len(nnd))
sec5_6_maha = est(maha.estimate, maha.se, len(nnd))
print(f"ATT, Euclidean: {euc.estimate:.2f} ({euc.se:.2f}); Mahalanobis: {maha.estimate:.2f} ({maha.se:.2f})")

# %% [markdown]
# ## 5.7 — Nearest-neighbour matching by hand (`nnmatch1.do`)
#
# Four trainees and six non-trainees matched on age, with replacement. Ties
# are kept and their outcomes averaged; the ATT is 36.25.

# %%
small = pd.DataFrame({
    "person": ["Andy", "Betty", "Chad", "Doug", "Edith", "Fred", "Gina", "Hank", "Inez", "Janet"],
    "y1": [200, 250, 150, 300] + [np.nan] * 6,
    "y0": [np.nan] * 4 + [225, 500, 200, 190, 180, 140],
    "d": [1, 1, 1, 1, 0, 0, 0, 0, 0, 0],
    "age": [23, 27, 29, 22, 27, 32, 26, 26, 28, 29],
})
small["earnings"] = np.where(small["d"] == 1, small["y1"], small["y0"])
nn1 = sp.match(small, y="earnings", treat="d", covariates=["age"], method="nnmatch",
               n_matches=1, estimand="ATT")
sec5_7_nnmatch = est(nn1.estimate, nn1.se, len(small))
print(f"ATT {nn1.estimate:.2f} (SE {nn1.se:.2f})")

# %% [markdown]
# Gina and Hank are both 26, so Andy (23) and Doug (22) are each matched to
# both and their imputed $Y^0$ is the average, 195. Betty (27) is matched to
# Edith (225) and Chad (29) to Janet (140): the four individual effects are
# 5, 25, 10 and 105, whose mean is 36.25.
#
# ## 5.9 — Regression and the Frisch–Waugh–Lovell theorem (`fwl.do`)
#
# 4,000 workers, the first 1,500 treated, a true effect of 1,500. The
# coefficient on $d$ in the long regression equals the coefficient of a
# regression of earnings on the part of $d$ not explained by age and GPA.

# %%
fwl = draws_fwl()
aux = sp.regress("d ~ age + gpa", data=fwl)
fwl["dtilde"] = fwl["d"] - aux.fitted_values()
sec5_9_aux = aux
sec5_9_fwl = sp.regress("earnings ~ dtilde", data=fwl)
sec5_9_long = sp.regress("earnings ~ age + gpa + d", data=fwl)
print(f"residualised: {sec5_9_fwl.params['dtilde']:.4f}; long regression: "
      f"{sec5_9_long.params['d']:.4f}")

# %% [markdown]
# ## 5.10 — The NSW job training program (Dehejia and Wahba)
#
# First the experiment: trainees against randomized controls, and a check of
# baseline balance on 1975 earnings.

# %%
nsw = read("nsw_mixtape.dta")
sec5_10_exp = sp.regress("re78 ~ treat", data=nsw)
sec5_10_exp_re75 = sp.regress("re75 ~ treat", data=nsw)
print(f"experimental effect {sec5_10_exp.params['treat']:.2f}")

# %% [markdown]
# Then the trainees against the CPS comparison group of Dehejia and Wahba
# (2002), with their propensity-score specification.

# %%
cps = pd.concat([nsw[nsw["treat"] == 1], read("cps_mixtape.dta")], ignore_index=True)
cps["agesq"] = cps["age"] * cps["age"]
cps["agecube"] = cps["age"] * cps["age"] * cps["age"]
cps["edusq"] = cps["educ"] * cps["educ"]
cps["u74"] = np.where(cps["re74"].isna(), np.nan, (cps["re74"] == 0).astype(float))
cps["u75"] = np.where(cps["re75"].isna(), np.nan, (cps["re75"] == 0).astype(float))
cps["interaction1"] = cps["educ"] * cps["re74"]

describe = ["age", "educ", "marr", "nodegree", "black", "hisp", "re74", "re75", "u74", "u75"]
sec5_10_means_t = nums(**{v: cps.loc[cps["treat"] == 1, v].mean() for v in describe})
sec5_10_means_c = nums(**{v: cps.loc[cps["treat"] == 0, v].mean() for v in describe})
print(pd.DataFrame({"NSW trainees": sec5_10_means_t.params, "CPS": sec5_10_means_c.params}).round(2))

covs = ["age", "agesq", "agecube", "educ", "edusq", "marr", "nodegree", "black", "hisp",
        "re74", "re75", "u74", "u75", "interaction1"]
sec5_10_logit = sp.logit("treat ~ " + " + ".join(covs), data=cps)
cps["pscore"] = sec5_10_logit.predict(cps)

plt.hist(cps.loc[cps["treat"] == 1, "pscore"], bins=20, color="green", alpha=0.6, label="NSW Sample")
plt.hist(cps.loc[cps["treat"] == 0, "pscore"], bins=20, histtype="step", color="black",
         label="CPS Sample")
plt.title("Distribution of Propensity Score")
plt.legend()
plt.show()

# %% [markdown]
# ### Trimming and four estimators of the ATT
#
# The book keeps the units with a propensity score in $[0.1, 0.9]$ (Crump et
# al. 2009) and estimates the ATT four ways:
#
# 1. inverse probability weighting: weights 1 for trainees and
#    $\hat p/(1-\hat p)$ for controls, in a weighted regression with robust
#    standard errors;
# 2. propensity-score matching with one neighbour (`teffects psmatch`, which
#    refits the logit on the trimmed sample and reports the Abadie–Imbens
#    2016 standard error);
# 3. Abadie–Imbens Mahalanobis matching, without and with bias adjustment;
# 4. regression adjustment.

# %%
def att_four(data, y, covariates, prefix):
    """The book's four ATT estimators on the trimmed sample ``data``."""
    out = {}
    d = data.copy()
    d["ipw"] = d["treat"] + (1 - d["treat"]) * d["ps"] / (1 - d["ps"])
    out[f"{prefix}_ipw"] = sp.regress(f"{y} ~ treat", data=d, weights="ipw", robust="hc1")
    psm = sp.match(d, y=y, treat="treat", covariates=covariates, method="psm", n_matches=1,
                   estimand="ATT", se_method="abadie_imbens_2016")
    out[f"{prefix}_psm"] = est(psm.estimate, psm.se, len(d))
    for adj, name in ((None, "nn"), (covariates, "nn_bc")):
        nn = sp.match(d, y=y, treat="treat", covariates=covariates, method="nnmatch",
                      metric="mahalanobis", n_matches=1, estimand="ATT", bias_adjust=adj)
        out[f"{prefix}_{name}"] = est(nn.estimate, nn.se, len(d))
    ra = sp.g_computation(d, y=y, treat="treat", covariates=covariates, estimand="ATT",
                          by_arm=True, se_method="analytic")
    out[f"{prefix}_ra"] = est(ra.estimate, ra.se, len(d))
    return out


trim = cps[(cps["pscore"] >= 0.1) & (cps["pscore"] <= 0.9)].assign(ps=lambda x: x["pscore"])
four = att_four(trim, "re78", covs, "sec5_10")
globals().update(four)
print(f"{len(trim)} units with 0.1 <= p <= 0.9 ({int(trim['treat'].sum())} trainees)")
print(pd.Series({k: (v.params.iloc[-1] if k.endswith("ipw") else v.params["est"])
                 for k, v in four.items()}).round(2))

# %% [markdown]
# `sec5_10_ipw` is the regression; its coefficient on `treat` is the IPW
# estimate of the ATT. The estimates sit around the experimental \$1,794,
# far from the raw CPS comparison.
#
# ### Falsification: 1975 earnings as the outcome
#
# A placebo: fit the score without 1975 earnings (`re75`, `u75`), trim again
# and estimate the "effect" of training on 1975 earnings, which training
# taking place after 1975 cannot have changed.

# %%
covs_f = ["age", "agesq", "agecube", "educ", "edusq", "marr", "nodegree", "black", "hisp",
          "re74", "u74", "interaction1"]
sec5_10_logit_f = sp.logit("treat ~ " + " + ".join(covs_f), data=cps)
cps["new_pscore"] = sec5_10_logit_f.predict(cps)
trim_f = cps[(cps["new_pscore"] >= 0.1) & (cps["new_pscore"] <= 0.9)].assign(
    ps=lambda x: x["new_pscore"])
four_f = att_four(trim_f, "re75", covs_f, "sec5_10_falsif")
globals().update(four_f)
print(f"{len(trim_f)} units with 0.1 <= p <= 0.9")
print(pd.Series({k: (v.params.iloc[-1] if k.endswith("ipw") else v.params["est"])
                 for k, v in four_f.items()}).round(2))
