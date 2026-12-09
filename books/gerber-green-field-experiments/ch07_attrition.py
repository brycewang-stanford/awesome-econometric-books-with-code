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
# # Chapter 7 — Attrition
#
# Gerber and Green, *Field Experiments* (2012), Chapter 7: inverse
# probability weighting in the Colombian school-voucher follow-up of Angrist
# et al. (2006) (Box 7.1, Table 7.5) and the extreme-value (Manski) bounds
# with double sampling of Table 7.6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `glm(observed ~ vouch0*sex + vouch0*phone + vouch0*age, binomial)` | `sp.logit(...)` | `logit` |
# | `summary(probobs[vouch0 == 0])` | `.predict()` and pandas | `predict`, `summarize` |
# | `lm(read ~ vouch0, weights = 1/p, subset = observed)` | `sp.regress(..., weights="wt")` | `regress read vouch0 [aw=wt] if observed` |
# | `lm(missing ~ age + sex + phone, subset = vouch0 == 0)` | `sp.regress` | `regress` |
# | Manski bounds with double sampling (`manski2`) | no StatsPAI function: NumPy | `summarize` by cell |
# | the naive (first-round) extreme-value bounds of `manski2` | `sp.attrition_bounds(method="manski", y_lower=0, y_upper=1)` | `summarize` by cell |
# | (Lee bounds, for comparison) | `sp.lee_bounds(..., se_method="analytic", trimming="leebounds")` | `leebounds` (SSC) |
#
# **Table 7.6.** The authors simulate 10,000 data sets of 10,000 subjects
# for each of 18 settings (1.8 billion draws, R's `set.seed(123)`, "a
# different seed from the one used for the published table"). Here one data
# set of setting 9 is drawn with NumPy and checked against Stata, and the
# table itself is rerun in Python with 200 simulations per setting (not
# compared: Monte Carlo means of NumPy draws).
#
# **Not covered.** Nothing else: `Table_7_6_Manski_bounds.R` is the
# `manski2` function the table `source()`s.
#
# Original code for this chapter:
# [`Angrist_et_al_AER_2006_Code_Box_7_1_Table_7_5.R`](original/Angrist_et_al_AER_2006_Code_Box_7_1_Table_7_5.R),
# [`GerberGreenBook_Chapter7_Table_7_6.R`](original/GerberGreenBook_Chapter7_Table_7_6.R),
# [`GerberGreenBook_Chapter7_Table_7_6_Manski_bounds.R`](original/GerberGreenBook_Chapter7_Table_7_6_Manski_bounds.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import bse, scalars, sim_path

# %% [markdown]
# ## Box 7.1 — inverse probability weighting (Angrist et al. 2006)
#
# ```r
# dataS <- dataR[dataR$age >= 9 & dataR$age <= 25 & dataR$checkid == 1,]
# dataS$read[is.na(dataS$read)] <- 0
# observed <- 1 - (read == 0)
# probobs <- glm(observed~(vouch0*sex)+(vouch0*phone)+(vouch0*age),family=binomial(link="logit"))$fitted
# ```
#
# The interactions are written out so that both sides list the terms in the
# same order: vouch0, sex, phone, age, then the three interactions (R's
# order).

# %%
ang = read("Angrist_et_al_AER_2006")
d = ang[(ang.age >= 9) & (ang.age <= 25) & (ang.checkid == 1)].copy()
d["read"] = d["read"].fillna(0)
d["observed"] = 1 - (d["read"] == 0).astype(int)
d["v_sex"], d["v_phone"], d["v_age"] = d.vouch0 * d.sex_name, d.vouch0 * d.phone, d.vouch0 * d.age
print(len(d), "pupils;", d.observed.sum(), "with a reading score")

ex7_1_logit = sp.logit("observed ~ vouch0 + sex_name + phone + age + v_sex + v_phone + v_age", d)
print(ex7_1_logit.summary())

# %%
d["p"] = np.asarray(ex7_1_logit.predict(d), float)
by = d.groupby("vouch0").p.agg(["min", "mean", "max"])
print(by)
ex7_1_pscore = scalars(min0=by.loc[0, "min"], mean0=by.loc[0, "mean"], max0=by.loc[0, "max"],
                       min1=by.loc[1, "min"], mean1=by.loc[1, "mean"], max1=by.loc[1, "max"])

# %% [markdown]
# The naive comparison among pupils with a score, and the same comparison
# weighted by the inverse of the probability of being observed (R's
# `lm(weights=)` is Stata's `[aw=]`).

# %%
obs = d[d.observed == 1].assign(wt=lambda x: 1 / x.p)
ex7_5_naive = sp.regress("read ~ vouch0", obs)
ex7_5_ipw = sp.regress("read ~ vouch0", obs, weights="wt", weights_as="analytic")
print(ex7_5_naive.params, ex7_5_ipw.params, sep="\n")

# %% [markdown]
# ## Table 7.5 — who is missing?

# %%
d["missing"] = 1 - d.observed
ex7_5_miss_c = sp.regress("missing ~ age + sex_name + phone", d[d.vouch0 == 0])
ex7_5_miss_t = sp.regress("missing ~ age + sex_name + phone", d[d.vouch0 == 1])
print(ex7_5_miss_c.summary(), ex7_5_miss_t.summary(), sep="\n")

# %% [markdown]
# ## Table 7.6 — extreme-value bounds with double sampling
#
# Binary potential outcomes (P(Y0 = 1) = .45, P(Y1 = 1) = .55); subjects are
# missing in a first round with probabilities that depend on their type,
# a fixed number of the missing are followed up, and some of those are still
# missing. `manski2` returns the bounds on each group's mean that impute 0
# and 1 for the subjects still missing, the "less naive" estimate that
# ignores them, and the naive bounds that use the first round only.

# %%
SETTINGS = np.array([
    [.5, .5, .5, .5, .05, .05, .05, .05, 100], [.5, .5, .5, .5, .05, .05, .05, .05, 400],
    [.5, .5, .5, .5, .25, .25, .25, .25, 100], [.5, .5, .5, .5, .25, .25, .25, .25, 400],
    [.5, .5, .5, .5, .5, .5, .5, .5, 100], [.5, .5, .5, .5, .5, .5, .5, .5, 400],
    [.5, .5, .7, .3, .05, .05, .1, 0, 100], [.5, .5, .7, .3, .05, .05, .1, 0, 400],
    [.5, .5, .7, .3, .25, .25, .3, 0, 100], [.5, .5, .7, .3, .25, .25, .3, 0, 400],
    [.5, .5, .7, .3, .5, .5, .55, .45, 100], [.5, .5, .7, .3, .5, .5, .55, .45, 400],
    [.5, .5, .7, .3, .05, .05, .05, .05, 100], [.5, .5, .7, .3, .05, .05, .05, .05, 400],
    [.5, .5, .7, .3, .25, .25, .25, .25, 100], [.5, .5, .7, .3, .25, .25, .25, .25, 400],
    [.5, .5, .7, .3, .5, .5, .5, .5, 100], [.5, .5, .7, .3, .5, .5, .5, .5, 400]])


def simulate(setting, rng, n=10_000):
    """One data set as in Table_7_6.R (treated subjects are never missing)."""
    tr = rng.binomial(1, .5, n)
    y0 = rng.binomial(1, .45, n)
    y1 = rng.binomial(1, .55, n)
    typ = np.select([(y0 == 0) & (y1 == 1), (y0 == 1) & (y1 == 0), (y0 == 0) & (y1 == 0)], [0, 1, 2], 3)
    p1, p2 = setting[:4][typ], setting[4:8][typ]
    m1 = np.where(tr == 0, rng.binomial(1, p1), 0)
    m2 = np.where((tr == 0) & (m1 == 1), rng.binomial(1, p2), 0)
    follow = np.zeros(n, int)
    for g in (0, 1):
        miss = np.flatnonzero((tr == g) & (m1 == 1))
        k = min(len(miss), int(np.floor(len(miss) * min(setting[8] / max(len(miss), 1), 1))))
        follow[rng.choice(miss, k, replace=False)] = 1
    y = np.where(m1 == 0, np.where(tr == 1, y1, y0), np.nan)
    y = np.where((follow == 1) & (m2 == 0), np.where(tr == 1, y1, y0), y)
    return pd.DataFrame({"Tr": tr, "Y0": y0, "Y1": y1, "M1": m1, "M2": m2, "follow": follow, "Y": y})


def manski2(df):
    """The authors' manski2(): bounds with the followed-up subjects (NumPy)."""
    out = {}
    for g, s in ((1, "Tr"), (0, "Co")):
        x = df[df.Tr == g]
        w1 = np.mean(x.M1 == 0)
        w2 = np.mean((x.M1 == 1) & (x.M2 == 0))
        w3 = np.mean((x.M1 == 1) & (x.M2 == 1))
        m1 = x.Y[x.M1 == 0].mean()
        f = x[(x.follow == 1) & (x.M2 == 0)]
        m2 = f.Y.mean() if len(f) else 0.0
        out[f"lo_{s}"] = w1 * m1 + w2 * m2
        out[f"hi_{s}"] = w1 * m1 + w2 * m2 + w3
        out[f"lessnaive_{s}"] = (w1 * m1 + w2 * m2) / (w1 + w2)
        out[f"naive_lo_{s}"] = m1 * w1
        out[f"naive_hi_{s}"] = m1 * w1 + (w2 + w3)
    out["ate_lo"] = out["lo_Tr"] - out["hi_Co"]
    out["ate_hi"] = out["hi_Tr"] - out["lo_Co"]
    out["ate_lessnaive"] = out["lessnaive_Tr"] - out["lessnaive_Co"]
    return out


one = simulate(SETTINGS[8], np.random.default_rng(123))
one.to_csv(sim_path("ch07_attrition_one.csv"), index=False, float_format="%.17g")
ex7_6_one = scalars(**manski2(one))
print(ex7_6_one)

# %% [markdown]
# StatsPAI has no double-sampling bounds (`sp.attrition_bounds` says so);
# `sp.manski_bounds` bounds the effect of a treatment that was *not*
# randomized (the outcome observed for everyone). For attrition StatsPAI has
# the extreme-value bounds on the first-round data, `manski2`'s naive bounds
# on the effect (`sp.attrition_bounds(method="manski")`, the missing
# outcomes set to 0 and to 1), and Lee's (2009) trimming bounds, which
# assume monotone attrition (here the treated are never missing):

# %%
first = one.assign(y1st=np.where(one.M1 == 0, np.where(one.Tr == 1, one.Y1, one.Y0), np.nan))
lee = sp.lee_bounds(first, "y1st", "Tr", se_method="analytic", trimming="leebounds")
print(lee.summary())
ex7_6_lee = bse(["lower", "upper"], [lee.model_info["lower_bound"], lee.model_info["upper_bound"]],
                [lee.model_info["se_lower"], lee.model_info["se_upper"]])
print(ex7_6_lee)
# Stata: the naive bounds of manski2, naive_lo_Tr - naive_hi_Co and naive_hi_Tr - naive_lo_Co
mb = sp.attrition_bounds(first, "y1st", "Tr", method="manski", y_lower=0, y_upper=1)
ex7_6_manski = scalars(lower=mb["lower_bound"], upper=mb["upper_bound"])
print(ex7_6_manski)

# %% [markdown]
# ### The table (200 simulations per setting, NumPy draws)

# %%
rng = np.random.default_rng(123)
rows = []
for k, setting in enumerate(SETTINGS, 1):
    res = []
    for _ in range(200):
        df = simulate(setting, rng)
        r = manski2(df)
        naive = df.Y[(df.Tr == 1) & (df.M1 == 0)].mean() - df.Y[(df.Tr == 0) & (df.M1 == 0)].mean()
        res.append([naive, r["naive_lo_Tr"] - r["naive_hi_Co"], r["naive_hi_Tr"] - r["naive_lo_Co"],
                    r["ate_lessnaive"], r["ate_lo"], r["ate_hi"]])
    res = np.array(res)
    rows.append([k, res[:, 0].mean(), res[:, 0].std(ddof=1), res[:, 1].mean(), res[:, 2].mean(),
                 res[:, 3].mean(), res[:, 3].std(ddof=1), res[:, 4].mean(), res[:, 5].mean()])
table76 = pd.DataFrame(rows, columns=["setting", "naive", "sd naive", "naive lo", "naive hi",
                                      "less naive", "sd less naive", "bound lo", "bound hi"]).round(4)
print(table76.to_string(index=False))
