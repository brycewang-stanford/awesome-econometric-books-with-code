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
# # Chapter 5 — Health and lifestyles: mortality, self-assessed health and behaviour
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The Health and Lifestyle Survey (HALS, 1984–85), with deaths to 2005: does
# not smoking (`nsmoker`) and prudent drinking (`alqprud`) lower mortality,
# given social class, education and self-assessed health (`sah`)? The chapter
# describes the data, fits univariate probits of death (Tables 5.1–5.2) and
# a four-equation multivariate probit, and reports average partial effects
# (Table 5.5). The Stata reference run is [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `pcorr x z1 z2` | `sp.regress` residuals, then their correlation |
# | `tab x death, chi2` | `sp.tab(d, x, "death", output="dataframe").attrs["test"]` |
# | `proportion death, over(x)` | group means (`by_stats`) |
# | `probit death ...`; `test yhat2 = 0`; `estimates stats` | `sp.probit`, `sp.test`, `model_info` (AIC, BIC) |
# | `APE_probit.do` (counterfactual predictions) | `sp.probit` coefficients, predictions with the regressors switched on and off |
#
# Every number agrees with Stata 18.
#
# **Not covered.** The four-equation multivariate probit `mvprobit`
# (Tables 5.3–5.4, simulated maximum likelihood with GHK draws), its likelihood
# ratio tests and `APE_mvprobit.do`: StatsPAI has a two-equation `sp.biprobit`
# and a Bayesian `sp.bayes_mvprobit`, but StatsPAI 1.48.0 has no classical
# multivariate probit. The tabulation of causes of death needs Stata's `icd9`
# coding of `ucause` and is left out.
#
# Original code for this chapter: [`AHE_2ed_Ch_5.do`](original/AHE_2ed_Ch_5.do),
# [`APE_probit.do`](original/APE_probit.do) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from ahefit import by_stats, ic, scalars, summ
from ahe_data import read

d = read("ch5")
xvars = ("death sah nsmoker alqprud sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth married widow divorce "
         "seprd single full part unemp sick retd keephse wkshft1 wales north nwest yorks wmids emids anglia "
         "swest london scot rural suburb ethwheur male height age age2 housown hou smother mothsmo fathsmo "
         "bothsmo alpa alma").split()

# %% [markdown]
# ## Section 5.2 — The sample
# Stata: `summ $xvars`

# %%
sec5_2_summ = summ(d, xvars)
print(sec5_2_summ.params.filter(like="mean_").round(3).to_string())

# %% [markdown]
# ## Section 5.3 — Lifestyles, socioeconomic status and health
# Stata: `pcorr nsmoker sc12 sc45` (and education, and health on lifestyles). The partial
# correlation of `x` and `z1` given the other variables is the correlation of their residuals
# from regressions on those variables.

# %%
def pcorr(data, x, zs):
    s = data.dropna(subset=[x] + zs)
    out = {}
    for z in zs:
        rest = [w for w in zs if w != z]
        ex = sp.regress(f"{x} ~ " + " + ".join(rest), s).residuals()
        ez = sp.regress(f"{z} ~ " + " + ".join(rest), s).residuals()
        out[z] = float(np.corrcoef(ex, ez)[0, 1])
    return scalars(**out)


# %%
for x in ("nsmoker", "alqprud"):
    globals()[f"sec5_3_pcorr_sc_{x}"] = pcorr(d, x, ["sc12", "sc45"])
    globals()[f"sec5_3_pcorr_ed_{x}"] = pcorr(d, x, ["lhqdg", "lhqhndA", "lhqoth", "lhqnone"])
sec5_3_pcorr_death = pcorr(d, "death", ["nsmoker", "alqprud"])
sec5_3_pcorr_sah = pcorr(d, "sah", ["nsmoker", "alqprud"])
print(sec5_3_pcorr_ed_nsmoker.params.round(4).to_string())

# %% [markdown]
# Means by the number of healthy behaviours, chi-squared tests of independence and death rates
# by group. Stata: `summ $subvars if sumls==k`; `tab x death, chi2`; `proportion death, over(x)`

# %%
d["sumls"] = d[["nsmoker", "alqprud"]].sum(axis=1, min_count=1)
subvars = ("death sah sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth full part unemp sick retd keephse "
           "wkshft1 male age").split()
sec5_3_ls0 = summ(d[d["sumls"] == 0], subvars)
sec5_3_ls1 = summ(d[d["sumls"] == 1], subvars)
sec5_3_ls2 = summ(d[d["sumls"] == 2], subvars)
for x in ("nsmoker", "alqprud"):
    for h in ("death", "sah"):
        t = sp.tab(d, x, h, output="dataframe").attrs["test"]
        globals()[f"sec5_3_chi2_{x}_{h}"] = scalars(chi2=t["chi2"], p=t["pvalue"])
for x in ("sc12", "sc3", "sc45", "lhqdg", "lhqhndA", "lhqO", "lhqnone", "male", "sah"):
    globals()[f"sec5_3_rate_{x}"] = by_stats(d, "death", x, stats=("N", "mean"))
print(sec5_3_chi2_nsmoker_death.params.to_string())
print(sec5_3_rate_sc45.params.to_string())

# %% [markdown]
# ## Section 5.4 — Probit models of mortality (Tables 5.1 and 5.2)
# Stata: `probit death sah nsmoker alqprud $xvar2 $smiv $driv`; a RESET-type test
# (`predict yhat, xb`; add `yhat^2`; `test yhat2 = 0`); `estimates stats m1 m2`

# %%
xvar1 = ("sc12 sc45 lhqdg lhqhndA lhqnone lhqoth part unemp sick retd keephse wkshft1 rural suburb ethwheur "
         "height male age age2").split()
xvar2 = ("sc12 sc45 lhqdg lhqhndA lhqnone lhqoth widow divorce seprd single part unemp sick retd keephse "
         "wkshft1 wales north nwest yorks wmids emids anglia swest london scot rural suburb ethwheur housown "
         "hou height male age age2").split()
smiv = "smother mothsmo fathsmo bothsmo".split()
driv = "alpa alma".split()


def probit_reset(y, xs):
    r = sp.probit(f"{y} ~ " + " + ".join(xs), d)
    s = d.dropna(subset=[y] + xs).copy()
    s["yhat2"] = (r.params.iloc[0] + s[xs].to_numpy(float) @ r.params[xs].to_numpy()) ** 2
    r2 = sp.probit(f"{y} ~ " + " + ".join(xs + ["yhat2"]), s)
    return r, ic(r), sp.test(r2, "yhat2 = 0")


sec5_4_t51, sec5_4_t51_ic, sec5_4_t51_reset = probit_reset("death", ["sah", "nsmoker", "alqprud"] + xvar2 + smiv + driv)
sec5_4_t52, sec5_4_t52_ic, sec5_4_t52_reset = probit_reset("death", ["sah", "nsmoker", "alqprud"] + xvar1)
print(sec5_4_t52.summary())
print(pd.DataFrame({"Table 5.1": sec5_4_t51_ic.params, "Table 5.2": sec5_4_t52_ic.params}).round(2))

# %% [markdown]
# ### Single-equation probits of the four outcomes
# Their log likelihoods add up to the restricted likelihood of the book's exogeneity test of the
# multivariate probit. Stata: `probit sah nsmoker alqprud $xvar2`; `probit nsmoker $xvar2 $smiv`;
# `probit alqprud $xvar2 $driv`

# %%
sec5_4_sah = sp.probit("sah ~ " + " + ".join(["nsmoker", "alqprud"] + xvar2), d)
sec5_4_nsmoker = sp.probit("nsmoker ~ " + " + ".join(xvar2 + smiv), d)
sec5_4_alqprud = sp.probit("alqprud ~ " + " + ".join(xvar2 + driv), d)
lls = [m.model_info["ll"] for m in (sec5_4_t52, sec5_4_sah, sec5_4_nsmoker, sec5_4_alqprud)]
sec5_4_ll = scalars(l1=lls[0], l2=lls[1], l3=lls[2], l4=lls[3], restricted=sum(lls))
print(round(sum(lls), 3))

# %% [markdown]
# ## Section 5.5 — Average partial effects (Table 5.5)
# `APE_probit.do`: for each regressor (or group of mutually exclusive dummies) the mean over
# the sample of Φ(x'b with the dummy on, the rest of its group off) − Φ(x'b with the group off);
# for height and age, one unit more (with `age2 = age²/100`). Stata:
# `qui probit death sah nsmoker alqprud $xvar1`; `do APE_probit.do` (and without the lifestyles)

# %%
GROUPS = [["sc12", "sc45"], ["lhqdg", "lhqhndA", "lhqnone", "lhqoth"],
          ["part", "unemp", "sick", "retd", "keephse", "wkshft1"], ["sah"], ["nsmoker"], ["alqprud"],
          ["ethwheur"], ["male"], ["rural", "suburb"]]


def ape(r, xs):
    b = r.params
    s = d.dropna(subset=xs).copy()

    def index(frame):
        return b.iloc[0] + frame[xs].to_numpy(float) @ b[xs].to_numpy()

    out = {}
    for grp in GROUPS:
        for x in grp:
            base = s.copy()
            base[grp] = 0
            alt = base.copy()
            alt[x] = 1
            on = norm.cdf(index(alt)) if x in xs else norm.cdf(index(base))
            out[x] = float(np.mean(on - norm.cdf(index(base))))
    ref = norm.cdf(index(s))
    alt = s.copy()
    alt["height"] = alt["height"] + 1
    out["height"] = float(np.mean(norm.cdf(index(alt)) - ref))
    alt = s.copy()
    alt["age"] = alt["age"] + 1
    alt["age2"] = (alt["age"].astype(np.float32).astype(float) ** 2 / 100).astype(np.float32).astype(float)
    out["age"] = float(np.mean(norm.cdf(index(alt)) - ref))
    return scalars(**out)


sec5_5_ape_full = ape(sec5_4_t52, ["sah", "nsmoker", "alqprud"] + xvar1)
sec5_5_ape_short = ape(sp.probit("death ~ " + " + ".join(xvar1), d), xvar1)
print(pd.DataFrame({"with lifestyles": sec5_5_ape_full.params, "without": sec5_5_ape_short.params}).round(4))
