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
# # Chapter 3 — Potential Outcomes and Randomization
#
# Scott Cunningham, *Causal Inference: The Remix* (Yale University Press,
# 2026; [online](https://mixtape.scunning.com/03-Potential_Outcomes_and_Randomization.html)),
# Chapter 3, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `reg y vents, robust` | `sp.regress("y ~ vents", robust="hc1")` | same |
# | `areg y x, absorb(county_time) cluster(hhid)` | `sp.regress("y ~ x + C(county_time)", cluster="hhid")` | `areg` |
# | `combin id, k(4)` + difference in means | `sp.fisher_exact(..., statistic="ate")` (all 70 assignments) | `combin` |
# | `ksmirnov y, by(d) exact` | `sp.ksmirnov(df, y="y", by="d")` | `ksmirnov` |
# | 999 random re-assignments (Thornton) | `sp.fisher_exact(..., n_perm=1000)` | the book's loop |
#
# **How the numbers compare with the book's.** The doctor simulations draw
# with Stata's random number generator, which NumPy cannot reproduce. The
# same process is drawn once with NumPy ([`rmx_data.py`](rmx_data.py)) and
# the do-file reads those draws, so both programs estimate on the same
# numbers; the book's printed values (ATE 0.59 and so on) are close, not equal.
#
# **Not covered.** The exact p-value of `ksmirnov, exact`: `sp.ksmirnov`
# 1.47.0 reports only the asymptotic p-value (the statistic and that p-value
# are compared). `sp.ksmirnov(..., exact=True)` is on StatsPAI's main branch
# (1.48.0), not yet on PyPI when this was run.
#
# Original code for this chapter:
# [`03-Potential_Outcomes_and_Randomization.do`](original/03-Potential_Outcomes_and_Randomization.do)
# and [`.R`](original/03-Potential_Outcomes_and_Randomization.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from rmx_data import draws_doctor, read
from rmxfit import Fit, nums

PARITY_MC = {"sec3_7_thornton_p": 1000}

# %% [markdown]
# ## 3.3 — The perfect doctor (`perfect_doctor.do`)
#
# 100,000 patients with potential life spans with ($Y^1$) and without ($Y^0$)
# a ventilator. A perfect doctor puts on a ventilator exactly those who gain
# from it. The simple difference in mean outcomes (SDO) then equals the ATE
# plus selection bias plus heterogeneous-treatment-effect bias:
# $SDO = ATE + (E[Y^0|D=1] - E[Y^0|D=0]) + (1-\pi)(ATT - ATU)$.

# %%
def doctor(df: pd.DataFrame, vents: np.ndarray):
    df = df.assign(delta=df["y1"] - df["y0"], vents=vents.astype(float))
    df["y"] = df["vents"] * df["y1"] + (1 - df["vents"]) * df["y0"]
    t = df["vents"] == 1
    ate, att, atu = df["delta"].mean(), df.loc[t, "delta"].mean(), df.loc[~t, "delta"].mean()
    sb = df.loc[t, "y0"].mean() - df.loc[~t, "y0"].mean()
    pi = df["vents"].mean()
    params = nums(ate=ate, att=att, atu=atu, selection_bias=sb, pi=pi,
                  sdo=ate + sb + (1 - pi) * (att - atu))
    return df, params


draws = draws_doctor()
perfect, sec3_3_perfect_params = doctor(draws, (draws["y1"] - draws["y0"]).to_numpy() > 0)
sec3_3_perfect_reg = sp.regress("y ~ vents", data=perfect, robust="hc1")
print(sec3_3_perfect_params.params.round(4))
print(sec3_3_perfect_reg.summary())

# %% [markdown]
# The regression coefficient is the SDO, and the decomposition adds up to it
# exactly: a large negative selection bias (those who need a ventilator would
# die sooner without one) hides a large positive ATT.
#
# ## 3.3 — The bad doctor (`bad_doctor.do`)
#
# The same patients, but the doctor ventilates the first 50,000 regardless of
# need: assignment is independent of the potential outcomes, so selection
# bias and heterogeneity bias vanish (up to sampling noise) and the SDO
# estimates the ATE.

# %%
bad, sec3_3_bad_params = doctor(draws, np.arange(len(draws)) < 50_000)
sec3_3_bad_reg = sp.regress("y ~ vents", data=bad, robust="hc1")
print(sec3_3_bad_params.params.round(4))
print(sec3_3_bad_reg.summary())

# %% [markdown]
# ## 3.6 — Jensen and Miller (2008): Giffen behaviour (`giffen.do`)
#
# Table 3 of Jensen and Miller, Hunan province, rice: the percentage change in
# household rice consumption on the percentage change in the price subsidy,
# with county-by-time fixed effects and standard errors clustered by
# household. Column 1 is the full sample; columns 2–4 split it by the share
# of calories from staples.
#
# `areg` is OLS with the absorbed dummies; its clustered standard errors are
# those of the regression with the dummies written out, which is what
# `sp.regress` with `C(county_time)` computes (18 county-time cells).

# %%
giffen = read("Giffen.dta")
hunan = giffen[(giffen["province"] == "Hunan") & (giffen["person_id"] == giffen["min_p"])]
rhs = "pct_ch_sub_rice_arc + pct_ch_hh_pay + pct_ch_hh_nonwage + pct_ch_hh_people + C(county_time)"
share = hunan["hh_staple_calorie_share_1"].astype(float)  # compare in double, as Stata does
columns = {
    "sec3_6_giffen_c1": hunan,
    "sec3_6_giffen_c2": hunan[share <= 0.8],
    "sec3_6_giffen_c3": hunan[(share > 0.8) | share.isna()],  # Stata: missing > .8 is true
    "sec3_6_giffen_c4": hunan[(share >= 0.6) & (share <= 0.8)],
}
xs = ["pct_ch_sub_rice_arc", "pct_ch_hh_pay", "pct_ch_hh_nonwage", "pct_ch_hh_people"]
for name, sample in columns.items():
    fit = sp.regress(f"pct_ch_hh_rice ~ {rhs}", data=sample, cluster="hhid")
    globals()[name] = Fit(fit.params[xs], fit.std_errors[xs], int(fit.nobs))
print(pd.DataFrame({k: [globals()[k].params["pct_ch_sub_rice_arc"],
                        globals()[k].std_errors["pct_ch_sub_rice_arc"], int(globals()[k].nobs)]
                    for k in columns}, index=["subsidy", "se", "N"]).round(3))

# %% [markdown]
# `hh_staple_calorie_share_1` is stored as a float, and Stata compares it
# with the double 0.8: the two households stored at 0.8 (0.800000012) fall in
# column 3. pandas would compare a float32 column with 0.8 in single
# precision and leave them out of both columns 2 and 3, so the share is cast
# to double first. In Stata a missing value is larger than any number, so
# `hh_staple_calorie_share_1>.8` also keeps the two households with no
# calorie share: the book's column 3 has 261 households, not 259. The script
# follows the book's code (a trap in the code, not in StatsPAI).
#
# Only the four regressors are compared: `areg` does not report the 17
# county-time dummies, and its constant is the one of the demeaned
# regression, not the reference cell's.
#
# ## 3.7 — Exact randomization inference (`ri.do`)
#
# Eight people, four treated. Under Fisher's sharp null every one of the
# $\binom{8}{4} = 70$ assignments is equally likely, and the exact p-value is
# the share of assignments whose difference in means is at least the
# observed one.

# %%
ri = read("ri.dta")
ri_test = sp.fisher_exact(ri, y="y", treatment="d", statistic="ate", seed=1)
sec3_7_ri = nums(ate=ri_test.statistic, p_one=ri_test.p_one_sided, p_two=ri_test.p_value,
                 n_assign=ri_test.n_perm)
print(sec3_7_ri.params)

# %% [markdown]
# The book ranks the 70 statistics with `gsort -ate` and reports rank/70 (0.6
# in its comment). Six assignments tie with the observed value, so the rank
# depends on how `gsort` orders the ties; the share of assignments with a
# statistic at least as large (30/70) is the unambiguous version and is what
# both programs report here.
#
# ### Kolmogorov–Smirnov: a different test statistic
#
# A difference in means misses effects that change the spread but not the
# mean. The KS statistic is the largest gap between the two empirical
# distribution functions.

# %%
ks = pd.DataFrame({
    "d": [0] * 20 + [1] * 20,
    "y": [0.22, -0.87, -2.39, -1.79, 0.37, -1.54, 1.28, -0.31, -0.74, 1.72,
          0.38, -0.17, -0.62, -1.10, 0.30, 0.15, 2.30, 0.19, -0.50, -0.09,
          -5.13, -2.19, -2.43, -3.83, 0.50, -3.25, 4.32, 1.63, 5.18, -0.43,
          7.11, 4.87, -3.10, -5.81, 3.76, 6.31, 2.58, 0.07, 5.76, 3.50],
})
ks_test = sp.ksmirnov(ks, y="y", by="d")
print(ks_test)
sec3_7_ks = nums(D=ks_test.statistic, p=ks_test.pvalue)

for g, label, ls in [(1, "Treatment", "-"), (0, "Control", "--")]:
    y = np.sort(ks.loc[ks["d"] == g, "y"])
    plt.step(y, np.arange(1, len(y) + 1) / len(y), where="post", ls=ls, label=label)
plt.title("Kolmogorov-Smirnov test: eCDF")
plt.xlabel("y")
plt.ylabel("eCDF")
plt.legend()
plt.show()

# %% [markdown]
# ### Approximate p-values: Thornton (2008) (`thornton_ri.do`)
#
# Cash incentives to learn one's HIV test result. The observed SDO, then 999
# random re-assignments of the incentive (2,222 treated) to place it in the
# null distribution. The draws come from each program's own random number
# generator, so the two p-values are compared within Monte Carlo error (🎲).
# The book's p-value is the rank of the observed SDO among the 1,000
# (observed plus 999), so it cannot be below 1/1000; `sp.fisher_exact`
# counts only the permuted statistics at least as large.

# %%
hiv = read("thornton_hiv.dta").dropna(subset=["got", "any"])
sec3_7_thornton_sdo = hiv.loc[hiv["any"] == 1, "got"].mean() - hiv.loc[hiv["any"] == 0, "got"].mean()
thornton = sp.fisher_exact(hiv, y="got", treatment="any", statistic="ate", n_perm=1000,
                           seed=20080101)
sec3_7_thornton_p = thornton.p_one_sided
print(f"SDO {sec3_7_thornton_sdo:.4f}; one-sided permutation p-value {sec3_7_thornton_p:.4f}")
