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
# # Chapter 7 — Regression with indicator variables
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch7.do`](original/ch7.do); the Stata
# reference run is [`stata/ch07.do`](stata/ch07.do). Results are numbered
# `ex7_1`, `ex7_2`, ... in the order of the do-file.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.interpolate as si
import statspai as sp
from bm_data import read, webuse
from bmfit import Fit, avg_elasticity, mg, ordered, scalars, summ, test_dict


def contrast_f(res):
    """``contrast`` of one 0/1 factor: the F test of its single contrast."""
    return scalars(F=res["statistic"], df=res["df"][0], p=res["pvalue"])


# %% [markdown]
# ## One-way ANOVA as a regression

# %%
ne = read("nedata")
# Stata: mean dpipc, over(state)
g = ne.groupby("state")["dpipc"]
means = g.mean()
ex7_1 = Fit(means.rename(lambda s: f"state{int(s)}"),
            (g.std() / np.sqrt(g.count())).rename(lambda s: f"state{int(s)}"), len(ne))
print(pd.DataFrame({"mean": means, "se": ex7_1.std_errors.to_numpy()}))
# Stata: regress dpipc i.state; margins state
ex7_2 = sp.regress("dpipc ~ C(state)", data=ne)
ex7_3 = mg(sp.margins_at(ex7_2, ne, at={"state": sorted(ne["state"].unique())}))

# %% [markdown]
# ## Race, union membership and wages

# %%
nlsw = webuse("nlsw88")
nlsw = nlsw[nlsw[["wage", "race", "union"]].notna().all(axis=1)].copy()
nlsw["lwage"] = np.log(nlsw["wage"]).astype(np.float32).astype(float)
ex7_4 = summ(nlsw, ["wage", "race", "union", "tenure"])

# Stata: regress lwage i.race i.union; testparm i.race
m5 = sp.regress("lwage ~ C(race) + C(union)", data=nlsw)
ex7_5 = m5
RACE = ["C(race)[T.2.0] = 0", "C(race)[T.3.0] = 0"]
ex7_5_t = test_dict(sp.test(m5, RACE))
# Stata: margins race / margins union / contrast union
ex7_6 = mg(sp.margins_at(m5, nlsw, at={"race": [1, 2, 3]}))
ex7_7 = mg(sp.margins_at(m5, nlsw, at={"union": [0, 1]}))
ex7_8 = contrast_f(sp.test(m5, "C(union)[T.1.0] = 0"))
print(m5.summary())

# %%
# Stata: margins race, over(union)
ex7_9 = mg(pd.concat([sp.margins_at(m5, nlsw, at={"race": [1, 2, 3]}, subset=f"union == {u}")
                      for u in (0, 1)]))
# Stata: margins, at(union=(0 1) race=(1 2 3)) contrast(at(r) nowald)
# (Stata numbers these six points with union varying fastest)
c = sp.margins_at(m5, nlsw, at={"race": [1, 2, 3], "union": [0, 1]}, contrast="first")
ex7_10 = mg(c, "contrast")
print(c)

# %%
# Stata: regress lwage i.race##i.union; testparm i.race#i.union
m11 = sp.regress("lwage ~ C(race) * C(union)", data=nlsw)
ex7_11 = m11
ex7_11_t = test_dict(sp.test(m11, [f"{t} = 0" for t in m11.params.index if ":" in t]))
# Stata: regress lwage i.race i.union ttl_exp; testparm i.race
m12 = sp.regress("lwage ~ C(race) + C(union) + ttl_exp", data=nlsw)
ex7_12 = m12
ex7_12_t = test_dict(sp.test(m12, RACE))

# %% [markdown]
# ## Interactions of indicators and continuous variables

# %%
# Stata: regress lwage i.race i.union##c.ttl_exp
m13 = sp.regress("lwage ~ C(race) + C(union) + ttl_exp + C(union):ttl_exp", data=nlsw)
ex7_13 = m13
# Stata: margins, dydx(ttl_exp) over(union) post; contrast union
ex7_14 = mg(pd.concat([sp.margins(m13, nlsw, variables=["ttl_exp"], subset=f"union == {u}")
                       for u in (0, 1)]))
ex7_14_c = contrast_f(sp.test(m13, "C(union)[T.1.0]:ttl_exp = 0"))

# Stata: regress lwage i.union i.race##c.ttl_exp; testparm i.race#c.ttl_exp
m15 = sp.regress("lwage ~ C(union) + C(race) + ttl_exp + C(race):ttl_exp", data=nlsw)
ex7_15 = ordered(m15, "C(union)", "C(race)[T.2.0]", "C(race)[T.3.0]", "ttl_exp", "C(race)[T.2.0]:ttl_exp",
                 "C(race)[T.3.0]:ttl_exp")
ex7_15_t = test_dict(sp.test(m15, [f"{t} = 0" for t in m15.params.index if ":" in t]))

# Stata: regress lwage c.ttl_exp##i.(union race); testparm c.ttl_exp#i.(union race)
m16 = sp.regress("lwage ~ ttl_exp + C(union) + C(race) + ttl_exp:C(union) + ttl_exp:C(race)", data=nlsw)
ex7_16 = ordered(m16, "ttl_exp", "C(union)[T.1.0]", "C(race)[T.2.0]", "C(race)[T.3.0]",
                 "ttl_exp:C(union)[T.1.0]", "ttl_exp:C(race)[T.2.0]", "ttl_exp:C(race)[T.3.0]")
ex7_16_t = test_dict(sp.test(m16, [f"{t} = 0" for t in m16.params.index if ":" in t]))
print(m16.summary())

# %%
# Stata: regress lwage i.union##c.ttl_exp; margins union, dydx(ttl_exp)
m17 = sp.regress("lwage ~ C(union) + ttl_exp + C(union):ttl_exp", data=nlsw)
ex7_17 = m17
ex7_18 = mg(pd.concat([sp.margins(m17, nlsw, variables=["ttl_exp"], at={"union": u}) for u in (0, 1)]))

# %% [markdown]
# ## Are the error variances equal in the two groups?

# %%
# Stata: regress lwage c.ttl_exp if !union / if union; sdtest allres, by(union)
non, uni = nlsw[nlsw["union"] == 0].copy(), nlsw[nlsw["union"] == 1].copy()
ex7_19a = sp.regress("lwage ~ ttl_exp", data=non)
ex7_19b = sp.regress("lwage ~ ttl_exp", data=uni)
nlsw["allres"] = np.nan
nlsw.loc[non.index, "allres"] = ex7_19a.residuals()
nlsw.loc[uni.index, "allres"] = ex7_19b.residuals()
sd = sp.sdtest(nlsw, y="allres", by="union")
print(sd)
ex7_19 = scalars(F=sd.statistic, sd1=nlsw.loc[non.index, "allres"].std(),
                 sd2=nlsw.loc[uni.index, "allres"].std(), p=sd.pvalue)

# %%
# Stata: regress lwage union tenure i.union#c.tenure, vce(robust)
ex7_20 = sp.regress("lwage ~ union + tenure + union:tenure", data=nlsw, robust="hc1")
# Stata: regress lwage i.union##c.ttl_exp, robust; margins, dydx(ttl_exp) over(union)
m21 = sp.regress("lwage ~ C(union) + ttl_exp + C(union):ttl_exp", data=nlsw, robust="hc1")
ex7_21 = m21
ex7_22 = mg(pd.concat([sp.margins(m21, nlsw, variables=["ttl_exp"], subset=f"union == {u}")
                       for u in (0, 1)]))

# %% [markdown]
# ## Seasonal adjustment with quarterly indicators

# %%
ts = webuse("turksales")
ts["qseas"] = ts["t"] % 4 + 1               # quarter(dofq(t)); t is a Stata %tq date
mu = ts["sales"].mean()
# Stata: regress sales i.qseas; predict salesSA, residual; replace salesSA = salesSA + mean
ex7_23 = sp.regress("sales ~ C(qseas)", data=ts)
ts["salesSA"] = ex7_23.residuals() + mu
ex7_24 = summ(ts, ["sales", "salesSA"])
# Stata: regress sales i.qseas t; testparm i.qseas
m25 = sp.regress("sales ~ C(qseas) + t", data=ts)
ex7_25 = m25
ex7_25_t = test_dict(sp.test(m25, [f"{t} = 0" for t in m25.params.index if t.startswith("C(qseas)")]))
ts["salesSADT"] = m25.residuals() + mu
ex7_26 = summ(ts, ["salesSADT"])
plt.plot(ts["t"], ts["sales"], label="sales")
plt.plot(ts["t"], ts["salesSADT"], label="seasonally adjusted and detrended")
plt.axhline(mu, lw=0.5); plt.legend()
plt.show()

# %% [markdown]
# ## A piecewise linear function of experience

# %%
nlsw = webuse("nlsw88")
nlsw["lwage"] = np.log(nlsw["wage"]).astype(np.float32).astype(float)
# Stata: generate expcat = irecode(ttl_exp,2,6,12,40)
nlsw["expcat"] = np.digitize(nlsw["ttl_exp"], [2, 6, 12, 40], right=True).astype(float)
ex7_27 = scalars(**{f"share{k}": (nlsw["expcat"] == k).mean() for k in range(4)})
# Stata: regress lwage i.expcat##c.ttl_exp
m28 = sp.regress("lwage ~ C(expcat) * ttl_exp", data=nlsw)
ex7_28 = ordered(m28, "C(expcat)[T.1.0]", "C(expcat)[T.2.0]", "C(expcat)[T.3.0]", "ttl_exp",
                 "C(expcat)[T.1.0]:ttl_exp", "C(expcat)[T.2.0]:ttl_exp", "C(expcat)[T.3.0]:ttl_exp")
# Stata: margins, eydx(ttl_exp) over(expcat)
el = [avg_elasticity(m28, nlsw, "ttl_exp", kind="eydx", subset=nlsw["expcat"] == k) for k in range(4)]
ex7_29 = Fit(pd.Series([e for e, _ in el], index=[f"m{k}" for k in range(1, 5)]),
             pd.Series([s for _, s in el], index=[f"m{k}" for k in range(1, 5)]))
nlsw["lwagehat"] = m28.fitted_values()
ex7_29_hat = summ(nlsw, ["lwagehat"])
print(pd.DataFrame(el, columns=["eydx", "se"]))
# Stata: margins, at(ttl_exp=2 expcat=0) at(ttl_exp=2.01 expcat=1) at(ttl_exp=12 expcat=2) at(ttl_exp=12.01 expcat=3)
pts = [(2, 0), (2.01, 1), (12, 2), (12.01, 3)]
ex7_30 = mg(pd.concat([sp.margins_at(m28, nlsw, at={"ttl_exp": [x], "expcat": [k]}) for x, k in pts]))
for k in range(4):
    part = nlsw[nlsw["expcat"] == k].sort_values("ttl_exp")
    plt.plot(part["ttl_exp"], part["lwagehat"])
plt.ylabel("Predicted log(wage)")
plt.show()

# %% [markdown]
# ## Splines
#
# Stata's `makespline linear ..., local knotslist(2 6 12)` is the
# linear spline "local to the knots" (as `mkspline`): one column per
# segment, each the part of experience inside it. `makespline bspline` is
# the cubic B-spline basis with interior knots 2, 6, 12; its boundary knots
# lie 1% of the range of experience beyond the minimum and the maximum (read
# off the basis Stata creates: the first term is 0.653, not 1, at the
# minimum). StatsPAI has no spline basis; both are built from
# NumPy / SciPy and passed to `sp.regress`. The seven B-spline columns sum to
# one, so the last is dropped for collinearity with the constant, as in
# Stata.

# %%
knots = [2, 6, 12]
x = nlsw["ttl_exp"]
edges = [-np.inf] + knots + [np.inf]
for j in range(4):
    lo = 0 if j == 0 else knots[j - 1]
    nlsw[f"sp{j + 1}"] = (x.clip(upper=edges[j + 1]) - lo).clip(lower=0) if j else x.clip(upper=knots[0])
# Stata: regress lwage _sp*
ex7_31 = sp.regress("lwage ~ sp1 + sp2 + sp3 + sp4", data=nlsw)
nlsw["lwagespline"] = ex7_31.fitted_values()
ex7_31_hat = summ(nlsw, ["lwagespline"])

# %%
lo, hi = x.min() - 0.01 * (x.max() - x.min()), x.max() + 0.01 * (x.max() - x.min())
t_knots = np.r_[[lo] * 4, knots, [hi] * 4]
basis = si.BSpline.design_matrix(x.to_numpy(), t_knots, 3).toarray()
for j in range(basis.shape[1]):
    nlsw[f"bsp{j + 1}"] = basis[:, j]
print(nlsw[[f"bsp{j}" for j in range(1, 8)]].describe().loc[["mean", "std", "max"]].round(7))
# Stata: regress lwage _bsp*   (Stata: "_bsp_1_7 omitted because of collinearity")
ex7_32 = sp.regress("lwage ~ " + " + ".join(f"bsp{j}" for j in range(1, 8)), data=nlsw)
print(ex7_32.params.head(3))
nlsw["lwagespline"] = ex7_32.fitted_values()
ex7_32_hat = summ(nlsw, ["lwagespline"])

# %% [markdown]
# **StatsPAI does not notice the collinearity.** The seven columns sum to
# exactly one, but `sp.regress` keeps all of them and the constant, with no
# warning, and returns coefficients of the order of 10¹¹ (the condition
# number of the design is 10¹⁶). Stata drops `_bsp_1_7`. Leaving out the last
# column by hand gives Stata's estimates:

# %%
# Stata: regress lwage _bsp_1_1-_bsp_1_6
ex7_32_six = sp.regress("lwage ~ " + " + ".join(f"bsp{j}" for j in range(1, 7)), data=nlsw)
nlsw["lwagespline"] = ex7_32_six.fitted_values()
ex7_32_six_hat = summ(nlsw, ["lwagespline"])
print(ex7_32_six.summary())
srt = nlsw.sort_values("ttl_exp")
plt.plot(srt["ttl_exp"], srt["lwagespline"])
for k in knots:
    plt.axvline(k, lw=0.5)
plt.ylabel("Predicted log(wage), B-spline")
plt.show()

# %% [markdown]
# ## A structural break at known dates

# %%
us = webuse("usmacro")
# Stata: generate fedpol = tin(1979q4,1982q1)   (%tq: 1979q4 = 79, 1982q1 = 88)
us["fedpol"] = ((us["date"] >= 79) & (us["date"] <= 88)).astype(float)
# Stata: regress inflation c.(ogap fedfunds)##i.fedpol
ex7_33 = sp.regress("inflation ~ ogap + fedfunds + fedpol + ogap:fedpol + fedfunds:fedpol", data=us)
ex7_33_t = test_dict(sp.test(ex7_33, ["fedpol = 0", "ogap:fedpol = 0", "fedfunds:fedpol = 0"]))
print(ex7_33.summary())

# %% [markdown]
# `estat sbknown, break(tq(1979q4) tq(1982q1))` is the Wald test that the
# coefficients are the same in the three periods the two dates delimit:
# `sp.chow_test(break_point=[...], time=)`, where each date is the first
# observation of a new regime, as in Stata. It reports the F statistic and,
# as Stata does, the Wald $\chi^2$ (`df1 × F`).

# %%
# Stata: regress inflation ogap fedfunds; estat sbknown, break(tq(1979q4) tq(1982q1))
ex7_34 = sp.regress("inflation ~ ogap + fedfunds", data=us)
s = us.loc[ex7_34.sample_index]
sb = sp.chow_test(s, "inflation", ["ogap", "fedfunds"], break_point=[79, 88], time="date")
ex7_34_sb = scalars(stat=sb["chi2"], df=sb["df1"], p=sb["chi2_pvalue"])
print(ex7_34_sb.params)

# %%
PARITY_NOTES = {
    "ex7_1": "mean over(): group means and sd/sqrt(n)",
    "ex7_29": "margins, eydx(): delta method by hand (sp.margins has no elasticities)",
    "ex7_34_sb": "estat sbknown: sp.chow_test with two break dates",
    "ex7_32": "StatsPAI bug: the seven B-spline columns sum to one; sp.regress keeps them all (no "
              "collinearity check fires) and returns coefficients near 4e11. Stata omits _bsp_1_7",
    "ex7_32_hat": "fitted values of the collinear fit of ex7_32",
}
