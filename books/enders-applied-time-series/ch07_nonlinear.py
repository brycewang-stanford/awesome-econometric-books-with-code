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
# # Chapter 7 — Nonlinear models and breaks
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do). Example ids carry the page
# of the author's RATS program (`sec7_433_...` follows `AETS4p433.RPF`).
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `linreg` (TAR regressions with indicator regressors) | `sp.regress` | `regress` |
# | `@regreset(h=4)` | `sp.reset_test(powers=4)` | `estat ovtest` |
# | `@mcleodli` | `sp.ljungbox` of the squared residuals | `wntestq` |
# | `@threshtest` (the threshold that minimises the SSR) | a grid of `sp.regress` fits | a grid of `regress` fits |
# | `@startest` | `sp.regress` + `sp.test` | `regress` + `test` |
# | `nlls(frml=...)` | `sp.nls` | `nl` |
# | `summarize %beta(2)/(1-%beta(4))` | `sp.nlcom` | `nlcom` |
# | `@apbreaktest` (sup-Wald, one break) | `sp.structural_break(method="sup-f")` | `estat sbsingle` |
#
# **How these numbers compare with the book's.** Least squares and
# nonlinear least squares on both sides. RATS's `@threshtest` searches the
# threshold over the sorted values of the threshold variable, leaving out a
# fraction `trim` at each end; here the candidate thresholds are the
# sorted values from position ⌊trim·n⌋ + 1 to n − ⌊trim·n⌋, and the regime
# above the threshold is `x > c`. The bootstrap p-values of `@threshtest`
# (and the hand-written bootstrap of page 473) are not reproduced.
#
# **Not covered.** The simulated processes and the neural network of pages
# 422, 446 and 457 (plots; RATS's `nnlearn` has no counterpart). The
# Enders–Granger threshold unit-root test of page 464: the data set
# `enders_granger.xls` on the site holds monthly rates for 1979–2002, not the
# quarterly 1958–1994 series the program reads. Bai–Perron's multiple-break
# tests (`@baiperron`, pages 432, 468–472): Stata has no built-in
# counterpart, so the break dates `sp.structural_break` finds are shown but
# not compared; the single-break sup-Wald test is compared. The ESTAR break
# fitted to a series simulated inside the program.
#
# Original code for this chapter:
# [`AETS4p432.RPF`](original/TextExamples/AETS4p432.RPF),
# [`AETS4p433.RPF`](original/TextExamples/AETS4p433.RPF),
# [`AETS4p436.RPF`](original/TextExamples/AETS4p436.RPF),
# [`AETS4p449.RPF`](original/TextExamples/AETS4p449.RPF),
# [`AETS4p470.RPF`](original/TextExamples/AETS4p470.RPF),
# [`AETS4p472.RPF`](original/TextExamples/AETS4p472.RPF),
# [`AETS4p473.RPF`](original/TextExamples/AETS4p473.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import Fit, describe, lagged, lb, scalars, test_fit

PARITY_NOTES = {}


def ols(y, X, data, const=True):
    return sp.regress(f"{y} ~ " + " + ".join(X) + ("" if const else " - 1"), data=data)


def ssr(r):
    return float(np.sum(np.asarray(r.residuals()) ** 2))


def thresh_search(data, y, X, th, trim):
    """Threshold model: every coefficient (constant too) changes when ``th`` exceeds
    the threshold. Returns (threshold, SSR) at the minimum over the trimmed grid."""
    d = data.dropna(subset=[y, th] + X).reset_index(drop=True)
    n = len(d)
    s = np.sort(d[th].to_numpy())
    lo = int(np.floor(trim * n))
    best = (None, np.inf)
    for c in s[lo:n - lo]:
        hi = (d[th] > c).astype(float)
        if hi.sum() == 0 or hi.sum() == n:
            continue
        z = pd.DataFrame({"y": d[y], "hi": hi, "lo": 1 - hi})
        cols = ["hi", "lo"]
        for x in X:
            z[f"{x}_hi"], z[f"{x}_lo"] = d[x] * hi, d[x] * (1 - hi)
            cols += [f"{x}_hi", f"{x}_lo"]
        r = ols("y", cols, z, const=False)
        if ssr(r) < best[1]:
            best = (float(c), ssr(r))
    return best


# %% [markdown]
# ## Pages 432–434 — A break in an AR(1) (`y_break`)
#
# ```
# set dummy = %if(t<101,0,1) ; set d2 = dummy*y{1}
# lin y ; # constant y{1} ; lin y ; # constant y{1} dummy ; lin y ; # constant y{1} d2
# lin y ; # constant y{1} dummy d2 ; exc ; # dummy d2
# do i = 15,135 ; set dummy = %if(t>i,1,0) ; ... ; set fit i i = %rss ; end do
# @apbreaktest(nograph) y ; # constant y{1}
# ```

# %%
yb = frame("y_break")
yb["y"] = yb.y_break
yb["y_l1"] = yb.y.shift(1)
t = np.arange(1, len(yb) + 1)
yb["dummy"] = (t >= 101) * 1.0
yb["d2"] = yb.dummy * yb.y_l1
sec7_432_ar1 = ols("y", ["y_l1"], yb)
sec7_432_dummy = ols("y", ["y_l1", "dummy"], yb)
sec7_432_d2 = ols("y", ["y_l1", "d2"], yb)
sec7_432_both = ols("y", ["y_l1", "dummy", "d2"], yb)
sec7_432_both_f = test_fit(sp.test(sec7_432_both, ["dummy=0", "d2=0"]))
fit = {}
for i in range(15, 136):
    z = yb.copy()
    z["dummy"] = (t > i) * 1.0
    z["d2"] = z.dummy * z.y_l1
    fit[i] = ssr(ols("y", ["y_l1", "dummy", "d2"], z))
best = min(fit, key=fit.get)
sec7_432_grid = scalars(break_after=best, ssr=fit[best])
sb = sp.structural_break(yb.dropna().reset_index(drop=True), "y", ["y_l1"], method="sup-f", min_segment=0.15)
sec7_432_supw = sb.sup_wald
print(sec7_432_both.summary(), sec7_432_grid, f"sup-Wald {sec7_432_supw:.4f}", sep="\n\n")

# %% [markdown]
# Bai–Perron's global search for up to five breaks, as `@baiperron` runs it
# (shown, not compared with Stata, which has no such command):

# %%
bp = sp.structural_break(yb.dropna().reset_index(drop=True), "y", ["y_l1"], method="global", max_breaks=5,
                         min_segment=0.15)
print("break dates (0-based, from the second observation):", bp.break_dates)

# %% [markdown]
# ## Pages 433–436 — The U.S. unemployment rate (`unrate`)
#
# ```
# set dur = unrate-unrate{1} ; linreg dur / resids ; # constant dur{1 to 4 12}
# prj fitted ; lin resids ; # constant dur{1 to 4 12} f2 f3 f4 ; exc ; # f2 f3 f4
# @mcleodli(number=2) resids ; set res2 = resids^2 ; linreg res2 ; # constant res2{1 2}
# @threshtest(thresh=thresh,trim=.1) dur ; # constant dur{1 to 4 12}   (thresh = dur{1}, dur{2}, dur{3})
# set flag = %if(dur{1}>0.07,1,0) ; linreg dur ; # flag plus1 ... minus12
# ```

# %%
un = frame("unrate")
un["dur"] = un.unrate.diff()
un = pd.concat([un, lagged(un.dur, [1, 2, 3, 4, 12])], axis=1)
L = ["dur_l1", "dur_l2", "dur_l3", "dur_l4", "dur_l12"]
sec7_433_ar = ols("dur", L, un)
used = un.dropna(subset=["dur"] + L).copy()
b = sec7_433_ar.params
used["fitted"] = b["Intercept"] + sum(b[x] * used[x] for x in L)
used["resid"] = used.dur - used.fitted
for k in (2, 3, 4):
    used[f"f{k}"] = used.fitted ** k
sec7_433_q = lb(used.resid, [4, 8, 12], model_df=5)
sec7_433_reset_aux = ols("resid", L + ["f2", "f3", "f4"], used)
sec7_433_reset_aux_f = test_fit(sp.test(sec7_433_reset_aux, ["f2=0", "f3=0", "f4=0"]))
sec7_433_reset = sp.reset_test(used, "dur", L, powers=4)["statistic"]
sec7_433_mcleodli = lb(used.resid ** 2, [2])
used["res2"] = used.resid ** 2
used = pd.concat([used, lagged(used.res2, [1, 2])], axis=1)
sec7_433_arch = ols("res2", ["res2_l1", "res2_l2"], used)
sec7_433_arch_f = test_fit(sp.test(sec7_433_arch, ["res2_l1=0", "res2_l2=0"]))
sec7_433_res_on_res2 = ols("resid", ["res2_l1"], used)
for d in (1, 2, 3):
    c, s = thresh_search(un, "dur", L, f"dur_l{d}", 0.10)
    globals()[f"sec7_433_thresh{d}"] = scalars(threshold=c, ssr=s)

z = un.dropna(subset=["dur"] + L).copy()
flag = (z.dur_l1 > 0.07).astype(float)
z["flag"], z["minus"] = flag, 1 - flag
X = ["flag"]
for k in (1, 2, 3, 4, 12):
    z[f"plus{k}"] = flag * z[f"dur_l{k}"]
    z[f"minus{k}"] = (1 - flag) * z[f"dur_l{k}"]
sec7_433_tar = ols("dur", ["flag", "plus1", "plus2", "plus3", "plus4", "plus12", "minus", "minus1", "minus2",
                           "minus3", "minus4", "minus12"], z, const=False)
sec7_433_tar2 = ols("dur", ["flag", "plus1", "plus2", "plus3", "minus2", "minus3", "dur_l12"], z, const=False)
print(sec7_433_ar.summary(), sec7_433_thresh1, sec7_433_tar2.summary(), sep="\n\n")

# %% [markdown]
# ## Pages 436–438 — A threshold Taylor rule (`taylor`)
#
# ```
# linreg ffr_q 1979:4 * ; # constant pi rt_ygap ffr_q{1}
# summarize %beta(2)/(1-%beta(4))
# dofor thresh = pilag1 pilag2 gaplag1 gaplag2 ; @ThreshTest(trim=.15,thresh=thresh) ffr_q 1979:4 * ...
# linreg(smpl=pilag2>%%breakvalue) ffr_q 1979:4 * ; linreg(smpl=pilag2<=%%breakvalue) ...
# ```
#
# Quarterly 1979Q2–2007Q3; the regressions start in 1979Q4 (observation 3)
# so that the second lags exist.

# %%
ty = frame("taylor")
ty = pd.concat([ty, lagged(ty.ffr_q, [1], "ffr"), lagged(ty.pi, [1, 2], "pilag"),
                lagged(ty.rt_ygap, [1, 2], "gaplag")], axis=1)
ty = ty.rename(columns={"pilag_l1": "pilag1", "pilag_l2": "pilag2", "gaplag_l1": "gaplag1",
                        "gaplag_l2": "gaplag2"})
tys = ty.iloc[2:].reset_index(drop=True)
X = ["pi", "rt_ygap", "ffr_l1"]
sec7_436_ols = ols("ffr_q", X, tys)
sec7_436_longrun = sp.nlcom(sec7_436_ols, "pi / (1 - ffr_l1)")["estimate"]
th = {}
for v in ("pilag1", "pilag2", "gaplag1", "gaplag2"):
    c, s = thresh_search(tys, "ffr_q", X, v, 0.15)
    th[v] = c
    globals()[f"sec7_436_thresh_{v}"] = scalars(threshold=c, ssr=s)
sec7_436_high = ols("ffr_q", X, tys[tys.pilag2 > th["pilag2"]])
sec7_436_low = ols("ffr_q", X, tys[tys.pilag2 <= th["pilag2"]])
print(sec7_436_ols.summary(), sec7_436_longrun, sec7_436_thresh_pilag2, sec7_436_high.summary(), sep="\n\n")

# %% [markdown]
# ## Pages 449–452 — An LSTAR model (`lstar`)
#
# ```
# linreg y ; # constant y{1} ; @regreset(h=4) ; @startest(p=1,d=1) y ; @startest(p=1,d=2) y
# frml glstar = %logistic(gamma*(y{1}-c),1.0) ; frml star y = g=glstar,phi1f+g*phi2f
# compute c=%mean ; compute gamma=2.0/sqrt(%variance)
# nlls(frml=star,parmset=regparms) y ; nlls(frml=star,parmset=regparms+starparms) y
# ```
#
# The STAR test regression adds `y{1}·y{d}`, `y{1}·y{d}²` and `y{1}·y{d}³`:
# F of the three, H₁₂ (second and third) and H₀₃ (fourth-degree term,
# the cubic one). The LSTAR is fitted first with γ and c fixed at their
# guesses, then with all six parameters from there.

# %%
ls = frame("lstar")
ls = pd.concat([ls, lagged(ls.y, [1, 2])], axis=1)
sec7_449_stats = describe(ls.y)
sec7_449_ar1 = ols("y", ["y_l1"], ls)
sec7_449_reset = sp.reset_test(ls.dropna(subset=["y_l1"]), "y", ["y_l1"], powers=4)["statistic"]
for d in (1, 2):
    z = ls.copy()
    for k in (1, 2, 3):
        z[f"n{k}"] = z.y_l1 * z[f"y_l{d}"] ** k
    r = ols("y", ["y_l1", "n1", "n2", "n3"], z)
    globals()[f"sec7_449_star_d{d}"] = r
    globals()[f"sec7_449_star_d{d}_f"] = test_fit(sp.test(r, ["n1=0", "n2=0", "n3=0"]))
    globals()[f"sec7_449_star_d{d}_h12"] = test_fit(sp.test(r, ["n2=0", "n3=0"]))
    globals()[f"sec7_449_star_d{d}_h03"] = test_fit(sp.test(r, ["n3=0"]))
b = sec7_449_ar1.params
yy = ls.y.dropna()
c0, g0 = float(yy.mean()), 2.0 / float(yy.std())
d = ls.dropna(subset=["y_l1"]).reset_index(drop=True)
step1 = sp.nls(f"y ~ {{a0}} + {{a1}}*y_l1 + ({{b0}} + {{b1}}*y_l1)/(1 + exp(-{g0!r}*(y_l1 - {c0!r})))", data=d,
               start={"a0": b["Intercept"], "a1": b["y_l1"], "b0": b["Intercept"], "b1": b["y_l1"]})
p = step1.params
sec7_449_lstar_fixed = step1
sec7_449_lstar = sp.nls("y ~ {a0} + {a1}*y_l1 + ({b0} + {b1}*y_l1)/(1 + exp(-{g}*(y_l1 - {c})))", data=d,
                        start={"a0": p["a0"], "a1": p["a1"], "b0": p["b0"], "b1": p["b1"], "g": g0, "c": c0})
print(sec7_449_star_d1_f, sec7_449_lstar.summary(), sep="\n\n")

# %% [markdown]
# ## Pages 470–472 — Breaks in transnational terrorism and an LSTAR break (`terrorism`, `lstarbreak`)
#
# ```
# lin transnational ; # constant transnational{1 to 2}
# @baiperron(minspan=8,maxbreaks=5,tests) transnational ; # constant transnational{1 2}
# lin y ; # constant d1 d2 d3 d4          (lstarbreak, breaks after 52, 91, 103, 142)
# lin y / resids ; # constant y{1} ; lin resids ; # constant y{1} time t2 t3 ; exclude ; # time t2 t3
# frml lstar y = a0 + a1*y{1} + b0/(1+exp(-gamma*(t-c))) ; com c = 75., gamma = 1.
# nlls(frml=lstar,iterations=200) y
# ```
#
# The Bai–Perron break dates are shown, not compared. The test on the
# residuals is RATS's `exclude` in chi-squared form (`T·R²`-type Wald),
# Stata's `test` after `regress` gives the F; both are compared.

# %%
ter = frame("terrorism")
ter = pd.concat([ter, lagged(ter.transnational, [1, 2], "tr")], axis=1)
bp = sp.structural_break(ter.dropna().reset_index(drop=True), "transnational", ["tr_l1", "tr_l2"],
                         method="global", max_breaks=5, min_segment=8 / 162)
print("terrorism break dates (0-based, from the third observation):", bp.break_dates)

lb_ = frame("lstarbreak")
t = np.arange(1, len(lb_) + 1)
for k, at in enumerate((52, 91, 103, 142), 1):
    lb_[f"d{k}"] = (t > at) * 1.0
sec7_472_dummies = ols("y", ["d1", "d2", "d3", "d4"], lb_)
lb_["y_l1"] = lb_.y.shift(1)
r = ols("y", ["y_l1"], lb_)
sec7_472_ar1 = r
lb_["resid"] = lb_.y - r.params["Intercept"] - r.params["y_l1"] * lb_.y_l1
lb_["time"], lb_["t2"], lb_["t3"] = t * 1.0, t ** 2 * 1.0, t ** 3 * 1.0
sec7_472_aux = ols("resid", ["y_l1", "time", "t2", "t3"], lb_)
sec7_472_aux_f = test_fit(sp.test(sec7_472_aux, ["time=0", "t2=0", "t3=0"]))
d = lb_.dropna(subset=["y_l1"]).reset_index(drop=True)
b = r.params
sec7_472_lstar = sp.nls("y ~ {a0} + {a1}*y_l1 + {b0}/(1 + exp(-{g}*(time - {c})))", data=d,
                        start={"a0": b["Intercept"], "a1": b["y_l1"], "b0": b["Intercept"], "g": 1.0, "c": 75.0})
print(sec7_472_dummies.summary(), sec7_472_lstar.summary(), sep="\n\n")

# %% [markdown]
# ## Page 473 — A TAR model of terrorist casualties (`terror_types`)
#
# ```
# lin x 1968:4 * resids ; # constant x{1 to 3}
# @threshtest(thresh=thresh,trim=.15) x ; # constant x{1 to 3}     (thresh = x{1})
# set flag = %if(x{1}<38,0,1) ; linreg x ; # flag plus_1 plus_2 plus_3 minus_0 minus_1 minus_2 minus_3
# linreg x ; # plus_1 minus_1 minus_2 minus_3
# ```

# %%
tt = frame("terror_types")
tt["x"] = tt.casualities
tt = pd.concat([tt, lagged(tt.x, [1, 2, 3])], axis=1)
L = ["x_l1", "x_l2", "x_l3"]
sec7_473_linear = ols("x", L, tt)
n = sec7_473_linear.nobs
rss = ssr(sec7_473_linear)
sec7_473_linear_ic = scalars(aic=n * np.log(rss) + 2 * 4, sbc=n * np.log(rss) + 4 * np.log(n))
c, s = thresh_search(tt, "x", L, "x_l1", 0.15)
sec7_473_thresh = scalars(threshold=c, ssr=s)
z = tt.dropna(subset=["x"] + L).copy()
flag = (z.x_l1 >= 38).astype(float)
z["flag"], z["minus_0"] = flag, 1 - flag
for k in (1, 2, 3):
    z[f"plus_{k}"] = flag * z[f"x_l{k}"]
    z[f"minus_{k}"] = (1 - flag) * z[f"x_l{k}"]
sec7_473_tar = ols("x", ["flag", "plus_1", "plus_2", "plus_3", "minus_0", "minus_1", "minus_2", "minus_3"], z,
                   const=False)
sec7_473_tar_r = ols("x", ["plus_1", "minus_1", "minus_2", "minus_3"], z, const=False)
e = np.asarray(sec7_473_tar_r.residuals())
sec7_473_tar_r_q = lb(e, [4, 8, 12], model_df=4)
print(sec7_473_linear.summary(), sec7_473_thresh, sec7_473_tar_r.summary(), sep="\n\n")
