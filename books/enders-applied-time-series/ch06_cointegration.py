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
# # Chapter 6 — Cointegration and error-correction models
#
# Enders, *Applied Econometric Time Series* (4th ed., 2015), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do). Example ids carry the page
# of the author's RATS program (`sec6_389_...` follows `AETS4p389.RPF`).
#
# | RATS | StatsPAI | Stata |
# |---|---|---|
# | `@dfunit(lags=,det=constant)` | `sp.unitroot(test="adf", trend="c", lags=)` | `dfuller, lags()` |
# | `@egtestresids` | `sp.engle_granger` / `sp.regress` of the residuals | `regress` of the residuals |
# | `@varlagselect` | `sp.varsoc` | `varsoc` |
# | `@johmle(det=rc)` | `sp.johansen(trend="rc")` | `vecrank, trend(rconstant)` |
# | `eigen(general=%mqform(%%s11,h)) ...` (restrictions on β) | `sp.johansen_lrtest(beta=H)` | `vec, bconstraints()` + `lrtest` |
# | `linreg` (error-correction and ARDL models) | `sp.regress` | `regress` |
#
# **How these numbers compare with the book's.** All the regressions are
# least squares; the Johansen statistics are eigenvalues of the same
# product-moment matrices on both sides. RATS's `@johmle(lags=p)` counts
# lags of the levels: `sp.johansen(lags=p - 1)`, Stata `vecrank, lags(p)`.
#
# **Not covered.** The simulated systems of Figure 6.3 (plots). The VECM
# of page 364 that RATS builds from the Engle–Granger relation of `w`
# (`system ... ect eweq`) is estimated equation by equation by least
# squares, which is what RATS does.
#
# Original code for this chapter:
# [`AETS4p364.RPF`](original/TextExamples/AETS4p364.RPF),
# [`AETS4p389.RPF`](original/TextExamples/AETS4p389.RPF),
# [`AETS4p397.RPF`](original/TextExamples/AETS4p397.RPF)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aets_data import frame
from aetsfit import lagged, scalars

PARITY_NOTES = {}


def eg_adf(e, lags):
    """ADF regression of Engle-Granger residuals without a constant: the t of e(-1)."""
    d = pd.DataFrame({"e": np.asarray(e, float)})
    d["de"] = d.e.diff()
    d = pd.concat([d, lagged(d.e, [1]), lagged(d.de, range(1, lags + 1))], axis=1)
    X = ["e_l1"] + [f"de_l{k}" for k in range(1, lags + 1)]
    return sp.regress("de ~ " + " + ".join(X) + " - 1", data=d)


# %% [markdown]
# ## Pages 364–368 — Engle–Granger tests (`coint6`)
#
# ```
# dofor lags = 0 4 ; dofor s = y z w ; @dfunit(lags=lags,det=constant) s
# linreg y / ey ; # constant z w   (and z on y w, w on y z)
# dofor lags = 0 4 ; dofor s = ey ez ew ; @egtestresids(lags=lags,det=constant,nvar=3) s
# ```

# %%
c6 = frame("coint6")
for lags in (0, 4):
    for v in ("y", "z", "w"):
        globals()[f"sec6_364_df_{v}{lags}"] = sp.unitroot(c6[v].to_numpy(), test="adf", trend="c",
                                                          lags=lags).statistic
regs = {"y": ["z", "w"], "z": ["y", "w"], "w": ["y", "z"]}
resid = {}
for v, X in regs.items():
    r = sp.regress(f"{v} ~ " + " + ".join(X), data=c6)
    globals()[f"sec6_364_eg_{v}"] = r
    resid[v] = c6[v] - r.params["Intercept"] - sum(r.params[x] * c6[x] for x in X)
    for lags in (0, 4):
        globals()[f"sec6_364_egadf_{v}{lags}"] = eg_adf(resid[v], lags)
# the same statistic from sp.engle_granger (y on z and w)
sec6_364_egranger_y0 = float(np.ravel(sp.engle_granger(c6, ["y", "z", "w"], lags=0).test_stats)[0])
sec6_364_egranger_y4 = float(np.ravel(sp.engle_granger(c6, ["y", "z", "w"], lags=4).test_stats)[0])
print(sec6_364_egadf_y0.summary(), sec6_364_egranger_y0, sep="\n\n")

# %% [markdown]
# The error-correction model: each difference on a constant, the lagged
# residual of the regression of `w` on `y` and `z`, and one lagged
# difference of each variable (RATS's `system` with `lags 1 2` and
# `ect eweq`).

# %%
c6["ec"] = resid["w"]
for v in ("y", "z", "w"):
    c6[f"d{v}"] = c6[v].diff()
c6 = pd.concat([c6, lagged(c6.ec, [1]), lagged(c6.dy, [1]), lagged(c6.dz, [1]), lagged(c6.dw, [1])], axis=1)
for v in ("y", "z", "w"):
    globals()[f"sec6_364_vecm_{v}"] = sp.regress(f"d{v} ~ ec_l1 + dy_l1 + dz_l1 + dw_l1", data=c6)
print(sec6_364_vecm_y.summary())

# %% [markdown]
# ## Pages 389–393 — Johansen's method (`coint6`)
#
# ```
# @varlagselect(lags=6,crit=aic) ; # y z w
# @johmle(lags=%%autop,det=rc,cv=cv,eigval=eigval) ; # y z w
# ```
#
# Then the likelihood-ratio tests of restrictions on the cointegrating
# vector (rank 1): the constant is zero; the vector is proportional to
# (1, 1, −1) with a free constant; both.

# %%
c6 = frame("coint6")
soc = sp.varsoc(c6, ["y", "z", "w"], maxlag=6)
p = int(soc["AIC"].astype(float).idxmin())
sec6_389_lag = float(p)
jo = sp.johansen(c6, ["y", "z", "w"], lags=p - 1, trend="rc")
jm = sp.johansen(c6, ["y", "z", "w"], lags=p - 1, trend="rc", test="maxeig")
sec6_389_johansen = scalars(**{f"eig{i + 1}": e for i, e in enumerate(np.ravel(jo.eigenvalues)[:3])},
                            **{f"trace{i}": s for i, s in enumerate(np.ravel(jo.test_stats))},
                            **{f"max{i}": s for i, s in enumerate(np.ravel(jm.test_stats))})
v = np.asarray(jo.eigenvectors)[:, 0]
sec6_389_beta = scalars(z=v[1] / v[0], w=v[2] / v[0], cons=v[3] / v[0])
H0 = np.vstack([np.eye(3), np.zeros((1, 3))])
Hppp = np.array([[1.0, 0], [1, 0], [-1, 0], [0, 1]])
Hboth = np.array([[1.0], [1], [-1], [0]])
for name, H in {"cons0": H0, "ppp": Hppp, "both": Hboth}.items():
    t = sp.johansen_lrtest(c6, ["y", "z", "w"], rank=1, lags=p - 1, trend="rc", beta=H)
    globals()[f"sec6_389_lr_{name}"] = t.statistic
print(f"lags {p}", sec6_389_johansen, sec6_389_beta, sec6_389_lr_cons0, sec6_389_lr_ppp, sec6_389_lr_both, sep="\n")

# %% [markdown]
# ## Pages 397–401 — The long and the short rate (`quarterly`)
#
# ```
# linreg r10 / resids ; # constant tbill ; dif resids / dresids
# lin dresids ; # resids{1} dresids{1 to 1}
# linreg tbill / resids ; # constant r10 ; ...
# @johmle(lags=1,det=rc) ; # r10 tbill
# linreg dlong ; # constant r10{1} tbill{1} dshort dlong{1 to llag} dshort{1 to slag}
# summarize %beta(2)+%beta(3)
# ```
#
# Engle–Granger in both directions, Johansen with one lag of the levels,
# and the ARDL model of the change in the long rate. The lag lengths of the
# ARDL are chosen by AIC (`T ln σ̂² + 2k`, σ̂² the residual variance
# with divisor T) over a 6 × 6 grid, every model on the same sample
# (RATS `cmom`): observations 8 on.

# %%
q = frame("quarterly")
for v, x in (("r10", "tbill"), ("tbill", "r10")):
    r = sp.regress(f"{v} ~ {x}", data=q)
    globals()[f"sec6_397_eg_{v}"] = r
    globals()[f"sec6_397_egadf_{v}"] = eg_adf(q[v] - r.params["Intercept"] - r.params[x] * q[x], 1)
jo = sp.johansen(q, ["r10", "tbill"], lags=0, trend="rc")
jm = sp.johansen(q, ["r10", "tbill"], lags=0, trend="rc", test="maxeig")
v = np.asarray(jo.eigenvectors)[:, 0]
sec6_397_johansen = scalars(eig1=np.ravel(jo.eigenvalues)[0], eig2=np.ravel(jo.eigenvalues)[1],
                            trace0=np.ravel(jo.test_stats)[0], trace1=np.ravel(jo.test_stats)[1],
                            max0=np.ravel(jm.test_stats)[0], tbill=v[1] / v[0], cons=v[2] / v[0])

q["dlong"] = q.r10.diff()
q["dshort"] = q.tbill.diff()
q = pd.concat([q, lagged(q.r10, [1]), lagged(q.tbill, [1]), lagged(q.dlong, range(1, 7)),
               lagged(q.dshort, range(1, 7))], axis=1)
common = q.iloc[7:]
aic = {}
for slag in range(1, 7):
    for llag in range(1, 7):
        X = ["r10_l1", "tbill_l1", "dshort"] + [f"dlong_l{k}" for k in range(1, llag + 1)] + \
            [f"dshort_l{k}" for k in range(1, slag + 1)]
        r = sp.regress("dlong ~ " + " + ".join(X), data=common)
        T = r.nobs
        s2 = float(np.sum(np.asarray(r.residuals()) ** 2)) / T
        aic[f"aic_s{slag}_l{llag}"] = T * np.log(s2) + 2 * (len(X) + 1)
sec6_397_ardl_grid = scalars(**aic)
X = ["r10_l1", "tbill_l1", "dshort"] + [f"dlong_l{k}" for k in range(1, 7)] + [f"dshort_l{k}" for k in range(1, 7)]
sec6_397_ardl = sp.regress("dlong ~ " + " + ".join(X), data=q)
sec6_397_ardl_sum = sp.lincom(sec6_397_ardl, "r10_l1 + tbill_l1")
sec6_397_ardl_sum_est = sec6_397_ardl_sum["estimate"]
print(sec6_397_johansen, sec6_397_ardl.summary(), sec6_397_ardl_sum, sep="\n\n")
