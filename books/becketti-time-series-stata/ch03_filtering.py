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
# # Chapter 3 — Filtering time-series data
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 3: `filter-1.do`, `filter-3.do` and `filter-4.do` (`filter-2.do`
# only draws graphs). Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# The smoothers are `sp.tssmooth`, Stata's `tssmooth` with its start-up
# rules (`sp.ets`, by contrast, fits exponential smoothing as a state-space
# model whose initial states are estimated):
#
# | Stata | StatsPAI |
# |---|---|
# | `tssmooth nl s = x, smoother(3h)` | `sp.tssmooth(x, method="nl", smoother="3h")` |
# | `tssmooth ma s = x, weights(1 <2> 1)` | `sp.tssmooth(x, method="ma", weights=[1, 2, 1], center=1)` |
# | `tssmooth exponential s = x, parms(0.3)` | `sp.tssmooth(x, method="exponential", alpha=0.3)` |
# | `tssmooth dexponential s = x` | `sp.tssmooth(x, method="dexponential")` |
# | `tssmooth hwinters s = x, parms(0.7 0.5) samp0(10)` | `sp.tssmooth(x, method="hwinters", alpha=0.7, beta=0.5, samp0=10)` |
#
# Without `parms()`, `tssmooth` chooses the smoothing constant by a search
# that stops short of the minimum; the do-file carries it on
# ([`stata/tsspolish.ado`](stata/tsspolish.ado)).
#
# The book's simulated trend and cycle (`filter-3.do`) are the `trend` and
# `cycle` datasets shipped with it; the TED spread and its 3RSSH smooth are
# the shipped `ted` dataset. **Not covered:** the compound smoother 3RSSH
# (repeated medians with splitting): StatsPAI 1.48.0's `sp.tssmooth` has
# no splitting step (`S`).
#
# Original code for this chapter: [`filter-1.do`](original/filter-1.do),
# [`filter-2.do`](original/filter-2.do), [`filter-3.do`](original/filter-3.do)
# and [`filter-4.do`](original/filter-4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read_data
from bkfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)


def smooth(x, method, **kw):
    """tssmooth through sp.tssmooth: the new variable and its estimated
    parameters (`r(alpha)`, `r(beta)`)."""
    r = sp.tssmooth(np.asarray(x, float), method=method, **kw)
    return r.smoothed.to_numpy(), r.params


def nl(x, smoother):
    return smooth(x, "nl", smoother=smoother)[0]


def series(x, step=1) -> object:
    """A smoothed series as parity scalars, one per (every step-th) observation."""
    x = np.asarray(x, float)
    return scalars(**{f"t{i + 1}": x[i] for i in range(0, len(x), step)})


# %% [markdown]
# ## 3.1 — Payrolls and unemployment (`filter-1.do`)
#
# ```stata
# generate Dpayroll = payroll - payroll[_n-1]
# generate Dunrate = unrate - unrate[_n-1]
# keep if year(dofm(date))>1949
# keep if Dpayroll!=. & Dunrate!=.
# correlate Dunrate Dpayroll
# generate byte agree = sign(Dunrate)!=sign(Dpayroll)
# tabulate agree
# ```

# %%
m = read_data("monthly")
m["Dpayroll"] = f32(m.payroll - m.payroll.shift(1))
m["Dunrate"] = f32(m.unrate - m.unrate.shift(1))
m = m[(1960 + np.floor(m.date / 12) > 1949)].dropna(subset=["Dpayroll", "Dunrate"])
agree = (np.sign(m.Dunrate) != np.sign(m.Dpayroll)).astype(int)
sec3_1_filter = scalars(corr=m[["Dunrate", "Dpayroll"]].corr().iloc[0, 1], agree=agree.mean(), N=len(m))
print(sec3_1_filter.params)

# %% [markdown]
# ## 3.2 — Nonlinear smoothers (`filter-3.do`)
#
# ```stata
# use trend
# foreach smoother in h 3 3h h3 9 {
#     tssmooth nl S`smoother' = rawtrend, smoother(`smoother')
# }
# use cycle
# foreach smoother in 3 3h 9 {
#     tssmooth nl S`smoother' = rawcycle, smoother(`smoother')
# }
# tssmooth nl S3e = rawcycle, smoother(3e)
# use daily
# generate ted = 100*(libor3m - otr3m)
# summarize ted
# tssmooth nl S3h = ted, smoother(3h)
# generate R3h = S3h - ted
# ```

# %%
tr = read_data("trend")
cy = read_data("cycle")
for s in ["h", "3", "3h", "h3", "9"]:
    globals()[f"sec3_2_trend_{s}"] = series(nl(tr.rawtrend, s))
for s in ["3", "3h", "9", "3e"]:
    globals()[f"sec3_2_cycle_{s}"] = series(nl(cy.rawcycle, s))
print(pd.DataFrame({"raw": tr.rawtrend, "3h": nl(tr.rawtrend, "3h")}).head())

d = read_data("daily")
ted = f32(100 * (d.libor3m - d.otr3m))
ted = ted[~np.isnan(ted)]
s3h = f32(nl(ted, "3h"))
r3h = f32(s3h - ted)
sec3_2_ted = scalars(mean=ted.mean(), sd=ted.std(ddof=1), N=len(ted), max=ted.max())
sec3_2_ted_3h = scalars(mean=s3h.mean(), sd=s3h.std(ddof=1), min=s3h.min(), max=s3h.max(),
                        r_sd=r3h.std(ddof=1), r_min=r3h.min(), r_max=r3h.max())

# %% [markdown]
# ## 3.3 — Moving averages and exponential smoothers (`filter-4.do`)
#
# ```stata
# use trend
# tssmooth nl NLh = rawtrend, smoother(h)
# tssmooth ma MAh = rawtrend, weights(1 <2> 1)
# compare NLh MAh
# tssmooth nl NLhe = rawtrend, smoother(he)
# use cycle
# tssmooth exponential default = rawcycle
# tssmooth exponential ewma = rawcycle, parm(0.3) s0(0.26)
# use ted
# tssmooth dexponential dewma = ted
# use quarterly
# tssmooth hwinters hw = gdp, parms(0.7 0.5) samp0(10)
# tssmooth exponential ewma = gdp
# generate lgdp = log(gdp)
# tssmooth hwinters lhw = lgdp, samp0(10)
# tssmooth exponential lewma = lgdp
# ```
#
# Hanning (`h`) and the weighted moving average with weights 1, 2, 1 agree
# inside the sample and at the end points, where both use
# $(2x_1 + x_2)/3$.
#
# Where the book lets Stata choose the smoothing coefficients,
# `sp.tssmooth` finds them by minimising the same sum of squared
# forecast errors; Stata's search stops on its own tolerance, so the
# coefficients can differ in the third or fourth digit where the criterion
# is flat (see the parity notes).

# %%
nlh, mah = nl(tr.rawtrend, "h"), smooth(tr.rawtrend, "ma", weights=[1, 2, 1], center=1)[0]
sec3_3_nlh = series(nlh)
sec3_3_mah = series(mah)
sec3_3_nlhe = series(nl(tr.rawtrend, "he"))
print("largest |NLh - MAh|:", np.abs(nlh - mah).max())

rc = cy.rawcycle.to_numpy()
dflt, info = smooth(rc, "exponential")
sec3_3_cycle_default_alpha = info["alpha"]
sec3_3_cycle_default = series(dflt)
ew, _ = smooth(rc, "exponential", alpha=0.3, s0=0.26)
sec3_3_cycle_ewma = series(ew)

tedd = read_data("ted")
dew, info = smooth(tedd.ted, "dexponential")
sec3_3_ted_dewma_alpha = info["alpha"]
sec3_3_ted_dewma = scalars(mean=dew.mean(), sd=dew.std(ddof=1), first=dew[0], last=dew[-1])

q = read_data("quarterly")
gdp = q.gdp.dropna().to_numpy()
hw, _ = smooth(gdp, "hwinters", alpha=0.7, beta=0.5, samp0=10)
sec3_3_gdp_hw = series(hw, 10)
ewg, info = smooth(gdp, "exponential")
sec3_3_gdp_ewma_alpha = info["alpha"]
lgdp = f32(np.log(gdp))
lhw, info = smooth(lgdp, "hwinters", samp0=10)
sec3_3_lgdp_hw_parms = scalars(a=info["alpha"], b=info["beta"])   # "alpha" is an auxiliary name in compare.py
sec3_3_lgdp_hw = series(lhw, 10)
lew, info = smooth(lgdp, "exponential")
sec3_3_lgdp_ewma_alpha = info["alpha"]
print(sec3_3_lgdp_hw_parms.params)

# %%
_POLISH = "Stata settings: tsspolish.ado carries tssmooth's own search on to the minimum of its sum of squares; "
PARITY_NOTES = {
    "sec3_3_cycle_default_alpha": _POLISH + "the default command stops at alpha = 0.860157 instead of 0.860085",
    "sec3_3_cycle_default": _POLISH + "see sec3_3_cycle_default_alpha",
    "sec3_3_gdp_ewma_alpha": _POLISH + "the default command stops at alpha = 0.999839, short of the bound of 1",
    "sec3_3_lgdp_ewma_alpha": _POLISH + "the default command stops at alpha = 0.999839, short of the bound of 1",
    **{k: "Stata settings: tolerances of 1e-12; the default command stops at alpha = 0.999992, beta = 0.543446 "
          "instead of 0.999994, 0.542947"
       for k in ("sec3_3_lgdp_hw_parms", "sec3_3_lgdp_hw")},
}
