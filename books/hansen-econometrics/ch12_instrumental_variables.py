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
# # Chapter 12 — Instrumental Variables
#
# Hansen, *Econometrics*, Chapter 12 (Tables 12.1–12.3 and the Card, AJR and
# Angrist–Krueger applications), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch12.do`](stata/ch12.do) runs the author's `chapter12.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `ivregress` reports large-sample statistics, so every IV fit here has
# `small=False`; `r` is `robust="hc1"`. StatsPAI lists the instrumented
# variable after the exogenous ones, and the do-file reposts Stata's
# estimates in that order. Bootstrap standard errors (Table 12.3) are not
# compared: the two programs draw different resamples.
#
# Original code for this chapter: [`chapter12.do`](original/chapter12.do) and
# the figure programs [`figure12_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import Fit, lc, nl

# weak-instrument, collinearity and data-type notices repeat many times
warnings.filterwarnings("ignore")

card = read_data("Card1995")
card["exp"] = card.age76 - card.ed76 - 6
card["exp2"] = f32(card.exp ** 2 / 100)
card["age2"] = f32(card.age76 ** 2 / 100)
card = card[card.lwage76.notna()].reset_index(drop=True)
x = ["exp", "exp2", "black", "reg76r", "smsa76r"]
x0 = ["black", "reg76r", "smsa76r"]


def iv(data, exog, endog, z, **kw):
    return sp.iv(f"lwage76 ~ {' + '.join(exog)} + ({' + '.join(endog)} ~ {' + '.join(z)})",
                 data=data, small=False, robust="hc1", **kw)


def reorder(res, names):
    """Coefficients in the order `names`, constant last."""
    const = next(c for c in ("Intercept", "_cons", "const") if c in res.params.index)
    src = names + [const]
    return Fit(pd.Series(res.params[src].to_numpy(), index=names + ["_cons"]),
               pd.Series(res.std_errors[src].to_numpy(), index=names + ["_cons"]), nobs=int(res.nobs))


# %% [markdown]
# ## Table 12.1 — The return to schooling
#
# ```stata
# reg lwage76 ed76 exp exp2 black reg76r smsa76r, r
# ivregress 2sls lwage76 exp exp2 black reg76r smsa76r (ed76=nearc4), r
# ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4 age76 age2), r perfect
# ivregress liml lwage76 exp exp2 black reg76r smsa76r (ed76=nearc4a nearc4b), r
# ```

# %%
sec12_11_ols = sp.regress("lwage76 ~ ed76 + exp + exp2 + black + reg76r + smsa76r", data=card, robust="hc1")
m1 = iv(card, x, ["ed76"], ["nearc4"])
sec12_11_iv1 = m1
m3 = iv(card, x0, ["ed76", "exp", "exp2"], ["nearc4", "age76", "age2"])
sec12_11_iv3 = m3
m2 = iv(card, x, ["ed76"], ["nearc4a", "nearc4b"])
sec12_11_iv2 = m2
m4 = iv(card, x0, ["ed76", "exp", "exp2"], ["nearc4a", "nearc4b", "age76", "age2"])
sec12_11_iv4 = m4
liml = iv(card, x, ["ed76"], ["nearc4a", "nearc4b"], method="liml")
sec12_11_liml = liml
print(pd.DataFrame({k: v.params for k, v in [("OLS", sec12_11_ols), ("IV(a)", m1), ("IV(b)", m3),
                                              ("IV(c)", m2), ("IV(d)", m4), ("LIML", liml)]}).round(4))
sec12_31_sargan2 = m2.diagnostics["Sargan chi2 (i.i.d.)"]
sec12_31_score2 = m2.diagnostics["Hansen J statistic"] if "Robust score chi2 (overid)" not in m2.diagnostics \
    else m2.diagnostics["Robust score chi2 (overid)"]
sec12_31_sargan4 = m4.diagnostics["Sargan chi2 (i.i.d.)"]
sec12_31_liml_ar = liml.diagnostics.get("Anderson-Rubin chi2", liml.diagnostics.get("Sargan chi2 (i.i.d.)"))

# %% [markdown]
# ## Table 12.2 — First-stage regressions

# %%
sec12_12_rf = sp.regress(f"lwage76 ~ {' + '.join(x)} + nearc4", data=card, robust="hc1")
fs1 = sp.regress(f"ed76 ~ {' + '.join(x)} + nearc4", data=card, robust="hc1")
sec12_12_fs1 = fs1
sec12_12_F1 = sp.test(fs1, "nearc4")["statistic"]
fs2 = sp.regress(f"ed76 ~ {' + '.join(x0)} + nearc4 + age76 + age2", data=card, robust="hc1")
sec12_12_fs2 = fs2
sec12_12_F2 = sp.test(fs2, "nearc4 age76 age2")["statistic"]
for k, dep in [(3, "exp"), (4, "exp2")]:
    m = sp.regress(f"{dep} ~ {' + '.join(x0)} + nearc4 + age76 + age2", data=card, robust="hc1")
    globals()[f"sec12_12_F{k}"] = sp.test(m, "nearc4 age76 age2")["statistic"]
fs5 = sp.regress(f"ed76 ~ {' + '.join(x)} + nearc4a + nearc4b", data=card, robust="hc1")
sec12_12_fs5 = fs5
sec12_12_F5 = sp.test(fs5, "nearc4a nearc4b")["statistic"]
print({k: round(float(globals()[f"sec12_12_F{k}"]), 2) for k in range(1, 6)})

# %% [markdown]
# ## Table 12.3 — Black men only: robust, jackknife and bootstrap standard errors

# %%
blk = card[card.black == 1]
xb = ["exp", "exp2", "reg76r", "smsa76r"]
rob = iv(blk, xb, ["ed76"], ["nearc4"])
sec12_23_robust = rob
jk = sp.jackknife(blk, lambda d: sp.iv("lwage76 ~ exp + exp2 + reg76r + smsa76r + (ed76 ~ nearc4)", data=d,
                                       small=False, augmented_diagnostics=False))
sec12_23_jackknife = Fit(jk.params, jk.std_errors, nobs=len(blk))
print(pd.DataFrame({"robust": rob.std_errors, "jackknife": jk.std_errors}).round(4))

# %% [markdown]
# ## Sections 12.20–12.21 — Functions of parameters

# %%
sec12_20_lincom = lc(sp.lincom(m4, "exp + 0.2*exp2"))
sec12_20_nlcom = nl(sp.nlcom(m4, "-50*exp/exp2"))
sec12_21_wald = sp.test(m4, "exp exp2")["chi2"]

# %% [markdown]
# ## Section 12.29 — Control-function test of endogeneity

# %%
card["u2"] = np.asarray(fs5.residuals())
sec12_29_cf = sp.regress("lwage76 ~ ed76 + exp + exp2 + black + reg76r + smsa76r + u2", data=card, robust="hc1")

# %% [markdown]
# ## Section 12.32 — Testing a subset of the instruments

# %%
full = iv(card.dropna(subset=["daded", "momed"]), x0, ["ed76", "exp", "exp2"],
          ["nearc4a", "nearc4b", "age76", "age2", "daded", "momed"])
sec12_32_sargan_full = full.diagnostics["Sargan chi2 (i.i.d.)"]
sec12_32_C = sec12_32_sargan_full - sec12_31_sargan4

# %% [markdown]
# ## AJR (2001): institutions and income

# %%
ajr = read_data("AJR2001")
sec12_24_ajr_ols = sp.regress("loggdp ~ risk", data=ajr)
fsa = sp.regress("risk ~ logmort0", data=ajr)
sec12_24_ajr_fs = fsa
sec12_24_ajr_iv = sp.iv("loggdp ~ (risk ~ logmort0)", data=ajr, small=False)
ajr["u"] = np.asarray(fsa.residuals())
sec12_24_ajr_cf = sp.regress("loggdp ~ risk + u", data=ajr)
print(sec12_24_ajr_iv.summary())

# %% [markdown]
# ## Angrist and Krueger (1991): 30 and 180 instruments
#
# The instruments are quarter-of-birth by year-of-birth (and by state)
# dummies, written as `C(qob):C(yob)` terms. (Write them as factor terms:
# with a hundred or more separate 0/1 columns, `sp.regress` spends hours in
# its design checks -- see the StatsPAI notes.) `state` is the state of
# birth and `region` the region of residence, so both enter.

# %%
ak = read_data("AK1991")
W = "black + smsa + married"
M1 = f"{W} + C(yob) + C(region)"
M2 = f"{W} + C(yob) + C(region) + C(state)"   # state of birth, region of residence
Z30 = "C(qob):C(yob)"
Z180 = "C(qob):C(yob) + C(qob):C(state)"


def akiv(exog, z):
    r = sp.iv(f"logwage ~ {exog} + (edu ~ {z})", data=ak, small=False, augmented_diagnostics=False)
    names = ["edu", "black", "smsa", "married"]
    return Fit(r.params[names], r.std_errors[names], nobs=int(r.nobs))


sec12_35_ak1 = akiv(M1, Z30)
sec12_35_ak2 = akiv(M2, Z180)
sec12_35_ak3 = akiv(M1, "C(qob)")
for k, (exog, z) in enumerate([(M1, Z30), (M2, Z180), (M1, "C(qob)")], start=1):
    fs = sp.regress(f"edu ~ {exog} + {z}", data=ak)
    terms = [t for t in fs.params.index if "C(qob)" in t]
    globals()[f"sec12_35_F{k}"] = sp.test(fs, [f"{t} = 0" for t in terms])["statistic"]
print(pd.DataFrame({"30 IV": sec12_35_ak1.params, "180 IV": sec12_35_ak2.params, "3 IV": sec12_35_ak3.params}))
print({k: round(float(globals()[f"sec12_35_F{k}"]), 3) for k in (1, 2, 3)})
