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
# # Chapter 15 — Instrumental variables
#
# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank,
# 2010), Chapter 15 (Part 2, exercises), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Participation
# in microcredit is endogenous. The instrument is the household's
# *eligibility*: it lives in a village with a male (female) programme
# (`villmmf`, `villfmf`) and owns less than 50 decimals of land. The
# instruments are eligibility (`mchoice`, `fchoice`) and its interactions
# with every exogenous variable (`mchX = mchoice × X`). The exercise fits
# two-stage least squares on the 1998/99 cross-section, then the
# endogenous-treatment model by maximum likelihood (`treatreg`, now
# `etregress`), then IV with village fixed effects (1998) and with household
# fixed effects (1991–98 panel). The Stata reference run is
# [`stata/ch15.do`](stata/ch15.do).
#
# | Stata (`iv.do`; Stata 18 in the reference) | StatsPAI |
# |---|---|
# | `for var agehead-educhead ...: gen mchX = mchoice*X` | a loop over `IV_EXOG` |
# | `ivreg lexptot X (dmmfd = X mch*)` → `ivregress 2sls, small` | `sp.ivreg("lexptot ~ (dmmfd ~ mch...) + X", d)` |
# | `ivendog` → `estat endogenous` | `sp.estat(res, "endogenous")` (Durbin, Wu–Hausman) |
# | `ivreg ..., first` (first stage) | `sp.regress("dfmfd ~ X + fch...", d)` |
# | `treatreg lexptot X, treat(dmmfd = X mch*)` → `etregress` | `sp.etregress(d, y=..., x=X, treatment="dmmfd", z=X + mch..., method="mle")` |
# | `xtivreg lexptot year X (dmmfd = X mch*), fe i(vill)` | `sp.xtivreg(d, y=..., x=["year"] + X, endog="dmmfd", instruments=mch..., id="vill", method="fe")` |
# | `dmexogxt` | none (gap 5) |
#
# **Notes.** (1) `iv.do`'s variable ranges depend on the column order of the
# data files: `agehead-educhead` is `agehead sexhead educhead` and `rice-oil`
# is `rice wheat milk potato egg oil` (`IV_EXOG`). `mch*` is `mchoice` and
# its twelve interactions. (2) In the village fixed-effects fits the
# village-level variables (`vaccess`, `pcirr`, the prices) and the constant
# `year` of the 1998 round are absorbed by the fixed effects and dropped by
# both programs. (3) The female village fixed-effects fit (`iv.do` lines 54-55)
# instruments `dfmfd` with the *male* instruments `mch*`. That is almost
# certainly a slip, but it is the book's number and it is reproduced as written
# (`ex15_3_f`). `ex15_3_f_fch` uses the female instruments. (4) `dmexogxt`
# (the Davidson–MacKinnon test after `xtivreg`, an SSC command) has no
# StatsPAI counterpart and is not run. (5) The endogenous-treatment model
# is compared on both equations and on ρ, σ and λ = ρσ.
#
# **Data.** The World Bank's terms page must be accepted before the download
# (see [`README.md`](README.md)); without the data this script stops at the
# next cell with a message and computes nothing.
#
# Original code for this chapter: [`iv.do`](original/iv.do)
# ([sources](original/README.md)).

# %%
import warnings

import pandas as pd
import statspai as sp
from hie_data import read
from hiefit import IV_EXOG, Fit, need, prep, scalars

need("hh_98", "hh_9198")
warnings.filterwarnings("ignore")

X = " + ".join(IV_EXOG)


def instruments(d, by):
    """``egen villmmf = max(dmmfd), by(<by>)``; ``gen mchoice = villmmf==1 & hhland<50``;
    ``mchX = mchoice*X`` for every exogenous variable (and the same for women)."""
    names = {}
    for sex, part in (("m", "dmmfd"), ("f", "dfmfd")):
        prog = d.groupby(by)[part].transform("max")
        choice = f"{sex}choice"
        d[choice] = ((prog == 1) & (d.hhland < 50)).astype(float)
        names[sex] = [choice]
        for v in IV_EXOG:
            d[f"{sex}ch{v}"] = d[choice] * d[v]
            names[sex].append(f"{sex}ch{v}")
    return names


def treat_eq(res, treat):
    """The treatment equation of ``sp.etregress`` with Stata's term names."""
    b = pd.Series(res.params, dtype=float)
    se = pd.Series(res.std_errors, dtype=float)
    keep = [t for t in b.index if t.startswith(f"{treat}:")]
    out = Fit(b[keep], se[keep])
    out.params.index = out.std_errors.index = [t.split(":", 1)[1] for t in keep]
    return out


def outcome_eq(res):
    b = pd.Series(res.params, dtype=float)
    keep = [t for t in b.index if ":" not in t and t not in ("athrho", "lnsigma")]
    return Fit(b[keep], pd.Series(res.std_errors, dtype=float)[keep], int(res.nobs))


d = prep(read("hh_98"))
Z = instruments(d, "vill")
PART = {"m": "dmmfd", "f": "dfmfd"}

# %% [markdown]
# ## Example 15.1 — Two-stage least squares, and the endogeneity test
# Stata: `ivregress 2sls lexptot agehead sexhead educhead lnland vaccess pcirr rice wheat milk potato egg oil (dmmfd = <the same> mch*)`;
# `estat endogenous`; for women also the first stage (`first`)

# %%
for s, part in PART.items():
    res = sp.ivreg(f"lexptot ~ ({part} ~ {' + '.join(Z[s])}) + {X}", d)
    endog = sp.estat(res, "endogenous", print_results=False)
    globals()[f"ex15_1_{s}"] = res
    globals()[f"ex15_1_{s}_endog"] = scalars(durbin=endog["durbin"], wu=endog["statistic"])
    print(s, round(res.params[part], 4), round(res.std_errors[part], 4), globals()[f"ex15_1_{s}_endog"].params.round(3).to_dict())
ex15_1_f_first = sp.regress(f"dfmfd ~ {X} + {' + '.join(Z['f'])}", d)
ex15_1_f.summary()

# %% [markdown]
# ## Example 15.2 — The endogenous-treatment model by maximum likelihood
# Stata: `etregress lexptot <exogenous>, treat(dmmfd = <exogenous> mch*)` (the book's `treatreg`)

# %%
for s, part in PART.items():
    et = sp.etregress(d, y="lexptot", x=IV_EXOG, treatment=part, z=IV_EXOG + Z[s], method="mle")
    rho, sigma = et.model_info["rho"], et.model_info["sigma"]
    globals()[f"ex15_2_{s}"] = outcome_eq(et)
    globals()[f"ex15_2_{s}_treat"] = treat_eq(et, part)
    globals()[f"ex15_2_{s}_aux"] = scalars(rho_te=rho, sigma_te=sigma, lambda_te=rho * sigma)
    print(s, globals()[f"ex15_2_{s}"].params[part].round(4), globals()[f"ex15_2_{s}_aux"].params.round(4).to_dict())

# %% [markdown]
# ## Example 15.3 — IV with village fixed effects (1998/99)
# Stata: `egen villmmf = max(dmmfd), by(vill year)`; ...; `xtivreg lexptot year <exogenous> (dmmfd = <exogenous> mch*), fe i(vill)`;
# the female fit with `mch*` as in the book, and with `fch*`

# %%
v = prep(read("hh_98"))
Zv = instruments(v, ["vill", "year"])
XV = ["year"] + IV_EXOG


def xtiv(data, part, z, unit):
    return sp.xtivreg(data, y="lexptot", x=XV, endog=part, instruments=z, id=unit, method="fe")


ex15_3_m = xtiv(v, "dmmfd", Zv["m"], "vill")
ex15_3_f = xtiv(v, "dfmfd", Zv["m"], "vill")       # as in iv.do: the male instruments
ex15_3_f_fch = xtiv(v, "dfmfd", Zv["f"], "vill")
print(ex15_3_m.params.round(4).to_dict())

# %% [markdown]
# ## Example 15.4 — IV with household fixed effects (1991/92–1998/99 panel)
# Stata: `xtivreg lexptot year <exogenous> (dmmfd = <exogenous> mch*), fe i(nh)`; the same with `dfmfd` and `fch*`

# %%
h = prep(read("hh_9198"))
Zh = instruments(h, ["vill", "year"])
ex15_4_m = xtiv(h, "dmmfd", Zh["m"], "nh")
ex15_4_f = xtiv(h, "dfmfd", Zh["f"], "nh")
print(ex15_4_m.params.round(4).to_dict())
