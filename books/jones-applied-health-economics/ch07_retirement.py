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
# # Chapter 7 — Health and retirement: discrete-time hazard models
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# BHPS men aged 50 to 64: a latent health stock from an ordered probit of
# self-assessed health on specific health problems, then the hazard of
# retirement, wave by wave, as a function of health limitations (lagged, at the
# first wave and a "shock"), with age dummies as the baseline hazard. The Stata
# reference run is [`stata/ch07.do`](stata/ch07.do).
#
# | Book (Stata) | StatsPAI / pandas |
# |---|---|
# | `oprobit hlstatc4 hlparms ...` | `sp.oprobit(f, d)` |
# | `stset time, id(pid) failure(retired==1) origin(risk50) enter(age0)` | pandas: one spell per wave, (t − 1, t] |
# | `sts graph, by(hlltyes0)` (Kaplan–Meier) | `sp.kaplan_meier(d, duration="t", event="_d", group="hlltyes0", start="t0")` |
# | `cloglog _d ... age53-age64` ; `estat ic` | `sp.cloglog(f, d)` |
# | `glm _d ..., f(bin) l(cloglog)` | `sp.glm(f, d, family="binomial", link="cloglog")` |
# | `xtcloglog _d ..., re` | `sp.mecloglog(d, "_d", x, "pid", nAGQ=12)` |
#
# The `eform` option only changes the display. `xtcloglog, re` integrates the
# random effect with 12 mean-variance adaptive quadrature points;
# `sp.mecloglog(nAGQ=12)` uses 12 mode-curvature adaptive points (Stata's
# `intmethod(aghermite)` in `mecloglog`). Each `sp.mecloglog` fit takes about
# nine minutes.
#
# **Not covered.** Jenkins's `pgmhaz8` and `hshaz` (discrete-time
# proportional hazards with gamma and with discrete-mixture heterogeneity: no
# StatsPAI counterpart). The life tables of `ltable` and the plots are
# replaced by the Kaplan–Meier survivor function at chosen durations.
#
# Original code for this chapter: [`AHE_2ed_Ch_7.do`](original/AHE_2ed_Ch_7.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ahefit import Fit, ic, km_at, only, scalars, summ
from ahe_data import read

QUAD = ("the quadrature rule: xtcloglog, re uses 12 mean-variance adaptive points, sp.mecloglog(nAGQ=12) "
        "12 mode-curvature points; Stata's mecloglog with intmethod(mcaghermite) intpoints(12) gives "
        "StatsPAI's numbers")
PARITY_NOTES = {
    "sec7_5_xtcloglog": QUAD + " (log likelihood -457.4777809 in both; xtcloglog -457.4777757). The "
                        "coefficients differ by up to 1.2e-4 (lHseMort -0.0102218 vs -0.0102206)",
    "sec7_5_xtcloglog_aux": QUAD + "; lnsig2u -0.52987 vs -0.52977",
    "sec7_5_xtcloglog_cond": QUAD + ". The log likelihood agrees to 2e-12; the largest difference is Scot, "
                             "whose coefficient is near zero (0.002057 vs 0.002054)",
    "sec7_5_xtcloglog_cond_aux": QUAD + " (lnsig2u -2.379139, Stata's mecloglog -2.379139, xtcloglog -2.378955; "
                                 "the variance is close to zero, SE of lnsig2u 4.58)",
}

d = read("ch7")
d = d[d["male"] == 1].copy()

# %% [markdown]
# ## Section 7.2 — The data by retirement status
# Stata: `summ $summvars`; `bysort retired: summ $summvars`

# %%
summvars = ("retired hlltyes sah4ex sah4gvg sah4fair sah4vpp shlltyes ssah4ex ssah4gvg ssah4fair ssah4vpp "
            "m2lnhinc HseOwn HseMort HseRent HseAuthAss marcoup deghdeg hndalev ocse everppenr everemppr "
            "privcomp0 civlocgov0 jbsecto0 lspjb").split()
sec7_2_summ = summ(d, summvars)
sec7_2_summ_ret0 = summ(d[d["retired"] == 0], summvars)
sec7_2_summ_ret1 = summ(d[d["retired"] == 1], summvars)
print(pd.DataFrame({"not retired": sec7_2_summ_ret0.params.filter(like="mean_"),
                    "retired": sec7_2_summ_ret1.params.filter(like="mean_")}).round(3))

# %% [markdown]
# ## Section 7.3 — A latent health stock
# Stata: `oprobit hlstatc4 hlparms hlpsee ... hlpothr`; `predict sahlat, xb`

# %%
hlp = "hlparms hlpsee hlphear hlpskin hlpchest hlpheart hlpstom hlpdiab hlpanx hlpalch hlpepil hlpmigr hlpothr".split()
oprobit = sp.oprobit("hlstatc4 ~ " + " + ".join(hlp), d)
sec7_3_oprobit = only(oprobit, hlp)
cuts = [c for c in oprobit.params.index if c not in hlp]
sec7_3_oprobit_cuts = scalars(**{f"cut{j}": oprobit.params[c] for j, c in enumerate(cuts, 1)},
                              **{f"cut{j}_se": oprobit.std_errors[c] for j, c in enumerate(cuts, 1)})
print(oprobit.summary())

# %% [markdown]
# ## Section 7.4 — The risk set
# Analysis time is age minus 50. Each wave is a spell from the previous wave's age to this
# wave's; a man enters at his age at wave 1 (so the wave-1 spell is not at risk) and leaves
# at his first retirement. Stata: `stset time, id(pid) failure(retired == 1) origin(risk50) enter(age0)`

# %%
d = d.sort_values(["pid", "wavenum"]).reset_index(drop=True)
g = d.groupby("pid")
d["lhlltyes"] = g["hlltyes"].shift(1)
d["hlltyes0"] = g["hlltyes"].transform("first")
d["age0"] = g["age"].transform("first")
d["time"] = d["age0"] + d["wavenum"] - 1
d = d[~((d["time"] >= 65) | (d["age"] >= 65))].copy()
g = d.groupby("pid")
d["t"] = d["time"] - 50
d["t0"] = g["t"].shift(1).fillna(0)
d["_d"] = (d["retired"] == 1).astype(int)
before = g["_d"].transform(lambda s: s.shift(1).fillna(0).cummax())  # retired in an earlier spell
d["_st"] = (d["t"] > d["age0"] - 50) & (before == 0)
risk = d[d["_st"]].copy()
sec7_4_stset = scalars(at_risk=len(risk), retirements=risk["_d"].sum(), t_mean=risk["t"].mean())
print(len(risk), "spells at risk,", risk["_d"].sum(), "retirements")

# %% [markdown]
# ## Section 7.4 — Kaplan–Meier: proportion not retired, by health limitation at wave 1
# Stata: `sts generate S = s, by(hlltyes0)`

# %%
km = sp.kaplan_meier(risk, duration="t", event="_d", group="hlltyes0", start="t0")
times = [4, 6, 8, 10, 12, 14]
sec7_4_km = scalars(**km_at(km, times, group=0, prefix="S0_"), **km_at(km, times, group=1, prefix="S1_"))
print(sec7_4_km.params.round(4).to_string())

# %% [markdown]
# ## Section 7.5 — Discrete-time hazard of retirement (complementary log-log)
# Stata: `cloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64, eform`; `estat ic`;
# `glm _d ..., f(bin) l(cloglog) eform`

# %%
for k in range(50, 65):
    risk[f"age{k}"] = (risk["age"] == k).astype(float)
xvars = ("lspjb marcoup deghdeg hndalev ocse lHseMort lHseAuthAss lHseRent m2lnhinc everppenr everemppr "
         "privcomp0 civlocgov0 jbsecto0 NorthE NorthW SouthW London Midland Scot Wales").split()
ages = [f"age{k}" for k in range(53, 65)]
rhs = ["lhlltyes", "hlltyes0", "shlltyes"] + xvars + ages
sec7_5_cloglog = sp.cloglog("_d ~ " + " + ".join(rhs), risk)
sec7_5_cloglog_ic = ic(sec7_5_cloglog)
sec7_5_glm = sp.glm("_d ~ " + " + ".join(rhs), risk, family="binomial", link="cloglog")
print(sec7_5_cloglog.summary())


# %% [markdown]
# The random-effects complementary log-log (`xtcloglog _d ..., re`): coefficients, and the log
# likelihood, AIC, BIC and the log variance of the random effect (Stata's `/lnsig2u`).


# %%
def xtcloglog(data, xs):
    r = sp.mecloglog(data, "_d", xs, "pid", nAGQ=12)
    b = pd.Series(r.params, dtype=float)[["_cons"] + xs]
    se = pd.Series(r.std_errors, dtype=float)[b.index]
    v, v_se = r.variance_components["var(_cons)"], r.variance_components_se["var(_cons)"]
    aux = scalars(ll=r.log_likelihood, aic=r.aic, bic=r.bic, lnsig2u=np.log(v), lnsig2u_se=v_se / v)
    return r, Fit(b, se, int(r.n_obs)), aux


r, sec7_5_xtcloglog, sec7_5_xtcloglog_aux = xtcloglog(risk, rhs)
print(r.summary())

# %% [markdown]
# ### Conditional on no health limitation at wave 1
# Stata: `drop if hlltyes0 == 1`; `cloglog _d lhlltyes shlltyes $xvars age53-age64`;
# `xtcloglog _d lhlltyes shlltyes $xvars age53-age64, re`

# %%
cond = risk[risk["hlltyes0"] != 1]
rhs_c = ["lhlltyes", "shlltyes"] + xvars + ages
sec7_5_cloglog_cond = sp.cloglog("_d ~ " + " + ".join(rhs_c), cond)
sec7_5_cloglog_cond_ic = ic(sec7_5_cloglog_cond)
print(sec7_5_cloglog_cond_ic.params.round(3).to_string())
r, sec7_5_xtcloglog_cond, sec7_5_xtcloglog_cond_aux = xtcloglog(cond, rhs_c)
print(sec7_5_xtcloglog_cond_aux.params.round(4).to_string())
