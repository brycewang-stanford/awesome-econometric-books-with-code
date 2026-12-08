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
# # Chapter 17 — Panel data, time series data, causation
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 17, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): NBA team
# revenue over ten seasons with pooled OLS, random effects and fixed
# effects; a logit model for high earnings with average marginal effects;
# and US interest rates with autocorrelated errors, Newey–West standard
# errors, the Breusch–Godfrey test, a distributed-lag model and impulse
# responses. The Stata reference run is
# [`stata/ch17.do`](stata/ch17.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `xtsum x` | `sp.xtsum(d, ["x"], id="teamid")` |
# | `regress y x, vce(cluster teamid)` | `sp.regress("y ~ x", data=d, cluster="teamid")` |
# | `xtreg y x, re` / `fe` | `sp.panel(d, "y ~ x", entity="teamid", time=..., method="re"` / `"fe")` |
# | `xtreg y x, fe vce(robust)` | `sp.panel(..., method="fe", robust="cluster", cluster="teamid", ssc="stata")` |
# | `logit y x, vce(robust)`; `margins, dydx(*)` | `sp.logit("y ~ x", data=d, robust="robust")`; `sp.margins(m, d)` |
# | `newey y x, lag(24)` | `sp.regress("y ~ x", data=d, robust="newey", hac_lags=24)` |
# | `estat bgodfrey, lags(12)` | `sp.estat(m, "bgodfrey", lags=12)` |
# | `corrgram u` (40 lags) | `sp.corrgram(d, "u", lags=40)` |
# | `l.x`, `l2.x`, `f2.y` | pandas `shift(1)`, `shift(2)`, `shift(-2)` on the time-ordered data |
#
# The numbers are the book's (Table 17.2: wins 0.00255 in the pooled
# regression, standard error 0.00071 default, 0.00098 clustered).
#
# Three workarounds, all listed in the notes on StatsPAI: `season` is both a
# regressor and the panel's time variable, which StatsPAI 1.47.0 refuses
# (`ValueError: The column label 'season' is not unique`), so a copy of it
# is passed as `time=`; `sp.xtsum` cannot summarize the panel id itself
# (the book's `xtsum ... teamid`), so it summarizes a copy; and clustered standard errors after `sp.panel` need
# `ssc="stata"` to get Stata's G/(G − 1) factor (the default follows
# linearmodels).
#
# **Not covered.** `xtdescribe` (a pattern listing) and the figures.
#
# Original code for this chapter: [`aed_ch17.do`](original/stata/aed_ch17.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import cg, fitstats, mg, re_info, scalars, summ, test_dict, xts

# %% [markdown]
# ## 17.3 NBA team revenue (Table 17.1)

# %%
nba = read("nba")
V = ["revenue", "lnrevenue", "wins", "season", "playoff", "champ", "allstars", "lncitypop", "teamid"]
sec17_3_summ = summ(nba, V)
# StatsPAI 1.47.0 cannot take the panel id itself among the variables
# (TypeError in pd.factorize); its xtsum goes through a copy of the column
xt = sp.xtsum(nba.assign(teamid_copy=nba["teamid"]), V[:-1] + ["teamid_copy"], id="teamid")
print(xt.round(4))
for v in V[:-1]:
    globals()[f"sec17_3_xtsum_{v}"] = xts(xt, v)
sec17_3_xtsum_teamid = xts(xt, "teamid_copy")

# %% [markdown]
# Within and between variation of log revenue by hand: team means, and
# deviations from them.

# %%
nba["meanlnrev"] = nba.groupby("teamid")["lnrevenue"].transform("mean")
nba["mdifflnrev"] = nba["lnrevenue"] - nba["meanlnrev"]
first = nba.groupby("teamid").head(1)
sec17_3_between = summ(first, ["meanlnrev"])
sec17_3_within = summ(nba, ["lnrevenue", "mdifflnrev"])
sec17_3_ols_wins = sp.regress("lnrevenue ~ wins", data=nba)
c = nba[V[:-1]].corr()
sec17_3_corr = scalars(**{f"r{i + 1}_{j + 1}": c.iloc[i, j] for i in range(len(V) - 1) for j in range(i)})

# %% [markdown]
# ## Pooled OLS (Table 17.2)

# %%
sec17_3_olsdef = sp.regress("lnrevenue ~ wins + season", data=nba)
sec17_3_olshet = sp.regress("lnrevenue ~ wins + season", data=nba, robust="hc1")
sec17_3_olsclu = sp.regress("lnrevenue ~ wins + season", data=nba, cluster="teamid")
print(sp.regtable(sec17_3_olsdef, sec17_3_olshet, sec17_3_olsclu))

# %% [markdown]
# ## Pooled, random effects and fixed effects (Table 17.3)

# %%
X = "wins + season + playoff + champ + allstars + lncitypop"
nba["t"] = nba["season"]          # season is also a regressor; see the note above
sec17_3_long_het = sp.regress("lnrevenue ~ " + X, data=nba, robust="hc1")
sec17_3_long_clu = sp.regress("lnrevenue ~ " + X, data=nba, cluster="teamid")
sec17_3_redef = sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="t", method="re")
sec17_3_redef_info = re_info(sec17_3_redef)
sec17_3_rerob = sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="t", method="re",
                         robust="cluster", cluster="teamid", ssc="stata")
sec17_3_fedef = sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="t", method="fe")
sec17_3_feclu = sp.panel(nba, "lnrevenue ~ " + X, entity="teamid", time="t", method="fe",
                         robust="cluster", cluster="teamid", ssc="stata")
print(sp.regtable(sec17_3_long_het, sec17_3_long_clu, sec17_3_redef, sec17_3_rerob, sec17_3_fedef, sec17_3_feclu))

# %% [markdown]
# ## 17.6 Causation: logit and linear probability model for earnings above $60,000

# %%
e = read("earnings_complete")
e["dbigearn"] = (e["earnings"] > 60000).astype(float)
sec17_6_summ = summ(e, ["dbigearn"])
sec17_6_logit = sp.logit("dbigearn ~ age + education", data=e, robust="robust")
sec17_6_margins = mg(sp.margins(sec17_6_logit, e))
sec17_6_lpm = sp.regress("dbigearn ~ age + education", data=e, robust="hc1")
print(sp.margins(sec17_6_logit, e))

# %% [markdown]
# ## 17.5 Time series: US interest rates, 1982–2015
#
# Ten-year and one-year Treasury rates (`gs10`, `gs1`), monthly, and their
# changes (`dgs10`, `dgs1`). `corrgram` reports 40 lags by default.

# %%
ir = read("interestrates").sort_values("time").reset_index(drop=True)
sec17_5_summ = summ(ir, ["gs10", "gs1", "dgs10", "dgs1"])
for v in ("gs10", "gs1", "dgs10", "dgs1"):
    for k in (1, 2):
        ir[f"L{k}_{v}"] = ir[v].shift(k)
for h in range(0, 5):
    ir[f"F{h}_dgs10"] = ir["dgs10"].shift(-h)


def fit(formula, **kw):
    cols = [c.strip() for c in formula.replace("~", "+").split("+")]
    return sp.regress(formula, data=ir.dropna(subset=cols).reset_index(drop=True), **kw)


def resid_cg(m, lags=40):
    u = pd.DataFrame({"u": np.asarray(m.residuals(), float)})
    return cg(sp.corrgram(u, "u", lags=lags))


# %%
sec17_5_levels = fit("gs10 ~ gs1 + time")
sec17_5_levels_cg = resid_cg(sec17_5_levels)
sec17_5_levels_newey = fit("gs10 ~ gs1 + time", robust="newey", hac_lags=24)
for v in ("gs10", "gs1"):
    globals()[f"sec17_5_cg_{v}"] = cg(sp.corrgram(ir, v, lags=40))
sec17_5_gs10_trend = fit("gs10 ~ time")
sec17_5_gs10_trend_cg = resid_cg(sec17_5_gs10_trend)
sec17_5_gs1_trend = fit("gs1 ~ time")

# %%
sec17_5_ar1_gs10 = fit("gs10 ~ L1_gs10")
sec17_5_ar1_gs10_cg = resid_cg(sec17_5_ar1_gs10)
sec17_5_ar1_gs10_bg = test_dict(sp.estat(sec17_5_ar1_gs10, "bgodfrey", lags=12, print_results=False))
sec17_5_ar1_gs1 = fit("gs1 ~ L1_gs1")
sec17_5_ar1_gs1_cg = resid_cg(sec17_5_ar1_gs1)
sec17_5_ar1_gs1_bg = test_dict(sp.estat(sec17_5_ar1_gs1, "bgodfrey", lags=12, print_results=False))

# %%
d1 = ir.dropna(subset=["dgs10", "dgs1"]).reset_index(drop=True)
for v in ("dgs10", "dgs1"):
    globals()[f"sec17_5_cg_{v}"] = cg(sp.corrgram(d1, v, lags=40))
sec17_5_levels2 = fit("gs10 ~ gs1 + time")
sec17_5_changes = fit("dgs10 ~ dgs1")
sec17_5_changes_cg = resid_cg(sec17_5_changes)

# %% [markdown]
# A distributed-lag model in changes, and autoregressive models.

# %%
sec17_5_dl_newey = fit("dgs10 ~ dgs1 + L1_dgs1 + L2_dgs1", robust="newey", hac_lags=3)
sec17_5_dl = fit("dgs10 ~ dgs1 + L1_dgs1 + L2_dgs1")
sec17_5_dl_fit = fitstats(sec17_5_dl)
sec17_5_ar2 = fit("dgs10 ~ L1_dgs10 + L2_dgs10")
sec17_5_ar2_cg = resid_cg(sec17_5_ar2)
sec17_5_ar2_bg = test_dict(sp.estat(sec17_5_ar2, "bgodfrey", lags=12, print_results=False))
# the do-file regresses gs1 on l.gs1 and l2.gs10 (sic)
sec17_5_gs1_mixed = fit("gs1 ~ L1_gs1 + L2_gs10")
sec17_5_gs1_mixed_cg = resid_cg(sec17_5_gs1_mixed)
sec17_5_gs1_mixed_bg = test_dict(sp.estat(sec17_5_gs1_mixed, "bgodfrey", lags=12, print_results=False))
sec17_5_ar2_rob = fit("dgs10 ~ L1_dgs10 + L2_dgs10", robust="hc1")
sec17_5_adl = fit("dgs10 ~ L1_dgs10 + L2_dgs10 + dgs1 + L1_dgs1 + L2_dgs1", robust="hc1")
sec17_5_adl_cg = resid_cg(sec17_5_adl)

# %% [markdown]
# A model in levels with lags (spurious-regression check), and the impulse
# responses of the ten-year rate to the one-year rate from local
# projections, h = 0, …, 4 months ahead.

# %%
sec17_5_spu = fit("gs10 ~ gs1 + L1_gs10 + L1_gs1")
sec17_5_spu_newey = fit("gs10 ~ gs1 + L1_gs10 + L1_gs1", robust="newey", hac_lags=24)
sec17_5_spu_cg = resid_cg(sec17_5_spu_newey)
sec17_5_impulse2 = fit("F2_dgs10 ~ L1_dgs10 + L2_dgs10 + dgs1 + L1_dgs1 + L2_dgs1", robust="newey", hac_lags=2)
for h in range(0, 5):
    globals()[f"sec17_5_impulse_h{h}"] = fit(f"F{h}_dgs10 ~ L1_dgs10 + L2_dgs10 + dgs1 + L1_dgs1 + L2_dgs1",
                                             robust="newey", hac_lags=4)
print(pd.DataFrame({h: [globals()[f"sec17_5_impulse_h{h}"].params["dgs1"],
                        globals()[f"sec17_5_impulse_h{h}"].std_errors["dgs1"]] for h in range(5)},
                   index=["b", "se"]).round(4))
