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
# # Chapter 24 — Appropriate Control Groups for Panel Data
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 24, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Does firing the manager improve performance?* (English Premier
# League, 2008/09–2017/18) and *Estimating the effect of the 2010 Haiti
# earthquake on GDP* (synthetic control). The authors' code:
# [`ch24-football-manager-replace.do`](original/ch24-football-manager-replace/ch24-football-manager-replace.do),
# [`ch24-haiti-earthquake-gdp.do`](original/ch24-haiti-earthquake-gdp/ch24-haiti-earthquake-gdp.do).
# Stata reference: [`stata/ch24.do`](stata/ch24.do).
#
# The book picks one pseudo-intervention at random when a team-season without
# a manager change has several candidate games (`runiform()`). Here the draw
# comes from `bk_sim.py` (one uniform per row of the workfile, as loaded), and
# the Stata reference reads the same draws.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import cut_at, scalars, stats, tslag

warnings.filterwarnings("ignore", message="One or more strings")

# %% [markdown]
# ## Case study 24.1 — Manager changes

# %%
foot = read("football_managers_workfile.dta")
foot["rowid"] = np.arange(1, len(foot) + 1)
foot = foot.merge(draws("ch24_pseudo"), on="rowid").sort_values(["team", "date"], kind="stable").reset_index(drop=True)
prev = foot.shift(1)
foot["managchange"] = ((foot["team"] == prev["team"]) & (foot["season"] == prev["season"])
                       & (foot["manager_id"] != prev["manager_id"])).astype(int)
ts = foot.groupby(["team", "season"])
foot["countmanagchange"] = ts["managchange"].transform("sum")

# the first three manager changes of a team-season, their game numbers
chg = foot.loc[foot["managchange"] == 1, ["team", "season", "gameno"]].sort_values("gameno")
chg["k"] = chg.groupby(["team", "season"]).cumcount() + 1
nth = chg[chg["k"] <= 3].pivot_table(index=["team", "season"], columns="k", values="gameno")
nth = nth.reindex(columns=[1, 2, 3]).rename(columns=lambda k: f"managch_{k}_gameno").reset_index()
foot = foot.merge(nth, on=["team", "season"], how="left")
m1, m2, m3 = (foot[f"managch_{k}_gameno"] for k in (1, 2, 3))
g, ch = foot["gameno"], foot["managchange"] == 1
before = pd.Series(np.where(ch, g - 1, np.nan))
before = before.mask(g == m2, m2 - m1).mask(g == m3, m3 - m2)
after = pd.Series(np.where(ch, 38 - g, np.nan))
after = after.mask((g == m1) & m2.notna(), m2 - m1).mask((g == m2) & m3.notna(), m3 - m2)
foot["intervention"] = (ch & ~(before < 12) & ~(after < 12)).astype(int)
foot["countinterv"] = foot.groupby(["team", "season"])["intervention"].transform("sum")
ex24_1_counts = scalars(n_change=foot["managchange"].sum(), n_interv=foot["intervention"].sum(),
                        n_ts_nochange=((foot["gameno"] == 1) & (foot["countmanagchange"] == 0)).sum())
print(pd.Series(ex24_1_counts.params))


def event_time(df, flag):
    """Games from the first flagged game of the team-season: -1, -2, ... before,
    +1 (the flagged game), +2, ... from it."""
    first = df["gameno"].where(df[flag] == 1).groupby([df["team"], df["season"]]).transform("min")
    t = df["gameno"] - first
    return t.where(~((t >= 0) & (t <= 38)), t + 1)


foot["t_event"] = event_time(foot, "intervention")
order = foot[["season", "team"]].drop_duplicates().sort_values(["season", "team"])
order["teamseason"] = np.arange(1, len(order) + 1)
foot = foot.merge(order, on=["season", "team"])

# %% [markdown]
# Average points of the 33 treated teams in the 12 games before and after the
# manager change, and in 6-game bins.

# %%
BINS = (-12, -6, 1, 7, 13)
name = lambda t: f"m{-t}" if t < 0 else f"p{t}"
tr = foot[(foot["countinterv"] == 1) & foot["t_event"].between(-12, 12)]
ev = tr.groupby("t_event")["points"].mean()
ex24_1_event = scalars(**{f"pts_{name(int(t))}": v for t, v in ev.items()})
bins = pd.Series(cut_at(ev.index.to_series(), BINS).to_numpy(), index=ev.index)
ex24_1_event6 = scalars(**{f"avg_{name(int(b))}": v for b, v in ev.groupby(bins).mean().items()})
plt.plot(ev.index, ev, "o-")
plt.xlabel("Event time: games to/from manager change")
plt.ylabel("Average points")
plt.show()

# %% [markdown]
# Pseudo-interventions for team-seasons without a manager change: a game
# before game 26 that follows a dip like the real changes (5–8 points in
# games 7–12 before, a drop of 1/6 to 8/6 points per game since, and a loss
# in the last game).

# %%
kept = foot[((foot["countinterv"] == 1) & foot["t_event"].between(-12, 12))
            | (foot["countmanagchange"] == 0)].copy()
L = lambda k: tslag(kept, "points", k, "teamseason", "gameno")
kept["points_b_7_12"] = sum(L(k) for k in range(7, 13))
kept["points_b_1_6"] = sum(L(k) for k in range(1, 7))
kept["dip"] = kept["points_b_1_6"] / 6 - kept["points_b_7_12"] / 6
kept["points_b_1"] = L(1)
pseudo = ((kept["countmanagchange"] == 0) & (kept["dip"] >= -8 / 6) & (kept["dip"] <= -1 / 6)
          & kept["points_b_7_12"].between(5, 8) & (kept["points_b_1"] == 0) & (kept["gameno"] < 38 - 12))
kept["pseudo"] = pseudo.astype(int)
grp = [kept["team"], kept["season"]]
kept["tempcountpseudo"] = kept["pseudo"].groupby(grp).transform("sum")
rand = kept["u"].where(kept["pseudo"] == 1)
randmin = rand.groupby(grp).transform("min")
kept.loc[(kept["tempcountpseudo"] > 1) & (rand != randmin), "pseudo"] = 0
ex24_2_pseudo = scalars(n_pseudo=kept["pseudo"].sum(),
                        n_ts_cand=((kept["tempcountpseudo"] > 0) & (kept["gameno"] == 1)).sum())
for v in ("points_b_7_12", "dip", "points_b_1"):
    for tag, flag in (("i", "intervention"), ("p", "pseudo")):
        globals()[f"ex24_2_pre_{tag}_{v}"] = stats(kept.loc[kept[flag] == 1, v], "min", "p25", "p75", "max", "mean", "N")
print(pd.Series(ex24_2_pseudo.params))

kept["t_event"] = kept["t_event"].fillna(event_time(kept, "pseudo"))
kept = kept[kept["t_event"].between(-12, 12)].copy()
kept["treated"] = (kept["countinterv"] == 1).astype(int)
ev2 = kept.groupby(["t_event", "treated"])["points"].mean().reset_index()
ev2["t6"] = cut_at(ev2["t_event"], BINS)
p6 = ev2.groupby(["treated", "t6"])["points"].mean()
ex24_2_event6 = scalars(**{f"avg{int(tg)}_{name(int(b))}": v for (tg, b), v in p6.items()})
for tg, lab in ((1, "manager change"), (0, "pseudo-intervention")):
    s = ev2[ev2["treated"] == tg]
    plt.plot(s["t_event"], s["points"], "o", label=lab)
plt.xlabel("Event time: games to/from intervention or pseudo intervention")
plt.ylabel("Average points")
plt.legend()
plt.show()

# %% [markdown]
# Team-season × 6-game-bin panel; first differences of average points
# (clustered by team-season), and fixed-effects regressions.

# %%
kept["t6_event"] = cut_at(kept["t_event"], BINS)
pan = kept.groupby(["teamseason", "t6_event"]).agg(treated=("treated", "mean"),
                                                   points6avg=("points", "mean")).reset_index()
pan["t"] = pan["t6_event"].rank(method="dense").astype(int)
pan["Dp6avg"] = pan["points6avg"] - tslag(pan, "points6avg", 1, "teamseason", "t")
for v, b in (("before_7_12", -12), ("before_1_6", -6), ("after_1_6", 1), ("after_7_12", 7)):
    pan[v] = (pan["t6_event"] == b).astype(int)
    pan[f"treatedX{v}"] = pan["treated"] * pan[v]


def fd(rhs, sub):
    return sp.regress(f"Dp6avg ~ {rhs}", data=sub.dropna(subset=["Dp6avg"]), cluster="teamseason")


def fe(rhs, sub):
    return sp.panel(sub, f"points6avg ~ {rhs}", entity="teamseason", time="t", method="fe", cluster="teamseason")


ex24_3_fd_treated = fd("after_1_6 + after_7_12", pan[pan["treated"] == 1])
ex24_3_fd_control = fd("after_1_6 + after_7_12", pan[pan["treated"] == 0])
ex24_3_fd_both = fd("after_1_6 + after_7_12 + treated + treatedXafter_1_6 + treatedXafter_7_12", pan)
ex24_3_fe_treated = fe("before_7_12 + after_1_6 + after_7_12", pan[pan["treated"] == 1])
ex24_3_fe_control = fe("before_7_12 + after_1_6 + after_7_12", pan[pan["treated"] == 0])
ex24_3_fe_both = fe("before_7_12 + after_1_6 + after_7_12 + treatedXbefore_7_12 + treatedXafter_1_6"
                    " + treatedXafter_7_12", pan)
print(ex24_3_fd_both.summary())
print(ex24_3_fe_both.summary())

# %% [markdown]
# ## Case study 24.2 — The Haiti earthquake: synthetic control
#
# Haiti and a donor pool of 22 low-income countries, 2004–2015. Predictors:
# the 2004–2009 averages of consumption, exports, imports, gross capital
# formation, land, population, inflation and GDP per capita, and total GDP in
# 2005, 2007 and 2009. The book runs `synth ..., nested`, Stata's numerical
# search over the predictor weights V; `sp.synth(..., v_method="nested")` is
# the same Abadie–Diamond–Hainmueller problem with its own optimizer. Stata
# reports the donor weights rounded to three decimals, so they are compared
# rounded here too.

# %%
haiti = read("haiti-earthquake-mod.dta")
POOL = ["Benin", "Burkina Faso", "Burundi", "Bangladesh", "Cambodia", "Cameroon", "Kenya", "Kyrgyz Republic",
        "Liberia", "Madagascar", "Mali", "Moldova", "Mozambique", "Nicaragua", "Nepal", "Rwanda", "Senegal",
        "Sierra Leone", "Sudan", "Tanzania", "Togo", "Uganda", "Haiti"]
haiti = haiti[haiti["country"].isin(POOL)].copy()
codes = sorted(haiti.loc[haiti["country"] != "Haiti", "countrycode"].unique())
haiti["ccode"] = haiti["countrycode"].map({c: i + 2 for i, c in enumerate(codes)}).fillna(1).astype(int)
ex24_4_haiti = stats(haiti.loc[haiti["ccode"] == 1, "gdptb_us"], "N", "mean", "min", "max")
COV = ["cons", "exp", "imp", "gcf", "land", "pop", "inf", "gdppc_w"]
# a few covariates are missing after 2009; they are not used (the predictors
# are 2004-2009 averages), so they are filled to keep those years in the panel
syn_data = haiti[["ccode", "year", "gdptb_us"] + COV].copy()
syn_data[COV] = syn_data.groupby("ccode")[COV].ffill()
predictors = ([(c, slice(2004, 2009), "mean") for c in COV]
              + [("gdptb_us", y, "mean") for y in (2005, 2007, 2009)])
syn = sp.synth(syn_data, outcome="gdptb_us", unit="ccode", time="year", treated_unit=1, treatment_time=2010,
               special_predictors=predictors, v_method="nested", placebo=False)
w = syn.model_info["weights"].set_index("unit")["weight"]
w3 = w.round(3)
ex24_4_synth_w = scalars(**{f"w{int(u)}": w3.get(u, 0.0) for u in range(2, 24)})
wide = syn_data.pivot(index="year", columns="ccode", values="gdptb_us")
synthetic = wide[w3.index].mul(w3, axis=1).sum(axis=1)
gap_unrounded = wide[1] - wide[w.index].mul(w, axis=1).sum(axis=1)
ex24_4_synth_fit = scalars(rmspe=float(np.sqrt((gap_unrounded.loc[2004:2009] ** 2).mean())))
ex24_4_synth_y = scalars(**{f"y{y}": v for y, v in synthetic.items()})
ex24_4_synth_gap = scalars(**{f"g{y}": v for y, v in (np.log(wide[1]) - np.log(synthetic)).items()})
print(pd.DataFrame({"weight": w, "rounded": w3}).assign(country=lambda d: d.index.map(
    haiti.drop_duplicates("ccode").set_index("ccode")["country"]))[w > 1e-4])
plt.plot(wide.index, wide[1], label="Haiti")
plt.plot(wide.index, synthetic, "--", label="Synthetic Haiti")
plt.axvline(2010, ls=":", color="gray")
plt.ylabel("Total GDP, constant USD, billion")
plt.legend()
plt.show()

# %% [markdown]
# Not in the book: the same predictors with Stata's default V (without
# `nested`), which comes from a regression and involves no search:
# `v_method="regression"`.

# %%
syn_reg = sp.synth(syn_data, outcome="gdptb_us", unit="ccode", time="year", treated_unit=1, treatment_time=2010,
                   special_predictors=predictors, v_method="regression", placebo=False)
w_reg = syn_reg.model_info["weights"].set_index("unit")["weight"]
ex24_5_synth_reg_w = scalars(**{f"w{int(u)}": w_reg.round(3).get(u, 0.0) for u in range(2, 24)})
gap_reg = wide[1] - wide[w_reg.index].mul(w_reg, axis=1).sum(axis=1)
ex24_5_synth_reg_fit = scalars(rmspe=float(np.sqrt((gap_reg.loc[2004:2009] ** 2).mean())))
print(pd.Series(ex24_5_synth_reg_fit.params), w_reg[w_reg > 1e-4].round(3).to_dict())

# %% [markdown]
# Not in the book either: V fixed by hand, equal weights on the eleven
# predictors (Stata `customV()`, `custom_v=` in `sp.synth`; both scale the
# predictors by their standard deviation first). With V given, the donor
# weights solve a quadratic program and there is no search to stop early.

# %%
# Stata: synth ..., customV(1 1 1 1 1 1 1 1 1 1 1)
syn_cv = sp.synth(syn_data, outcome="gdptb_us", unit="ccode", time="year", treated_unit=1, treatment_time=2010,
                  special_predictors=predictors, custom_v=[1.0] * len(predictors), placebo=False)
w_cv = syn_cv.model_info["weights"].set_index("unit")["weight"]
ex24_6_synth_cv_w = scalars(**{f"w{int(u)}": w_cv.round(3).get(u, 0.0) for u in range(2, 24)})
gap_cv = wide[1] - wide[w_cv.index].mul(w_cv, axis=1).sum(axis=1)
ex24_6_synth_cv_fit = scalars(rmspe=float(np.sqrt((gap_cv.loc[2004:2009] ** 2).mean())))
print(pd.Series(ex24_6_synth_cv_fit.params), w_cv[w_cv > 1e-4].round(3).to_dict())

# %%
_NESTED = ("`synth ..., nested` is a numerical search over the predictor weights V and stops at a "
           "local optimum: its donor weights (Togo 0.537, Cameroon 0.193, Burundi 0.178, Nicaragua 0.078, "
           "Liberia 0.013) give a pre-2010 RMSPE of 0.0843; `sp.synth(..., v_method='nested')` finds "
           "Togo 0.767, Cameroon 0.191, Nicaragua 0.042, RMSPE 0.0679, a lower value of the same objective. "
           "Not a StatsPAI problem.")
PARITY_NOTES = {
    "ex24_4_synth_w": _NESTED,
    "ex24_4_synth_fit": _NESTED,
    "ex24_4_synth_y": _NESTED + " The synthetic GDP series differ by at most 0.03 (billion USD).",
    "ex24_4_synth_gap": _NESTED + " The log gaps differ by at most 0.005; compared relatively, the "
                        "near-zero pre-2010 gaps fail.",
}
