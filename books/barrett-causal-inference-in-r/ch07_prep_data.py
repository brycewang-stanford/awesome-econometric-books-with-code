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
# # Chapter 7 — Preparing data to answer causal questions
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 7,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# The question of the next chapters: did Extra Magic Morning hours at Magic
# Kingdom change the average posted wait for the Seven Dwarfs Mine Train
# between 9 and 10 AM in 2018? This chapter builds the analysis data,
# `seven_dwarfs_9`, from the raw touringplans data: the wait times of every
# day 2015–2021 (`seven_dwarfs_train`) and the park's metadata
# (`parks_metadata_raw`), and looks for positivity problems. The chapter is
# data preparation (dplyr in the book, pandas here); the results are the
# tables the book prints.
#
# Original code for this chapter:
# [`07-prep-data.qmd`](original/chapters/07-prep-data.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
from cir_data import load
from cirfit import scalars

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## Extra Magic Mornings by year
#
# ```stata
# count if year == `y' & mkemhmorn == `m'
# ```

# %%
pm_raw = load("parks_metadata_raw")
cnt = pm_raw.groupby(["year", "mkemhmorn"]).size()
print(cnt.unstack())
ex7_1 = scalars(**{f"y{int(y)}_{int(m)}": n for (y, m), n in cnt.items()})

# %% [markdown]
# ## The outcome: average posted wait between 9 and 10 AM
#
# One negative actual wait is an error and is dropped; the waits of each day
# and hour of 2018 are averaged; hours without a recorded wait give `NA`.
#
# ```stata
# drop if wait_minutes_actual < 0
# collapse (mean) wait_minutes_posted wait_minutes_actual, by(park_date hour)
# ```

# %%
raw = load("seven_dwarfs_train")
kept = raw[(raw["wait_minutes_actual"] >= 0) | raw["wait_minutes_actual"].isna()]
kept = kept[kept["park_date"].str[:4] == "2018"].assign(hour=pd.to_datetime(kept["wait_datetime"]).dt.hour)
waits = ["wait_minutes_posted", "wait_minutes_actual"]
s9 = kept.groupby(["park_date", "hour"])[waits].mean().add_suffix("_avg").reset_index()
s9 = s9[s9["hour"] == 9].reset_index(drop=True)
print(s9.head())
ex7_2 = scalars(n_raw=len(raw), n_kept=len(raw) - (raw["wait_minutes_actual"] < 0).sum(), days=len(s9),
                posted_sum=s9["wait_minutes_posted_avg"].sum(), actual_sum=s9["wait_minutes_actual_avg"].sum(),
                posted_na=s9["wait_minutes_posted_avg"].isna().sum(),
                actual_na=s9["wait_minutes_actual_avg"].isna().sum())

# %% [markdown]
# ## Exposure and confounders
#
# The proportion of days with Extra Magic Mornings by month, the ticket
# season by month (with the month–season combinations that never occur), and
# the closing times (seconds after midnight).

# %%
pm = pm_raw.rename(columns={"date": "park_date", "mkemhmorn": "park_extra_magic_morning",
                            "wdw_ticket_season": "park_ticket_season", "wdwmaxtemp": "park_temperature_high",
                            "mkclose": "park_close"})
pm = pm[["park_date", "park_extra_magic_morning", "park_ticket_season", "park_temperature_high", "park_close"]]
pm = pm[pm["park_date"].str[:4] == "2018"].reset_index(drop=True)
month = pm["park_date"].str[5:7].astype(int)
prop = pm.groupby(month)["park_extra_magic_morning"].mean()
print(prop.round(3))
ex7_3 = scalars(**{f"m{m}": v for m, v in prop.items()})
season = pd.crosstab(month, pm["park_ticket_season"]).reindex(columns=["peak", "regular", "value"], fill_value=0)
print(season)
ex7_4 = scalars(**{f"{s}_m{m}": season.loc[m, s] for s in season.columns for m in season.index})
close = pm["park_close"].value_counts().sort_index()
print(close)
ex7_5 = scalars(**{f"c{int(c)}": n for c, n in close.items()})

# %% [markdown]
# ## Joining outcome and confounders
#
# Three days of 2018 have no wait times at 9 AM. Some closing times never
# occur with Extra Magic Mornings, and only one cold day (below 60 °F) had
# them: possible positivity violations. The book then bins the confounders
# (temperature in three equal-width bins, `cut(breaks = 3)`; closing time
# early / standard / late) and finds cells where every day, or none, was
# exposed.

# %%
missing_days = (~pm["park_date"].isin(s9["park_date"])).sum()
s9 = s9.merge(pm, on="park_date", how="left")
cc = s9.groupby(["park_close", "park_extra_magic_morning"]).size()
cold = s9[s9["park_temperature_high"] < 60]["park_extra_magic_morning"].value_counts().sort_index()
ex7_6 = scalars(missing_days=missing_days,
                **{f"c{c}_{e}": cc.get((c, e), 0) for c in (59400, 75600) for e in (0, 1)},
                cold0=cold.get(0, 0), cold1=cold.get(1, 0))
print(ex7_6.params)

t = s9["park_temperature_high"]
lo, hi = t.min(), t.max()
breaks = np.linspace(lo, hi, 4)
breaks[0], breaks[-1] = lo - (hi - lo) / 1000, hi + (hi - lo) / 1000
s9["tb"] = pd.cut(t, breaks, labels=[1, 2, 3]).astype(int)
h = s9["park_close"] // 3600
s9["cb"] = np.select([(h > 12) & (h < 19), (h >= 19) & (h < 24)], [1, 2], 3)
pe = s9.groupby(["cb", "tb", "park_ticket_season"])["park_extra_magic_morning"].mean()
cells = {f"p{c}_{b}_{s}": pe.get((c, b, s), 0.0) for c in (1, 2, 3) for b in (1, 2, 3)
         for s in ("peak", "regular", "value")}
ex7_7 = scalars(**cells)
print(pd.Series(cells).round(3))
print("cells with all or no days exposed:", sum(v in (0, 1) for v in cells.values()))
