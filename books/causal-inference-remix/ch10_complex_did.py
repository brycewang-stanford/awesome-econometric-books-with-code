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
# # Chapter 10 — Complex Difference-in-Differences
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/10-Complex_Diff_in_Diff.html)),
# Chapter 10, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch10.do`](stata/ch10.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `csdid2 y, ivar(id) time(year) gvar(g) notyet method(stdipw) long2 cluster(state)` | `sp.callaway_santanna(..., estimator="ipw", control_group="notyettreated", base_period="universal", clustervars="state")` | `csdid2` |
# | `estat attgt` | `result.detail` | same |
# | `estat simple` / `group` / `calendar` / `event` | `sp.aggte(result, type="simple" / "group" / "calendar" / "dynamic")` | same |
#
# **How the numbers compare with the book's.** The book adds `wboot` to each
# `estat`, which replaces the analytic standard errors by wild-bootstrap
# ones (random draws); the reference run and the script both use the
# analytic standard errors. The R version of the book's code calls
# `did::att_gt` with the same options and gives the same ATT(g, t).
# `estat event` also prints `Pre_avg`, the average of the pre-treatment
# event-time estimates; `sp.aggte` has no such summary, so it is not
# compared (see the problem report).
#
# **Not covered.** Section 10.2, the triple-difference event-study
# regression: the book prints the code but does not distribute the data it
# runs on (`earnings`, `experimental`, `worker`, `state`).
#
# Original code for this chapter:
# [`10-Complex_Diff_in_Diff.do`](original/10-Complex_Diff_in_Diff.do)
# and [`.R`](original/10-Complex_Diff_in_Diff.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp
from rmx_data import read
from rmxfit import Fit

# %% [markdown]
# ## 10.9 — Implementing Callaway and Sant'Anna with code (`baker.dta`)
#
# Andrew Baker's simulated panel: 1,000 firms in 40 states over 1980–2009,
# treated in four waves (1986, 1992, 1998, 2004) with effects that grow with
# time since treatment. Every firm is eventually treated, so the comparison
# group is the not-yet-treated; `long2` (`base_period="universal"`) compares
# every period with the one just before treatment. Standard errors are
# clustered by state.

# %%
baker = read("baker.dta")
cs = sp.callaway_santanna(baker, y="y", g="treat_date", t="year", i="id", estimator="ipw",
                          control_group="notyettreated", base_period="universal",
                          clustervars="state")
gt = cs.detail
print(gt.round(4).to_string())


def cell(g, t):
    """csdid2's name for ATT(g, t): the two periods compared."""
    g, t, b = int(g), int(t), int(g) - 1
    return f"g{g}_t{min(t, b)}_{max(t, b)}"


def table(names, att, se):
    return Fit(pd.Series(list(att), index=names), pd.Series(list(se), index=names))


sec10_9_attgt = table([cell(g, t) for g, t in zip(gt["group"], gt["time"])], gt["att"], gt["se"])

# %% [markdown]
# The last wave (2004) has no not-yet-treated firms to compare with after
# 2003, so it has no ATT(g, t) of its own: it serves only as a control.
# With `long2` the pre-treatment cells are long differences to the base
# year $g-1$, so they show the pre-trend in levels.
#
# ### Aggregations

# %%
simple = sp.aggte(cs, type="simple")
group = sp.aggte(cs, type="group")
calendar = sp.aggte(cs, type="calendar")
event = sp.aggte(cs, type="dynamic")
sec10_9_simple = table(["SimpleATT"], [simple.estimate], [simple.se])
g, c, e = group.detail, calendar.detail, event.detail
sec10_9_group = table(["GAverage"] + [f"g{int(x)}" for x in g["group"]],
                      [group.estimate, *g["att"]], [group.se, *g["se"]])
sec10_9_calendar = table(["TAverage"] + [f"t{int(x)}" for x in c["time"]],
                         [calendar.estimate, *c["att"]], [calendar.se, *c["se"]])
sec10_9_event = table(["Post_avg"] + [f"tm{-int(x)}" if x < 0 else f"tp{int(x)}"
                                      for x in e["relative_time"]],
                      [event.estimate, *e["att"]], [event.se, *e["se"]])
print(pd.DataFrame({"estimate": [simple.estimate, group.estimate, calendar.estimate, event.estimate],
                    "se": [simple.se, group.se, calendar.se, event.se]},
                   index=["simple", "group", "calendar", "event (post)"]).round(4))

# %%
plt.errorbar(e["relative_time"], e["att"], yerr=1.96 * e["se"], fmt="o", ms=3, capsize=2)
plt.axhline(0, color="k", lw=0.8)
plt.axvline(-1, ls="--", color="grey")
plt.xlabel("years since treatment")
plt.ylabel("ATT(e)")
plt.title("Callaway-Sant'Anna event study, not-yet-treated controls")
plt.show()

# %% [markdown]
# The event-time averages mix waves: from $e = 6$ the 1998 wave drops out
# (its controls run out in 2003) and from $e = 12$ only the 1986 wave is
# left, so the profile jumps although every wave's own effect grows
# smoothly. Section 10.13 of the book re-runs the same `csdid2` command to
# discuss short gaps and long differences; the long-difference (universal
# base) estimates are the ones above.
