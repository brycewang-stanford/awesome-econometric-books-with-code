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
# # Chapter 21 — Partial Identification
#
# Huntington-Klein, *The Effect*, Chapter 21, in StatsPAI: are men more likely
# than women to be sent to prison for drug offences (Scottish sentencing data)?
# [`stata/ch21.do`](stata/ch21.do) runs the chapter's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# `rmhbounds` is `sp.mhbounds` on psmatch2's matched sample. Not compared:
# `rbounds`, whose output for a binary outcome the book itself calls garbage.
#
# Original code for this chapter:
# [`PartialIdentification.do`](original/PartialIdentification.do),
# [`PartialIdentification.py`](original/PartialIdentification.py) and
# [`PartialIdentification.R`](original/PartialIdentification.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import _fit

cc = read_data("ccdrug")
groups = {"cul": "drgi_culpability", "cla": "drgi_class", "age": "age", "off": "offense", "pre": "prev_convictions"}
cols = {}
for prefix, var in groups.items():
    levels = sorted(cc[var].dropna().unique())[1:]          # xi omits the first level
    cols[prefix] = []
    for lv in levels:
        name = f"{prefix}_{int(lv)}"
        cc[name] = (cc[var] == lv).astype(float)
        cols[prefix].append(name)
drg = [c for c in cc.columns if c.startswith("drg_")]
controls = cols["age"] + cols["off"] + ["first_offense"] + cols["pre"] + cols["cla"] + cols["cul"] + drg

# %% [markdown]
# ## 21.2 — Sensitivity to omitted variables (`sensemakr`)
#
# ```stata
# sensemakr custody `allcovs', treat(male) gbenchmark(...) kd(1)
# ```
# Three benchmarks, each a confounder as strong as a group of covariates.
# The book's AllCovariates group also contains `male`, the treatment; that is
# not a valid benchmark (`sp.sensemakr` refuses it), so both programs leave it
# out here.

# %%
benchmarks = {"AllCovariates": controls, "DrugCulpability": cols["cul"], "DrugClass": cols["cla"]}
table = {}
for j, (name, vs) in enumerate(benchmarks.items(), start=1):
    r = sp.sensemakr(cc, y="custody", treat="male", controls=controls, benchmark={name: vs}, kd=1)
    print(r.summary())
    table[name] = r
    row = r["benchmark_table"].iloc[0]
    globals()[f"ex21_{j}_treat_coef"] = float(r["beta_treat"])
    globals()[f"ex21_{j}_treat_se"] = float(r["se_treat"])
    globals()[f"ex21_{j}_r2yd_x"] = float(r["partial_r2_yd"])
    globals()[f"ex21_{j}_rv_q"] = float(r["rv_q"])
    globals()[f"ex21_{j}_rv_qa"] = float(r["rv_qa"])
    globals()[f"ex21_{j}_r2dz"] = float(row["r2dz_x"])
    globals()[f"ex21_{j}_r2yz"] = float(row["r2yz_dx"])
    globals()[f"ex21_{j}_adj"] = float(row["adjusted_estimate"])
    globals()[f"ex21_{j}_adjse"] = float(row["adjusted_se"])

# %% [markdown]
# ## 21.2.3 — What about matching?
#
# ```stata
# psmatch2 male i.drgi_culpability i.drgi_class i.age i.offense ///
#     i.prev_convictions first_offense, outcome(custody)
# ```

# %%
pm = sp.psmatch2(cc, treat="male", covariates=cols["cul"] + cols["cla"] + cols["age"] + cols["off"]
                 + cols["pre"] + ["first_offense"], outcome="custody", ps_model="probit")
print(pm.summary())
ex21_4_att = float(pm.att)
ex21_4_seatt = float(pm.se)

# %% [markdown]
# ## 21.2.3 — Mantel–Haenszel bounds on the matched sample
#
# ```stata
# rmhbounds custody, gamma(1(.1)2)
# ```
#
# `rmhbounds` reads psmatch2's `_treated`, `_weight` and `_support`: every
# matched unit enters once, whatever its weight. On these 16,973 matched
# units Stata's `rmhbounds` overflows for every Γ > 1 and prints missing
# values (the book's run does too); `sp.mhbounds` returns finite numbers
# for the whole grid, printed below. Compared: Γ = 1, the Mantel–Haenszel
# statistic (Q⁺ = Q⁻) and its p-value.

# %%
gammas = [round(1 + g / 10, 1) for g in range(11)]
mh = sp.mhbounds(pm.matched_data, "custody", "_treated", weights="_weight", support="_support", gamma=gammas)
g1 = mh.detail.iloc[0]
ex21_5_mhbounds = _fit([("q_plus", g1["Q_mh_plus"]), ("q_minus", g1["Q_mh_minus"]), ("p_plus", g1["p_mh_plus"]),
                        ("p_minus", g1["p_mh_minus"])])
mh.detail
