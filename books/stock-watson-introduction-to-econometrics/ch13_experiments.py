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
# # Chapter 13 — Experiments and Quasi-Experiments
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): Project STAR
# (Tables 13.1–13.2), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# Original code for this chapter: [`ch13.do`](original/ch13/ch13.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import scalars, summ

star = read_data("star_sw")

# %% [markdown]
# ## Table 13.1 — Small classes and classes with an aide, grades K–3

# %%
table = {}
for g in ["k", "1", "2", "3"]:
    flag = "stark" if g == "k" else f"star{g}"
    school = "schidkn" if g == "k" else f"schid{g}n"
    d = star[star[flag] == 1].copy()
    y, sc, ra = f"tscore{g}", f"sc{g}", f"ra{g}"
    globals()[f"sec13_1_g{g}_summ"] = summ(d, [y, sc, ra])
    globals()[f"sec13_1_g{g}_robust"] = sp.regress(f"{y} ~ {sc} + {ra}", data=d, robust="hc1")
    cl = sp.regress(f"{y} ~ {sc} + {ra}", data=d, cluster=school)
    globals()[f"sec13_1_g{g}_cluster"] = cl
    d["ts_std"] = (d[y] / d[y].std(ddof=1)).astype("float32").astype(float)
    globals()[f"sec13_1_g{g}_std"] = sp.regress(f"ts_std ~ {sc} + {ra}", data=d, cluster=school)
    table[{"k": "K", "1": "1", "2": "2", "3": "3"}[g]] = pd.Series(
        {"small class": cl.params[sc], "aide": cl.params[ra], "se small": cl.std_errors[sc],
         "se aide": cl.std_errors[ra], "N": int(cl.nobs)})
print(pd.DataFrame(table).round(2))

# %% [markdown]
# ## Table 13.2 — Adding characteristics and school fixed effects (kindergarten)

# %%
d = star[star.stark == 1]
sec13_2_c1 = sp.regress("tscorek ~ sck + rak", data=d, cluster="schidkn")
sec13_2_c2 = sp.regress("tscorek ~ sck + rak + totexpk", data=d, cluster="schidkn")
sec13_2_c1_fit = scalars(r2a=sec13_2_c1.r2_adj)
sec13_2_c2_fit = scalars(r2a=sec13_2_c2.r2_adj)
d = d.assign(obs=np.arange(len(d)))
sec13_2_c3 = sp.panel(d, "tscorek ~ sck + rak + totexpk", entity="schidkn", time="obs", method="fe",
                      cluster="schidkn")
sec13_2_c4 = sp.panel(d, "tscorek ~ sck + rak + totexpk + boy + freelunk + black + other", entity="schidkn",
                      time="obs", method="fe", cluster="schidkn")
print(sec13_2_c4.summary())
