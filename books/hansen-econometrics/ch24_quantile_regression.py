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
# # Chapter 24 — Quantile Regression
#
# Hansen, *Econometrics*, Chapter 24: the effect of tracking on the
# distribution of test scores (DDK2011). The do-file
# [`stata/ch24.do`](stata/ch24.do) runs the author's `chapter24.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. The author's
# cluster bootstrap is run here with `sp.bootstrap` (200 resamples, for
# speed) but not compared: the two programs resample differently.
#
# Original code for this chapter: [`chapter24.do`](original/chapter24.do) and
# the figure programs [`figure24_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32
from hfit import Fit

ddk = read_data("DDK2011")
ddk["testscore"] = f32((ddk.totalscore - ddk.totalscore.mean()) / ddk.totalscore.std(ddof=1))
d = ddk.dropna(subset=["testscore", "tracking"])


def qfit(r):
    t = r.detail.set_index("variable")
    const = next(i for i in t.index if i in ("const", "Intercept", "_cons"))
    return Fit(pd.Series(t.coefficient[["tracking", const]].to_numpy(), index=["tracking", "_cons"]),
               pd.Series(t.se[["tracking", const]].to_numpy(), index=["tracking", "_cons"]),
               nobs=int(r.model_info["n_obs"]))


# %%
rows = {}
for q in (1, 3, 5, 7, 9):
    r = sp.qreg(d, "testscore ~ tracking", quantile=q / 10)
    globals()[f"sec24_10_q{q}"] = qfit(r)
    rows[q / 10] = globals()[f"sec24_10_q{q}"].params
print(pd.DataFrame(rows).T.round(4))

# %%
bs = sp.bootstrap(d[["testscore", "tracking", "schoolid"]],
                  lambda s: sp.qreg(s, "testscore ~ tracking", quantile=0.5).params["tracking"],
                  n_boot=200, cluster="schoolid", seed=8152020)
print(f"median effect: cluster bootstrap se {bs.se:.4f}")
