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
# # Chapter 16 — Instrumental Variable Estimation
#
# Hernán and Robins, *Causal Inference: What If*, Programs 16.1–16.5, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch16.do`](stata/ch16.do) runs `chapter16.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. The instrument is
# the 1982 price of cigarettes in the state of birth.
#
# Original code for this chapter:
# [`chapter16.ipynb`](original/python/chapter16.ipynb),
# [`chapter16.R`](original/r/chapter16.R),
# [`chapter16.sas`](original/sas/chapter16.sas) and
# [`chapter16.do`](original/stata/chapter16.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from whatif_data import read_data
from whatiffit import pick, summ

nhefs = read_data()
ex16_1_price = summ(nhefs, ["price82"])
d = nhefs.dropna(subset=["wt82", "price82"]).copy()
d["highprice"] = (d.price82 > 1.5).astype(float)

# %% [markdown]
# ## Program 16.1 — The usual IV estimator from sample averages

# %%
for z in (0, 1):
    g = d[d.highprice == z]
    globals()[f"ex16_1_pa{z}"] = float(g.qsmk.mean())
    globals()[f"ex16_1_ey{z}"] = float(g.wt82_71.mean())
    globals()[f"ex16_1_n{z}"] = float(len(g))
ex16_1_ttest = float(sp.ttest(d, y="wt82_71", by="highprice").statistic)
ex16_1_iv = (ex16_1_ey1 - ex16_1_ey0) / (ex16_1_pa1 - ex16_1_pa0)
print(f"IV estimate: {ex16_1_iv:.4f}")

# %% [markdown]
# ## Programs 16.2–16.3 — 2SLS and the structural mean model
#
# ```stata
# ivregress 2sls wt82_71 (qsmk = highprice)
# gen psi = 2.396
# gen hspi = wt82_71 - psi*qsmk
# logit highprice hspi
# ```

# %%
ex16_2_iv = sp.iv("wt82_71 ~ (qsmk ~ highprice)", data=d, small=False)
print(ex16_2_iv.summary())
psi = float(np.float32(2.396))                       # gen psi = 2.396 stores a float
d["hspi"] = (d.wt82_71 - psi * d.qsmk).astype("float32").astype(float)
ex16_3_logit = sp.logit("highprice ~ hspi", data=d)

# %% [markdown]
# ## Program 16.4 — Other cut points for the instrument

# %%
for k, cut in enumerate([1.6, 1.7, 1.8, 1.9], start=1):
    d["highprice"] = (d.price82 > cut).astype(float)
    r = sp.iv("wt82_71 ~ (qsmk ~ highprice)", data=d, small=False)
    globals()[f"ex16_4_cut{k}"] = r
    print(f"price > {cut}: {r.params['qsmk']:8.3f} (se {r.std_errors['qsmk']:.3f})")

# %% [markdown]
# ## Program 16.5 — Conditional on baseline covariates

# %%
d["highprice"] = (d.price82 > 1.5).astype(float)
iv5 = sp.iv("wt82_71 ~ sex + race + age + smokeintensity + smokeyrs + C(exercise) + C(active) + wt71"
            " + (qsmk ~ highprice)", data=d, small=False)
print(iv5.summary())
order = ["sex", "race", "age", "smokeintensity", "smokeyrs", "C(exercise)[T.1.0]", "C(exercise)[T.2.0]",
         "C(active)[T.1.0]", "C(active)[T.2.0]", "wt71", "qsmk"]
ex16_5_iv = pick(iv5, order)

# %%
PARITY_NOTES = {
    "ex16_3_logit": "data storage: psi = 2.396 is rounded to a float, as `gen psi = 2.396` does. The coefficient of "
                    "H(psi) is nearly zero there (2.75e-7), and with psi in double precision it changes in the third digit",
}
