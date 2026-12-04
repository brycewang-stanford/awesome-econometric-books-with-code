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
# # Chapter 8 — Estimating Auction Models
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# The auction estimators are the book's own (Guerre–Perrigne–Vuong for
# sealed bids, Athey–Haile order statistics for English auctions); they are
# written in NumPy here and in Mata in the do-file. StatsPAI does the
# normalising regression.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(log_amount ~ as.factor(Salvage) + ... + as.factor(District))` | `sp.regress("log_amount ~ C(Salvage) + ... + C(District)")` | `regress log_amount i.salvage ... i.district` |
# | `sealed_2bid`, `sealed_Nbid` | NumPy | Mata |
# | `english_2bid`, `english_Nbid` | NumPy | Mata |
#
# Each estimator's output is compared through its summary: R's
# `summary()` (min, quartiles, mean, max) for the sealed-bid values, and
# the estimated distribution at a few grid points for the English auctions.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1827–1992](original/LMMwR.R#L1827-L1992)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import Fit, q7, scalars

rng = np.random.default_rng(80808)


def sealed_Nbid(bids, N=2, eps=0.5):
    """Values from bids: b + G(b)/g(b) with G = H^(N-1) (the book's
    `sealed_Nbid`; N = 2 is `sealed_2bid`)."""
    bids = np.asarray(bids, float)
    H = np.array([(bids < b).mean() for b in bids])
    h = np.array([((bids < b + eps).mean() - (bids < b - eps).mean()) / (2 * eps) for b in bids])
    return bids + H ** (N - 1) / ((N - 1) * h * H ** (N - 2))


def english_Nbid(price, N=2, K=100, eps=1e-8):
    """The value distribution from second-highest bids (the book's
    `english_Nbid`; N = 2 is `english_2bid`)."""
    price = np.asarray(price, float)
    lo, hi = price.min(), price.max()
    step = (hi - lo) / K
    Fv = np.empty((K, 2))
    mn = lo - eps
    mx = mn + step
    Fv[0, 0] = (mn + mx) / 2
    gp = ((price > mn) & (price < mx)).mean()
    Fv[0, 1] = (gp / N) ** (1 / (N - 1))
    for k in range(1, K):
        mn = mx - eps
        mx = mn + step
        Fv[k, 0] = (mn + mx) / 2
        gp = ((price > mn) & (price < mx)).mean()
        Fv[k, 1] = gp / (N * (N - 1) * Fv[k - 1, 1] ** (N - 2) * (1 - Fv[k - 1, 1])) + Fv[k - 1, 1]
    return Fv


def summary_row(v):
    """R's summary(): NaN values (0/0 at the lowest bid when N > 2) are left out."""
    v = np.asarray(v, float)
    v = v[~np.isnan(v)]
    return dict(min=v.min(), q1=q7(v, .25), med=q7(v, .5), mean=v.mean(), q3=q7(v, .75), max=v.max())


def fv_points(Fv):
    """The estimated distribution at grid points 10, 25, 50, 75 and 100."""
    return {f"F{k}": Fv[k - 1, 1] for k in (10, 25, 50, 75, 100)} | {"x50": Fv[49, 0]}


# %% [markdown]
# ## 8.2 Sealed-bid auctions — simulation
#
# R: 1,000 first-price auctions with `round(runif(1, 2, 10))` bidders whose
# values are uniform; the equilibrium bid is `(N - 1)v/N`. The estimator
# recovers the values from the bids of the two-bidder auctions.

# %%
M = 1000
s = sim("ch08_sealed", pd.DataFrame(np.column_stack([np.rint(rng.uniform(2, 10, M)), rng.uniform(size=(M, 10))]),
                                    columns=["n"] + [f"v{j}" for j in range(1, 11)]))
two = s[s.n == 2]
v2 = two[["v1", "v2"]].to_numpy()
bids = ((2 - 1) * v2 / 2).T.ravel()  # R's as.vector: all first bids, then all second bids
values = sealed_Nbid(bids)
sec8_2_sealed = scalars(n=len(bids), **summary_row(values))
print(sec8_2_sealed.params)

plt.scatter(v2.T.ravel(), values, s=8)
plt.xlabel("true value")
plt.ylabel("estimated value")
plt.show()

# %% [markdown]
# ## 8.3 English auctions — simulation
#
# R: 10,000 auctions with 2–10 bidders and standard normal values; the
# price is the second-highest value. The estimator recovers the value
# distribution from the two-bidder prices.

# %%
M2 = 10000
e = sim("ch08_english", pd.DataFrame(np.column_stack([np.rint(rng.uniform(2, 10, M2)), rng.normal(size=(M2, 10))]),
                                     columns=["n"] + [f"v{j}" for j in range(1, 11)]))
vals = e[[f"v{j}" for j in range(1, 11)]].to_numpy()
nb = e.n.to_numpy().astype(int)
price_all = np.array([np.sort(vals[i, :nb[i]])[-2] for i in range(M2)])
price = price_all[nb == 2]
Fv = english_Nbid(price)
sec8_3_english = scalars(n=len(price), **fv_points(Fv))
print(sec8_3_english.params)

plt.plot(Fv[:, 0], Fv[:, 1], lw=3, label="estimate")
g = np.sort(vals[nb == 2, :2].ravel())
plt.step(g, np.arange(1, len(g) + 1) / len(g), label="true values")
plt.legend()
plt.show()

# %% [markdown]
# ## 8.4 Are loggers rational? US Forest Service timber auctions
#
# R: the log winning amount on salvage, acreage, sale size, log appraised
# value, haul distance, road construction and species, region, forest and
# district dummies; the residual is the normalised bid. We compare the
# coefficients of the non-dummy regressors.

# %%
x = read("auctions.csv")
x = x.rename(columns={"Sale.Size": "sale_size", "Road.Construction": "road", "Method.of.Sale": "method"})
lm1 = sp.regress("log_amount ~ C(Salvage) + Acres + sale_size + log_value + Haul + road + C(Species)"
                 " + C(Region) + C(Forest) + C(District)", data=x)
keep = ["C(Salvage)[T.Y]", "Acres", "sale_size", "log_value", "Haul", "road"]
sec8_4_lm1 = Fit(lm1.params[keep], lm1.std_errors[keep], int(lm1.data_info["nobs"]))
print(sec8_4_lm1.params)
xx = x.dropna(subset=["log_value"]).copy()
X = pd.get_dummies(xx[["Salvage", "Species", "Region", "Forest", "District"]].astype(str), drop_first=True)
X = np.column_stack([np.ones(len(xx)), X.to_numpy(float), xx[["Acres", "sale_size", "log_value", "Haul", "road"]]])
beta = np.linalg.lstsq(X, xx.log_amount.to_numpy(), rcond=None)[0]
xx["norm_bid"] = xx.log_amount - X @ beta
x["norm_bid"] = xx.norm_bid

# %% [markdown]
# ### Sealed-bid and English auctions with two bidders

# %%
y = x[(x.num_bidders == 2) & (x.method == "S")]
values = sealed_Nbid(y.norm_bid.to_numpy())
sec8_4_bids = scalars(**summary_row(y.norm_bid))
sec8_4_values = scalars(**summary_row(values))
print(pd.DataFrame({"bids": sec8_4_bids.params, "values": sec8_4_values.params}))

y = x[(x.num_bidders == 2) & (x.method == "A")]
Fv = english_Nbid(y[y.Rank == 2].norm_bid)
sec8_4_english = scalars(n=(y.Rank == 2).sum(), **fv_points(Fv))
print(sec8_4_english.params)

# %% [markdown]
# ## 8.5 Are loggers colluding? Large auctions
#
# R: English auctions with more than five bidders, the value distribution
# assuming 6, 3 or 2 bidders; sealed-bid auctions with more than five
# bidders, `sealed_Nbid(N = 6, eps = 3)`.

# %%
y2 = x[(x.num_bidders > 5) & (x.method == "A")]
price2 = y2[y2.Rank == 2].norm_bid.to_numpy()
sec8_5_english6 = scalars(**fv_points(english_Nbid(price2, N=6)))
sec8_5_english3 = scalars(**fv_points(english_Nbid(price2, N=3)))
sec8_5_english2 = scalars(**fv_points(english_Nbid(price2)))
print(pd.DataFrame({"N=6": sec8_5_english6.params, "N=3": sec8_5_english3.params, "N=2": sec8_5_english2.params}))

y_6 = x[(x.num_bidders > 5) & (x.method == "S")]
values_6 = sealed_Nbid(y_6.norm_bid.to_numpy(), N=6, eps=3)
sec8_5_sealed6 = scalars(n=len(y_6), nan=np.isnan(values_6).sum(), **summary_row(values_6))
print(sec8_5_sealed6.params)
