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
# # Chapter 4 — Estimating Demand
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `optim(..., fn = f_ols)` (normal ML for OLS) | `sp.regress`, σ̂ = √(SSR/N) | `regress`, `sqrt(e(rss)/e(N))` |
# | `optim(..., fn = f_probit)`, `glm(..., binomial(link = "probit"))` | `sp.probit` | `probit` |
# | `glm(..., binomial(link = "logit"))` | `sp.logit` | `logit` |
# | `optim(..., fn = f_logit)` (multinomial logit with generic coefficients) | `sp.clogit` on long data | `clogit ..., group()` |
#
# The book's own multinomial-probit simulator (`f_biprobit`, 100 normal
# draws inside `optim`) has no StatsPAI or Stata counterpart (Stata's
# `cmmprobit` integrates with GHK draws), so it is not reproduced.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 759–1080](original/LMMwR.R#L759-L1080)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from math import comb, erfc, sqrt
from adm_data import read, sim
from admfit import scalars

rng = np.random.default_rng(40404)

# %% [markdown]
# ## 4.2 Revealed preference
#
# R: valuations `u ~ N(1, 3^2)` for 1,000 people; at price 2 the share who
# buy, and the true probability `1 - pnorm(2, 1, 3)`; then the shares at
# nine random prices — the demand curve the data reveal.

# %%
N = 1000
u = np.sort(sim("ch04_u", pd.DataFrame({"u": rng.normal(1, 3, N)})).u.to_numpy())
p9 = sim("ch04_p", pd.DataFrame({"p": rng.uniform(-10, 10, 9)})).p.to_numpy()
s = np.array([(u - pi > 0).mean() for pi in p9])
sec4_2_share = scalars(est=(u - 2 > 0).mean(), true=0.5 * erfc((2 - 1) / (3 * sqrt(2))), **{f"s{i + 1}": v for i, v in enumerate(s)})
print(sec4_2_share.params)

plt.plot(1 - np.arange(1, N + 1) / N, u, lw=3, label="True")
o = np.argsort(s)
plt.plot(s[o], p9[o], lw=3, ls="--", label="Est")
plt.xlabel("s")
plt.ylabel("p")
plt.legend()
plt.show()

# %% [markdown]
# ## 4.3 Discrete choice — simulation
#
# R: `ystar = 2 - 3*x + u`, `y = ystar > 0`, `N = 100`; the linear
# probability model `lm(y ~ x)`.

# %%
n = 100
dc = sim("ch04_dc", pd.DataFrame({"u": rng.normal(size=n), "x": rng.uniform(size=n)}))
dc["ystar"] = 2 - 3 * dc.x + dc.u
dc["y"] = (dc.ystar > 0).astype(float)
sec4_3_lm1 = sp.regress("y ~ x", data=dc)
print(sec4_3_lm1.params)

# %% [markdown]
# ## 4.4 Maximum likelihood
#
# R: 100 coin tosses with `P(Head) = 0.367`; the binomial coefficients
# `5!/(3!2!)` and `choose(100, 34)*0.5^100`. The likelihood's maximum is
# the sample frequency.
#
# Normal ML for OLS (`f_ols`) gives the OLS coefficients and
# σ̂ = √(SSR/N); probit by ML (`f_probit`) and `glm(..., probit)`.

# %%
head = sim("ch04_coin", pd.DataFrame({"r": rng.uniform(size=n)})).r.to_numpy() < 0.367
sec4_4_binomial = scalars(p_hat=head.mean(), c53=comb(5, 3), p34=comb(100, 34) * 0.5 ** 100)
print(sec4_4_binomial.params)

ml = sp.regress("ystar ~ x", data=dc)
resid = dc.ystar - ml.params["Intercept"] - ml.params["x"] * dc.x
sec4_4_ml_ols = scalars(sig_ml=np.sqrt((resid ** 2).mean()), a=ml.params["Intercept"], b=ml.params["x"])
print(sec4_4_ml_ols.params)

sec4_4_probit = sp.probit("y ~ x", data=dc)
print(sec4_4_probit.summary())

# %% [markdown]
# ## 4.5 McFadden's random utility model — probit and logit
#
# R: two products with characteristics `XA`, `XB` (a constant and two
# uniforms), `beta = (1, -2, 3)`. With normal utility shocks the choice is a
# probit in `XA - XB`; with `log(rweibull(N, 1))` (Gumbel) shocks for each
# product the difference is logistic and the choice is a logit. The
# constant's difference is zero, so R drops it and estimates an intercept.

# %%
M = 5000
mc = sim("ch04_mcf", pd.DataFrame({"xa2": rng.uniform(size=M), "xa3": rng.uniform(size=M),
                                   "xb2": rng.uniform(size=M), "xb3": rng.uniform(size=M),
                                   "ua": rng.normal(size=M),
                                   "wa": np.log(rng.weibull(1, M)), "wb": np.log(rng.weibull(1, M))}))
mc["d2"], mc["d3"] = mc.xa2 - mc.xb2, mc.xa3 - mc.xb3
v = -2 * mc.d2 + 3 * mc.d3
mc["y1"] = (v + mc.ua > 0).astype(float)
mc["y2"] = (v + mc.wa - mc.wb > 0).astype(float)
sec4_5_glm1 = sp.probit("y1 ~ d2 + d3", data=mc)
sec4_5_glm2 = sp.logit("y2 ~ d2 + d3", data=mc)
print(pd.DataFrame({"probit": sec4_5_glm1.params, "logit": sec4_5_glm2.params}))

# %% [markdown]
# ## 4.6 Multinomial choice — simulation
#
# R: two inside goods and an outside good with utility 0;
# `U_j = -1 - 3*x1_j + 4*x2_j + u_j` with `corr(u_1, u_2) = 0.1`. The
# book's `f_logit` is a multinomial logit with *generic* coefficients (one
# intercept and one slope per characteristic, shared by both goods): a
# conditional logit, `sp.clogit` on one row per person and alternative.

# %%
mn = sim("ch04_mnl", pd.DataFrame(np.column_stack([
    rng.multivariate_normal([0, 0], [[1, .1], [.1, 1]], size=N),
    rng.uniform(size=(N, 4))]), columns=["u1", "u2", "x11", "x12", "x21", "x22"]))
U1 = -1 - 3 * mn.x11 + 4 * mn.x21 + mn.u1
U2 = -1 - 3 * mn.x12 + 4 * mn.x22 + mn.u2
c1 = (U1 > 0) & (U1 > U2)
c2 = (U2 > 0) & (U2 > U1)


def long_choice(ch1, ch2, alt1, alt2):
    """One row per person and alternative: outside good (all zeros), 1, 2."""
    n = len(ch1)
    out = []
    for j, (chosen, cols) in enumerate(((~(ch1 | ch2), None), (ch1, alt1), (ch2, alt2))):
        df = pd.DataFrame({"id": np.arange(n), "alt": j, "chosen": chosen.to_numpy().astype(float)})
        for k, c in (cols or {}).items():
            df[k] = np.asarray(c, float)
        out.append(df)
    return pd.concat(out).fillna(0.0).sort_values(["id", "alt"]).reset_index(drop=True)


lm_long = long_choice(c1, c2, {"cons": np.ones(N), "x1": mn.x11, "x2": mn.x21},
                      {"cons": np.ones(N), "x1": mn.x12, "x2": mn.x22})
sec4_6_mlogit = sp.clogit("chosen ~ cons + x1 + x2", data=lm_long, group="id")
print(sec4_6_mlogit.params)

# %% [markdown]
# ## 4.7 Demand for rail — National Household Travel Survey 2017
#
# R: households in large metro areas (`MSACAT` 1 or 2) with workers; the
# mode is `car`, `bus` or `train` (a later match overwrites an earlier one);
# home ownership, household size, income, urban, and population density;
# `rail` is whether the metro area has rail.

# %%
x = read("hhpub.csv")
choice = pd.Series(np.nan, index=x.index, dtype=object)
for v, lab in (("CAR", "car"), ("BUS", "bus"), ("TRAIN", "train")):
    choice[x[v] == 1] = lab
x["choice"] = choice
x["car1"] = (x.choice == "car").astype(float).where(x.choice.notna())
x["train1"] = (x.choice == "train").astype(float).where(x.choice.notna())
x["home"] = np.select([x.HOMEOWN == 1, x.HOMEOWN > 1], [1.0, 0.0], np.nan)
x["income"] = x.HHFAMINC.where(x.HHFAMINC > 0)
x["density"] = x.HTPPOPDN.where(x.HTPPOPDN != -9) / 1000
x["urban1"] = (x.URBAN == 1).astype(float)
y = x[(x.WRKCOUNT > 0) & x.MSACAT.isin([1, 2])].copy()
y["rail"] = (y.RAIL == 1).astype(float)
y = y.dropna(subset=["car1", "train1", "home", "HHSIZE", "income", "urban1", "density", "MSACAT", "rail"])

vars_ = ["car1", "train1", "home", "HHSIZE", "income", "urban1", "density"]
summ_tab = pd.DataFrame({"Rail": y[y.rail == 1][vars_].mean(), "No Rail": y[y.rail == 0][vars_].mean()})
print(summ_tab)
sec4_7_summary_rail = scalars(**summ_tab["Rail"], n=(y.rail == 1).sum())
sec4_7_summary_norail = scalars(**summ_tab["No Rail"], n=(y.rail == 0).sum())

# %% [markdown]
# ### Demand for cars
#
# R: logits of car commuting in metro areas without and with rail.

# %%
f = "car1 ~ home + HHSIZE + income + urban1 + density"
y_nr, y_r = y[y.rail == 0], y[y.rail == 1]
sec4_7_glm_nr = sp.logit(f, data=y_nr)
sec4_7_glm_r = sp.logit(f, data=y_r)
print(pd.DataFrame({"No Rail": sec4_7_glm_nr.params, "Rail": sec4_7_glm_r.params}))

# %% [markdown]
# ### Estimating and predicting demand for rail
#
# R: the multinomial logit on the rail cities, car characteristics
# `(1, home, HHSIZE, income, urban1, 0)` and train characteristics
# `(1, 0, 0, 0, 0, density)`, bus as the outside good. Its coefficients
# then predict the train share in the cities without rail.

# %%
rl = long_choice(y_r.choice == "car", y_r.choice == "train",
                 {"cons": np.ones(len(y_r)), "home": y_r.home, "HHSIZE": y_r.HHSIZE,
                  "income": y_r.income, "urban1": y_r.urban1},
                 {"cons": np.ones(len(y_r)), "density": y_r.density})
sec4_7_mlogit = sp.clogit("chosen ~ cons + home + HHSIZE + income + urban1 + density", data=rl, group="id")
print(sec4_7_mlogit.summary())

b = sec4_7_mlogit.params
v_car = b.cons + b.home * y_nr.home + b.HHSIZE * y_nr.HHSIZE + b.income * y_nr.income + b.urban1 * y_nr.urban1
v_train = b.cons + b.density * y_nr.density
p_train = np.exp(v_train) / (1 + np.exp(v_car) + np.exp(v_train))
sec4_7_predict = scalars(p_train=p_train.mean())
print(sec4_7_predict.params)
