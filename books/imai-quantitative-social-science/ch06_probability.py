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
# # Chapter 6 — Probability
#
# Imai, *Quantitative Social Science* (2017), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is `PROBABILITY/probability.R`; Stata reference:
# [`stata/ch06.do`](stata/ch06.do).
#
# The birthday problem, joint and conditional probabilities among Florida
# voters, the Monty Hall problem, predicting a voter's race from surname and
# residence (Bayes' rule), the common distributions, a simulation of the 2008
# electoral college, and the law of large numbers and the central limit
# theorem.
#
# **Simulations.** R draws with `sample()`, `runif()` and `rbinom()`; Stata
# and NumPy cannot draw the same numbers. Every simulation therefore draws
# once here (NumPy, fixed seed), writes the draws to `<cache>/sim/`, and the
# do-file reads the same draws, so both programs work on identical numbers.
# The simulated results are therefore those of these draws, not the book's
# printed ones (for example 0.52 or so for the birthday simulation).
# Binomial draws are sums of Bernoulli draws (`rbinom` below) rather than
# NumPy's `binomial()`, whose sampler uses the platform's floating-point
# functions and so draws other numbers on Linux than on macOS: the draws,
# and the parity check in CI, are then the same everywhere.
#
# Original code for this chapter: [`PROBABILITY/`](original/PROBABILITY/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import special, stats
from qss_data import qss, sim_path
from qssfit import props, rsumm, scalars, series

rng = np.random.default_rng(20170601)


def rbinom(n, p, size):
    """Binomial(n, p) draws as sums of n Bernoulli(p) draws from uniforms,
    the same on every platform; p may be a vector over the last axis of size."""
    size = (size,) if np.isscalar(size) else tuple(size)
    p = np.broadcast_to(np.asarray(p, float), size)
    out = np.empty(size, dtype=np.int64)
    for i in np.ndindex(size[:-1]):  # one row at a time, to keep the memory small
        out[i] = (rng.random((size[-1], n)) < p[i][:, None]).sum(axis=1)
    return out

# %% [markdown]
# ## 6.1.2–6.1.5 The birthday problem, combinations
#
# R: `birthday(k)`, the probability that at least two of *k* people share a
# birthday, computed on the log scale with `lfactorial()` (Stata
# `lnfactorial()`), for *k* = 2 to 50; 1,000 simulated groups of 23; and
# `choose(84, 6)`.

# %%
def birthday(k):
    logdenom = k * np.log(365) + special.gammaln(365 - k + 1)
    lognumer = special.gammaln(366)
    return 1 - np.exp(lognumer - logdenom)


k = np.arange(2, 51)
bday = birthday(k)
sec6_1_birthday = series(bday, "k")
print(pd.Series(bday, index=k).loc[20:25])

days = rng.integers(1, 366, size=(1000, 23))
np.savetxt(sim_path("ch06_birthday.csv"), days, fmt="%d", delimiter=",")
event = sum(len(np.unique(d)) < 23 for d in days)
sec6_1_birthday_sim = scalars(answer=event / 1000)
sec6_1_choose = scalars(choose=special.comb(84, 6, exact=True))
print(sec6_1_birthday_sim.params, sec6_1_choose.params, sep="\n")

# %% [markdown]
# ## 6.2.1–6.2.2 Conditional probability and independence
#
# R: `na.omit(FLVoters)`, the marginal distribution of race and of gender,
# race among women, the joint distribution of race and gender, age groups,
# the three-way joint distribution of race, age group and gender (here as
# one table of the combined categories, sorted), and the conditional
# probabilities P(black | above 60 and female) two ways.

# %%
fl = qss("PROBABILITY", "FLVoters.csv")
n_before = len(fl)
fl = fl.dropna()
sec6_2_dim = scalars(before=n_before, after=len(fl))
sec6_2_margin_race = props(fl, "race")
sec6_2_margin_gender = props(fl, "gender")
sec6_2_race_female = props(fl[fl.gender == "f"], "race")
sec6_2_joint = props(fl, "race", "gender")
print(sp.tab(fl, "race", "gender", normalize="all", test=False))
fl["age_group"] = np.select([fl.age <= 20, fl.age <= 40, fl.age <= 60], [1, 2, 3], 4).astype(float)
fl["cell"] = fl.race + "|" + fl.age_group.astype(int).astype(str) + "|" + fl.gender
sec6_2_joint3 = props(fl, "cell")
sec6_2_margin_age = props(fl, "age_group")
sec6_2_joint2 = props(fl, "age_group", "gender")
p_b4f = ((fl.race == "black") & (fl.age_group == 4) & (fl.gender == "f")).mean()
p_4 = (fl.age_group == 4).mean()
p_4f = ((fl.age_group == 4) & (fl.gender == "f")).mean()
sec6_2_cond = scalars(given_age=p_b4f / p_4, given_age_female=p_b4f / p_4f, p_4f=p_4f)
print(sec6_2_cond.params)

# %% [markdown]
# ## 6.2.3 The Monty Hall problem
#
# R: 1,000 games; the contestant's first door and, when that door hides the
# car, which of the two goats Monty opens, are drawn here and shared.

# %%
first = rng.integers(1, 4, size=1000)
coin = rng.integers(1, 3, size=1000)
pd.DataFrame({"first": first, "coin": coin}).to_csv(sim_path("ch06_monty.csv"), index=False)
doors = np.array(["goat", "goat", "car"])
noswitch, switch = [], []
for f, c in zip(first, coin):
    noswitch.append(doors[f - 1])
    remain = np.delete(doors, f - 1)
    monty = c - 1 if doors[f - 1] == "car" else int(np.flatnonzero(remain == "goat")[0])
    switch.append(np.delete(remain, monty)[0])
sec6_2_monty = scalars(noswitch=np.mean(np.array(noswitch) == "car"), switch=np.mean(np.array(switch) == "car"))
print(sec6_2_monty.params)

# %% [markdown]
# ## 6.2.4 Predicting race using surname and residence location
#
# R: keep the voters whose surname is in the Census surname list; for each
# race, the share whose surname's most common race is theirs, and the false
# discovery rates. Then Bayes' rule with the racial composition of the
# voting district: the statewide racial shares (`weighted.mean` by
# population; `sp.sumstats(weights=)`, Stata `summarize [aw=]`), the
# posterior probabilities, and the same accuracy and false discovery rates.

# %%
cnames = qss("PROBABILITY", "names.csv")
fl = fl[fl.surname.isin(cnames.surname)]
sec6_2_surname_n = scalars(n=len(fl))
pct = ["pctwhite", "pctblack", "pctapi", "pcthispanic", "pctothers"]
m = fl.merge(cnames, on="surname", how="left")
top = m[pct].max(axis=1)
races = [("white", "pctwhite"), ("black", "pctblack"), ("hispanic", "pcthispanic"), ("asian", "pctapi")]
sec6_2_surname_acc = scalars(**{r: (top[m.race == r] == m.loc[m.race == r, v]).mean() for r, v in races})
sec6_2_surname_fdr = scalars(**{r: 1 - (m.race[top == m[v]] == r).mean() for r, v in races})
print(sec6_2_surname_acc.params, sec6_2_surname_fdr.params, sep="\n")

census = qss("PROBABILITY", "FLCensusVTD.csv")
groups = ["white", "black", "api", "hispanic", "others"]
race_prop = sp.sumstats(census, vars=groups, stats=["mean"], weights="total.pop", output="numeric")["Mean"]
sec6_2_race_prop = scalars(**race_prop.astype(float))
print(race_prop)
total = cnames["count"].sum()
for g, v in zip(groups, ["pctwhite", "pctblack", "pctapi", "pcthispanic", "pctothers"]):
    cnames[f"name_{g}"] = cnames[v] / 100 * (cnames["count"] / total) / race_prop[g]
fv = fl.merge(census, on=["county", "VTD"]).merge(cnames[["surname"] + [f"name_{g}" for g in groups]],
                                                 on="surname", how="left")
fv["residence"] = (fv.name_white * fv.white + fv.name_black * fv.black + fv.name_hispanic * fv.hispanic
                   + fv.name_api * fv.api + fv.name_others * fv.others)
for g in ["white", "black", "hispanic", "api"]:
    fv[f"pre_{g}"] = fv[f"name_{g}"] * fv[g] / fv.residence
fv["pre_others"] = 1 - fv.pre_white - fv.pre_black - fv.pre_hispanic - fv.pre_api
pre = ["pre_white", "pre_black", "pre_hispanic", "pre_api", "pre_others"]
top = fv[pre].max(axis=1)
races = [("white", "pre_white"), ("black", "pre_black"), ("hispanic", "pre_hispanic"), ("asian", "pre_api")]
sec6_2_bayes_n = scalars(n=len(fv))
sec6_2_bayes_acc = scalars(**{r: (top[fv.race == r] == fv.loc[fv.race == r, v]).mean() for r, v in races})
sec6_2_bayes_fdr = scalars(**{r: 1 - (fv.race[top == fv[v]] == r).mean() for r, v in races})
sec6_2_white_pctblack = scalars(pctblack=cnames.loc[cnames.surname == "WHITE", "pctblack"].iloc[0])
sec6_2_white_preblack = rsumm(fv[fv.surname == "WHITE"], ["pre_black"])
print(sec6_2_bayes_acc.params, sec6_2_bayes_fdr.params, sep="\n")

# %% [markdown]
# ## 6.3.1–6.3.5 Distributions
#
# R: `dunif`, `punif`, `dbinom`, `pbinom`, `pnorm` (SciPy; Stata's
# `binomialp()`, `binomial()`, `normal()`); 1,000 Bernoulli draws made from
# uniform draws, their mean and variance against p(1 − p).

# %%
voters = np.array([1000, 10000, 100000])
sec6_3_dist = scalars(dunif=stats.uniform.pdf(0.5), punif=stats.uniform.cdf(1, loc=-2, scale=4),
                      dbinom=stats.binom.pmf(2, 3, 0.5), pbinom=stats.binom.cdf(1, 3, 0.5),
                      **{f"tie{v}": stats.binom.pmf(v // 2, v, 0.5) for v in voters},
                      within1=stats.norm.cdf(1) - stats.norm.cdf(-1), within2=stats.norm.cdf(2) - stats.norm.cdf(-2),
                      within1_ms=stats.norm.cdf(7, 5, 2) - stats.norm.cdf(3, 5, 2),
                      within2_ms=stats.norm.cdf(9, 5, 2) - stats.norm.cdf(1, 5, 2))
print(sec6_3_dist.params)
x = rng.random(1000)
np.savetxt(sim_path("ch06_bernoulli.csv"), x, fmt="%.17g")
bern = pd.DataFrame({"y": (x <= 0.5).astype(float)})
s = sp.sumstats(bern, vars=["y"], stats=["mean", "variance"], output="numeric").loc["y"]
sec6_3_bernoulli = scalars(mean=s["Mean"], var=s["Variance"], theory=0.5 * 0.5)
print(sec6_3_bernoulli.params)

# %% [markdown]
# ## 6.3.6–6.3.7 Predicting election outcomes
#
# R: 10,000 simulated elections, each drawing 1,000 votes in every state
# with Obama's 2008 share; Obama's electoral votes (summary, mean,
# variance, standard deviation) against their expectation
# Σ EV × P(X > 500) and variance Σ P(1 − P) EV².

# %%
pres08 = qss("PROBABILITY", "pres08.csv")
p = (pres08.Obama / (pres08.Obama + pres08.McCain)).to_numpy()
draws = rbinom(1000, p, size=(10000, len(p)))
np.savetxt(sim_path("ch06_ev.csv"), draws, fmt="%d", delimiter=",")
ev = pd.DataFrame({"ev": (draws > 500).astype(float) @ pres08.EV.to_numpy(float)})
sec6_3_ev_sim = rsumm(ev, ["ev"])
sec6_3_ev_var = scalars(var=sp.sumstats(ev, vars=["ev"], stats=["variance"], output="numeric").iloc[0, 0])
pb = stats.binom.sf(500, 1000, p)
V = np.sum(pb * (1 - pb) * pres08.EV ** 2)
sec6_3_ev_theory = scalars(mean=np.sum(pres08.EV * pb), var=V, sd=np.sqrt(V))
print(sec6_3_ev_sim.params, sec6_3_ev_theory.params, sep="\n")
fig, ax = plt.subplots(figsize=(5, 3.5))
ax.hist(ev.ev, bins=30, density=True)
ax.axvline(364, color="red")
ax.set_xlabel("Obama's electoral college votes")
plt.show()

# %% [markdown]
# ## 6.4.1 The law of large numbers
#
# R: the running mean of 1,000 Binomial(10, 0.2) draws and of 1,000
# Uniform(0, 1) draws (compared at every tenth sample size).

# %%
xb = rbinom(10, 0.2, size=1000)
xu = rng.random(1000)
pd.DataFrame({"xb": xb, "xu": xu}).to_csv(sim_path("ch06_lln.csv"), index=False, float_format="%.17g")
mean_b = np.cumsum(xb) / np.arange(1, 1001)
mean_u = np.cumsum(xu) / np.arange(1, 1001)
sec6_4_lln_binom = series(mean_b[9::10], "n")
sec6_4_lln_unif = series(mean_u[9::10], "n")
fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
ax[0].plot(mean_b)
ax[0].axhline(2, ls="--")
ax[1].plot(mean_u)
ax[1].axhline(0.5, ls="--")
plt.show()

# %% [markdown]
# ## 6.4.2 The central limit theorem
#
# R: 1,000 samples of 1,000 draws from each distribution, the z-score of
# each sample mean; compared: all z-scores, their mean and standard
# deviation, and the share beyond ±1.96.

# %%
cb = rbinom(10, 0.2, size=(1000, 1000))
cu = rng.random((1000, 1000))
np.savetxt(sim_path("ch06_clt_binom.csv"), cb, fmt="%d", delimiter=",")
np.savetxt(sim_path("ch06_clt_unif.csv"), cu, fmt="%.17g", delimiter=",")
z = pd.DataFrame({"zb": (cb.mean(axis=1) - 2) / np.sqrt(1.6 / 1000),
                  "zu": (cu.mean(axis=1) - 0.5) / np.sqrt(1 / (12 * 1000))})
sec6_4_clt_binom = series(z.zb, "s")
sec6_4_clt_unif = series(z.zu, "s")
zs = sp.sumstats(z, vars=["zb", "zu"], stats=["mean", "sd"], output="numeric")
sec6_4_clt = scalars(mean_b=zs.loc["zb", "Mean"], sd_b=zs.loc["zb", "Std. Dev."], out_b=(z.zb.abs() > 1.96).mean(),
                     mean_u=zs.loc["zu", "Mean"], sd_u=zs.loc["zu", "Std. Dev."], out_u=(z.zu.abs() > 1.96).mean())
print(zs)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
grid = np.linspace(-3, 3, 601)
for a, col, t in ((ax[0], "zb", "Binomial(10, 0.2)"), (ax[1], "zu", "Uniform(0, 1)")):
    a.hist(z[col], bins=40, density=True)
    a.plot(grid, stats.norm.pdf(grid))
    a.set_title(t)
plt.show()
