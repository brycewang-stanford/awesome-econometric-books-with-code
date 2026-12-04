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
# # Chapter 16 — Qualitative and Limited Dependent Variable Models
#
# Colonescu, *Principles of Econometrics with R*, Chapter 16, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `glm(family=binomial(link="probit"))` | `sp.probit` | `probit` |
# | `glm(family=binomial(link="logit"))` | `sp.logit` | `logit` |
# | `car::linearHypothesis(logit, ...)` | `sp.test` | `test` |
# | `nnet::multinom` | `sp.mlogit(base=0)` | `mlogit, baseoutcome(1)` |
# | `MCMCpack::MCMCmnl` (conditional logit) | `sp.clogit` (ML) | `clogit` |
# | `MCMCpack::MCMCoprobit` | `sp.oprobit` (ML) | `oprobit` |
# | `glm(family="poisson")` | `sp.poisson` | `poisson` |
# | `AER::dispersiontest` | by hand from the fit | by hand |
# | `AER::tobit` | `sp.tobit` | `tobit, ll(0)` |
# | `sampleSelection::selection(method="ml")` | `sp.heckman(method="ml")` | `heckman` |
#
# **Standard errors of the probit.** R's `glm` reports standard errors from
# the expected information; StatsPAI and Stata use the observed information
# (the two coincide for the logit), so the probit standard errors differ
# from the book's in the third digit (0.3992 against 0.4007 for the
# intercept of the transport model).
#
# **Bayesian models.** The book fits the conditional logit and the ordered
# probit by MCMC (`MCMCpack`), whose draws are random. They are estimated
# here by maximum likelihood, the estimator their posterior means
# approximate with flat priors.
#
# Original code for this chapter:
# [`ch16_qualitative-and-ldv-models.R`](original/ch16_qualitative-and-ldv-models.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import Fit, mg, nl, r_quantile, scalars


def cons(params):
    """The constant, whatever StatsPAI calls it (``Intercept`` from 1.48, ``_cons`` / ``const`` before)."""
    return next(params[k] for k in ("Intercept", "_cons", "const") if k in params.index)

# %% [markdown]
# ## 16.3 The transportation example
#
# Probit of `auto` (1 if the commuter drives) on `dtime`, the bus time minus
# the car time; the marginal effect of `dtime` at `dtime = 2`, the
# predicted probability at `dtime = 3` and the average marginal effect.

# %%
transport = read_data("transport")
sec16_3_probit = sp.probit("auto ~ dtime", data=transport)
sec16_3_dpdx2 = mg(sp.margins(sec16_3_probit, data=transport, variables=["dtime"], at={"dtime": 2}))
sec16_3_p3 = mg(sp.margins_at(sec16_3_probit, data=transport, at={"dtime": [3]}))
sec16_3_ame = mg(sp.margins(sec16_3_probit, data=transport, variables=["dtime"]))
print(sec16_3_probit.summary())
print(sec16_3_dpdx2.params, sec16_3_p3.params, sec16_3_ame.params)

# %% [markdown]
# The book's `AME` multiplies both coefficients by the mean density
# `mean(dnorm(xb))`; the entry for `dtime` is the average marginal effect
# above, the one for the intercept has no meaning as a marginal effect.

# %%
xb = sec16_3_probit.params["Intercept"] + sec16_3_probit.params["dtime"] * transport.dtime
print(stats.norm.pdf(xb).mean() * sec16_3_probit.params)

# %% [markdown]
# ## 16.4 The logit model for binary choice
#
# The choice of Coke over Pepsi (`coke`) on the price ratio and the two
# display indicators: logit, linear probability model and probit.

# %%
coke = read_data("coke")
CK = "coke ~ pratio + disp_coke + disp_pepsi"
sec16_4_logit = sp.logit(CK, data=coke)
sec16_4_lpm = sp.regress(CK, data=coke)
sec16_4_probit = sp.probit(CK, data=coke)
print(pd.DataFrame({"LPM": sec16_4_lpm.params, "probit": sec16_4_probit.params,
                    "logit": sec16_4_logit.params}))

# %% [markdown]
# The prediction table `table(true=coke, predicted=round(fitted(logit)))`
# is `estat classification` at the threshold 0.5.

# %%
ct = sp.estat(sec16_4_logit, "classification", print_results=False)
sec16_4_table = scalars(true0_pred0=ct["tn"], true0_pred1=ct["fp"],
                        true1_pred0=ct["fn"], true1_pred1=ct["tp"])
print(ct["table"])

# %% [markdown]
# Wald tests: `disp_coke + disp_pepsi = 0` and the two display
# coefficients jointly zero (χ² statistics, as `linearHypothesis` reports
# them after a `glm`).

# %%
sec16_4_wald1 = sp.test(sec16_4_logit, "disp_coke + disp_pepsi = 0")
sec16_4_wald2 = sp.test(sec16_4_logit, ["disp_coke = 0", "disp_pepsi = 0"])
print(sec16_4_wald1["statistic"], sec16_4_wald2["statistic"])

# %% [markdown]
# ## 16.5 Multinomial logit
#
# Post-secondary education choice (`psechoice`: 1 none, 2 two-year college,
# 3 four-year college) on `grades`, with the first choice as base.
# `sp.mlogit`'s `base=` is the position of the base outcome among the sorted
# outcomes, so `base=0` is outcome 1 (Stata's `baseoutcome(1)`).

# %%
nels = read_data("nels_small")
ml = sp.mlogit("psechoice ~ grades", data=nels, base=0)
order = ["[2.0]grades", "[2.0]_cons", "[3.0]grades", "[3.0]_cons"]
names = ["o2_grades", "o2_cons", "o3_grades", "o3_cons"]
sec16_5_mlogit = Fit(pd.Series(ml.params[order].to_numpy(), index=names),
                     pd.Series(ml.std_errors[order].to_numpy(), index=names))
print(ml.summary())

# %% [markdown]
# Predicted probabilities of the three choices at the median of `grades`
# and at its 5th percentile (R's `quantile`, type 7).

# %%
g_mlogit = [float(np.median(nels.grades)), r_quantile(nels.grades, 0.05)]


def probs_at(model, grades, k):
    return mg(sp.margins_at(model, data=nels, at={"grades": grades}, predict="pr", category=k))


sec16_5_pr1, sec16_5_pr2, sec16_5_pr3 = (probs_at(ml, g_mlogit, k) for k in (1, 2, 3))
print(pd.DataFrame({k: f.params.to_numpy() for k, f in
                    zip((1, 2, 3), (sec16_5_pr1, sec16_5_pr2, sec16_5_pr3))}, index=g_mlogit))

# %% [markdown]
# ## 16.6 The conditional logit model
#
# Choice among Pepsi (alternative 1), 7-Up (2) and Coke (3) with the price
# and alternative-specific constants for Pepsi and 7-Up, Coke being the
# base; the choice probabilities at prices 1.00, 1.25 and 1.10.

# %%
cola = read_data("cola")
cola["alt"] = cola.groupby("id").cumcount() + 1
cola["d1"] = (cola.alt == 1).astype(float)
cola["d2"] = (cola.alt == 2).astype(float)
sec16_6_clogit = sp.clogit("choice ~ price + d1 + d2", data=cola, group="id")
den = "(exp(_b[d1] + _b[price]*1) + exp(_b[d2] + _b[price]*1.25) + exp(_b[price]*1.10))"
sec16_6_probs = nl(sp.nlcom(sec16_6_clogit, f"exp(_b[d1] + _b[price]*1)/{den}"),
                   sp.nlcom(sec16_6_clogit, f"exp(_b[d2] + _b[price]*1.25)/{den}"),
                   sp.nlcom(sec16_6_clogit, f"exp(_b[price]*1.10)/{den}"))
print(sec16_6_clogit.summary())
print(sec16_6_probs.params)

# %% [markdown]
# ## 16.7 Ordered choice models
#
# Ordered probit of `psechoice` on `grades`. The book's MCMC
# parametrisation (an intercept and one free cut-off) maps to the ML cut
# points as `mu1 = cut1`, `mu2 = cut2`, `b = grades`. The probabilities and
# marginal effects are at the mean of `grades` and at its 5th percentile.
# The book's marginal effects use `pnorm` where the derivative is the
# density `dnorm`; the density is used here.

# %%
sec16_7_oprobit = sp.oprobit("psechoice ~ grades", data=nels)
g_op = [float(nels.grades.mean()), r_quantile(nels.grades, 0.05)]
print(sec16_7_oprobit.summary())


def effects_at(model, grades, k):
    return mg(pd.concat([sp.margins(model, data=nels, variables=["grades"], at={"grades": x},
                                    predict="pr", category=k) for x in grades]))


sec16_7_pr1, sec16_7_pr2, sec16_7_pr3 = (probs_at(sec16_7_oprobit, g_op, k) for k in (1, 2, 3))
sec16_7_me1, sec16_7_me2, sec16_7_me3 = (effects_at(sec16_7_oprobit, g_op, k) for k in (1, 2, 3))
print(pd.DataFrame({"P1": sec16_7_pr1.params.to_numpy(), "P2": sec16_7_pr2.params.to_numpy(),
                    "P3": sec16_7_pr3.params.to_numpy(), "dP1": sec16_7_me1.params.to_numpy(),
                    "dP2": sec16_7_me2.params.to_numpy(), "dP3": sec16_7_me3.params.to_numpy()}, index=g_op))

# %% [markdown]
# ## 16.8 Models for count data
#
# Poisson regression of the total medal count on log population and log
# GDP, every country-year with data (1,254 observations), and the
# overdispersion test of `AER::dispersiontest`: with
# `aux = ((y - μ)² - y)/μ`, `z = sqrt(n)·mean(aux)/sd(aux)` and the
# estimated dispersion `1 + mean(aux)`.

# %%
oly = read_data("olympics").dropna(subset=["medaltot", "pop", "gdp"]).copy()
oly["lpop"], oly["lgdp"] = np.log(oly["pop"]), np.log(oly.gdp)
sec16_8_poisson = sp.poisson("medaltot ~ lpop + lgdp", data=oly)
bp = sec16_8_poisson.params
mu = np.exp(cons(bp) + bp["lpop"] * oly.lpop + bp["lgdp"] * oly.lgdp)
aux = ((oly.medaltot - mu) ** 2 - oly.medaltot) / mu
z = np.sqrt(len(aux)) * aux.mean() / aux.std(ddof=1)
sec16_8_disp = scalars(z=z, p=stats.norm.sf(z), dispersion=1 + aux.mean())
print(sec16_8_poisson.summary())
print(sec16_8_disp.params)

# %% [markdown]
# ## 16.9 The Tobit, or censored data model
#
# Hours worked by married women (`mroz`), censored at zero; the scale
# `σ` and the marginal effect of education on observed hours,
# `β_educ · Φ(x'β/σ)`, at `educ = 12.29`, `exper = 10.63`, `age = 42.54`
# and one young child.

# %%
mroz = read_data("mroz")
tb = sp.tobit(mroz, y="hours", x=["educ", "exper", "age", "kidsl6"], ll=0)
b = tb.params
sec16_9_tobit = Fit(b.drop("sigma"), tb.std_errors.drop("sigma"), int(tb.nobs))
xb = cons(b) + b["educ"] * 12.29 + b["exper"] * 10.63 + b["age"] * 42.54 + b["kidsl6"] * 1
sec16_9_scale = scalars(sighat=b["sigma"], dhours_deduc=b["educ"] * stats.norm.cdf(xb / b["sigma"]))
print(tb.summary())
print(sec16_9_scale.params)

# %% [markdown]
# ## 16.10 The Heckit, or sample selection model
#
# The log wage of women in the labour force, `log(wage) ~ educ + exper`,
# with participation `lfp ~ age + educ + I(kids618 + kidsl6) + mtr`, by
# maximum likelihood.

# %%
mroz["kids"] = mroz.kids618 + mroz.kidsl6
mroz["lwage"] = np.log(mroz.wage.where(mroz.wage > 0))
hk = sp.heckman(mroz, y="lwage", x=["educ", "exper"], select="lfp",
                z=["age", "educ", "kids", "mtr"], method="ml")
order = ["educ", "exper", "const", "select:age", "select:educ", "select:kids", "select:mtr",
         "select:const", "athrho", "lnsigma"]
names = ["educ", "exper", "cons", "s_age", "s_educ", "s_kids", "s_mtr", "s_cons", "athrho1", "lnsig"]
sec16_10_heckit = Fit(pd.Series(hk.params[order].to_numpy(), index=names),
                      pd.Series(hk.std_errors[order].to_numpy(), index=names))
sec16_10_rho_sigma = scalars(r1=hk.params["rho"], sighat=hk.params["sigma"])
print(hk.summary())
