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
# # Chapter 14 — Other Bayesian regression models
#
# McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.),
# Chapter 14, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch14.do`](stata/ch14.do).
#
# | Book's code (R, `brms`) | StatsPAI | Stata |
# |---|---|---|
# | `brm(promoted ~ sales + customer_rate + performance, family = bernoulli())` | `sp.bayes_regress(..., model="logit")` | `bayes: logit` |
# | `brm(discipline ~ ., family = cumulative())` | `sp.bayes_regress(..., model="ologit")` | `bayes: ologit` |
# | `brm(days_absent ~ ..., family = poisson())` | `sp.bayes_regress(..., model="poisson")` | `bayes: poisson` |
# | `brm(days_absent ~ ..., family = negbinomial())` | `sp.bayes_regress(..., model="negbin")` | `bayes: nbreg` |
# | `brm(dec ~ ... + (1 \| iid), family = bernoulli())` | `sp.bayes_mixed(..., family="logit")` | `bayes: melogit` |
#
# **Samples.** Each model is fitted to a subsample of 100 rows (1,000
# speed dates for the mixed model) drawn by R's `set.seed(123)`; R's
# sampler cannot be reproduced in Python, so the subsamples are drawn with
# NumPy (`hrpa_data.draws`) and shared with Stata through CSV.
#
# **Priors.** The book uses `brms`'s flat priors on the coefficients.
# Both runs here use N(0, 10,000) on every coefficient (and on the
# intercept), which is flat for practical purposes. The remaining priors
# are StatsPAI's, written out for Stata:
#
# * ordered logit: StatsPAI samples the intercept −cut1 (N(0, 10,000))
#   and log(cut2 − cut1) ~ N(0, `cut_prior_var`); with
#   `cut_prior_var=10000` Stata gets the same prior through `logdensity()`;
# * negative binomial: StatsPAI's Gamma(0.5, rate 0.1) prior on the size
#   1/α, which is log p(lnα) = −0.5·lnα − 0.1·exp(−lnα) + const in
#   Stata's parameterisation;
# * mixed logit: the random-intercept variance gets StatsPAI's default
#   inverse-Wishart(2, 0.02), which for one effect is IG(1, 0.01).
#
# **Parity (🎲).** Posterior means are compared within three Monte Carlo
# standard errors of their difference. The maximum-likelihood fits on the
# same subsamples (✅) anchor them; they are added here and are not in
# the book.
#
# **Where the Stata reference is not a `bayes:` command.** Two of Stata's
# adaptive Metropolis–Hastings chains do not mix here. `bayes: ologit` has
# an efficiency of 0.002, even with the coefficients and cut points in
# separate blocks and 50,000 draws; `bayes: melogit`'s chain for the
# random-intercept variance stays near 0.04 (efficiency 0.004, from a start
# of 3 as well), although the maximum-likelihood estimate on the same 1,000
# dates is 3.24. For `ex14_3` and `ex14_7_var` the do-file therefore samples
# the same posterior (same likelihood, same priors) in Mata by independence
# Metropolis–Hastings around the maximum-likelihood estimate
# ([`stata/hrpa_mcmc.do`](stata/hrpa_mcmc.do), acceptance rates 0.59 and
# 0.67).
#
# **Not covered.** The Bayesian multinomial logit (`categorical()`), the
# adjacent-category ordinal model (`acat()`) and the Bayesian Cox model
# (`cox()`) are not ported yet (StatsPAI 1.62.0 has
# `sp.bayes_regress(model="mlogit")`, `model="acat"` and `sp.bayes_cox`);
# Stata's `bayes:` supports neither `acat` nor `stcox`.
#
# Original code for this chapter:
# [`other_bayesian_regression.qmd`, lines 94–680](original/other_bayesian_regression.qmd#L94-L680)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd

import statspai as sp
from hrpa_data import draws
from mpfit import Fit

PARITY_NOTES = {
    "ex14_3": "reference: the same posterior sampled in Mata (stata/hrpa_mcmc.do); the chain of bayes: ologit "
              "does not mix (efficiency 0.002)",
    "ex14_7_var": "reference: the same posterior sampled in Mata (stata/hrpa_mcmc.do); the chain of bayes: melogit "
                  "for the variance does not converge (stays near 0.04; ML estimate 3.24)",
}
PARITY_MCMC = {"ex14_1": True, "ex14_5": True}
flat = dict(prior_mean=0.0, prior_var=1e4, seed=123)


def show(res):
    print(res.tidy()[["term", "estimate", "std_error", "mcse", "lower", "upper"]].round(4).to_string())
    return res


def part(res, terms, eid):
    """Some of the parameters of a posterior, as one example, with their MCSEs."""
    t = res.tidy().set_index("term").loc[terms]
    PARITY_MCMC[eid] = t["mcse"].to_dict()
    return Fit(t["estimate"], t["std_error"], len(res.fitted_values()) if hasattr(res, "fitted_values") else None)


# %% [markdown]
# ## Bayesian binomial logistic regression
#
# ```r
# salespeople_bayes <- salespeople[sample(nrow(salespeople), 100), ]
# uninf_binomial_model <- brm(formula = promoted ~ sales + customer_rate + performance,
#                             data = salespeople_bayes, family = bernoulli())
# ```

# %%
s = draws("salespeople100")
f = "promoted ~ sales + customer_rate + performance"
ex14_1_mle = sp.logit(f, data=s)
ex14_1 = show(sp.bayes_regress(f, data=s, model="logit", **flat))

# %% [markdown]
# ## Bayesian proportional odds model
#
# ```r
# soccer_bayes$discipline <- ordered(soccer_bayes$discipline, levels = c("None", "Yellow", "Red"))
# uninf_polr_model <- brm(formula = discipline ~ ., data = soccer_bayes, family = cumulative())
# ```
#
# `discipline ~ .` takes every other column: the two discipline
# histories, `position`, `result` and `country` as factors and `level`
# as a number.

# %%
so = draws("soccer100").drop(columns="row")
so["discipline"] = so.discipline.map({"None": 0, "Yellow": 1, "Red": 2})
f = "discipline ~ n_yellow_25 + n_red_25 + C(position) + C(result) + C(country) + level"
mle = sp.ologit(f, data=so)
cut = mle.params.index.str.startswith("/")
ex14_3_mle = Fit(mle.params[~cut], mle.std_errors[~cut])
ex14_3_mle_cut = Fit(mle.params[cut].rename(lambda t: t[1:]), mle.std_errors[cut].rename(lambda t: t[1:]))
po = show(sp.bayes_regress(f, data=so, model="ologit", cut_prior_var=1e4, **flat))
ex14_3 = part(po, ["C(position)[T.M]", "C(position)[T.S]", "C(result)[T.L]", "C(result)[T.W]",
                   "C(country)[T.Germany]", "n_yellow_25", "n_red_25", "level", "cut1", "cut2"], "ex14_3")

# %% [markdown]
# ## Bayesian Poisson and negative binomial models
#
# ```r
# absenteeism_bayes <- absenteeism[sample(nrow(absenteeism), 100), ]
# uninf_poisson_model <- brm(formula = days_absent ~ tenure + is_manager + performance_rating,
#                            data = absenteeism_bayes, family = poisson())
# uninf_negbin_model <- brm(..., family = negbinomial())
# ```
#
# `brms` reports the negative binomial `shape`, which is 1/α.

# %%
a = draws("absent100")
f = "days_absent ~ tenure + is_manager + performance_rating"
ex14_5_mle = sp.poisson(f, data=a)
ex14_5 = show(sp.bayes_regress(f, data=a, model="poisson", **flat))
ex14_6_mle = sp.nbreg(f, data=a)
nb = show(sp.bayes_regress(f, data=a, model="negbin", **flat))
ex14_6 = part(nb, ["Intercept", "tenure", "is_manager", "performance_rating"], "ex14_6")
ex14_6_alpha = part(nb, ["alpha"], "ex14_6_alpha")

# %% [markdown]
# ## Bayesian mixed-effects logistic regression
#
# ```r
# speed_dating <- speed_dating[complete.cases(speed_dating), ]
# speed_dating_bayes <- speed_dating[sample(nrow(speed_dating), 1000), ]
# brm(formula = dec ~ agediff + samerace + attr + intel + prob + (1 | iid),
#     data = speed_dating_bayes, family = bernoulli())
# ```

# %%
sd_ = draws("speed1000")
f = "dec ~ agediff + samerace + attr + intel + prob"
mixed = sp.bayes_mixed(f, data=sd_, group="iid", family="logit", prior_mean=0.0, prior_var=1e4,
                       re_prior=(2, 0.01), seed=123)
tm = mixed.tidy()
print(tm.round(4).to_string())
ex14_7 = part(mixed, ["Intercept", "agediff", "samerace", "attr", "intel", "prob"], "ex14_7")
ex14_7_var = part(mixed, ["var(Intercept)"], "ex14_7_var")
