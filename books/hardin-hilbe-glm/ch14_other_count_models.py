# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 14 — Other count-data models
#
# Hardin and Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
# 2018), Chapter 14, with StatsPAI. Stata reference run:
# [`stata/ch14.do`](stata/ch14.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `poisson y x1 x2` | `sp.poisson("y ~ x1 + x2", data=d)` |
# | `tpoisson y x1 x2 if y>0` | `sp.tpoisson(formula="y ~ x1 + x2", data=d[d.y > 0], ll=0)` |
# | `trncregress ..., dist(poisson) ltrunc(0)` | `sp.tpoisson(..., ll=0)` (Stata `tpoisson, ll(0)`) |
# | `zip y x1 x2, inflate(x1 x2)` | `sp.zip_model("y ~ x1 + x2", data=d, inflate=["x1", "x2"])` |
# | the book's Poisson-logit hurdle evaluator (`ml model lf`) | `sp.hurdle("y ~ x1 + x2", data=d)`; `zero=["z1", "z2"]` for other covariates in the binary part |
# | `nbreg y x1 x2, dispersion(constant)` (NB1) | `sp.nbreg(..., dispersion="constant")` |
# | `nbreg y x1 x2` (NB2) | `sp.nbreg("y ~ x1 + x2", data=d)` |
# | `estat ic` | `fit.model_info["ll"]`, `["aic"]`, `["bic"]` |
# | `fmm 3: poisson y x1 x2 x3` | `sp.fmm("y ~ x1 + x2 + x3", data=d, k=3, family="poisson")` |
#
# StatsPAI 1.48.0 has the zero-truncated Poisson model (`sp.tpoisson`) and
# lets the binary part of `sp.hurdle` have its own covariates (`zero=`). The
# book's hurdle evaluator models Pr(y = 0) in the logit equation;
# `sp.hurdle` models Pr(y > 0), so its binary coefficients have the
# opposite signs.
#
# The simulated data sets are drawn in Python ([`hhsim.py`](hhsim.py)) and
# read by the Stata run from CSV.
#
# **Not covered** (no StatsPAI command): the NB hurdle; the
# truncated generalized Poisson and Poisson inverse Gaussian models
# (`trncregress, dist(gpoisson)`, `dist(pig)`); the generalized Poisson and zero-inflated generalized Poisson (`gpoisson`, `zigp`); the
# negative binomial(P), Famoye and Waring models (`nbregp`, `nbregf`,
# `nbregw`) beyond their NB1 and NB2 starting fits; the heterogeneous
# negative binomial (`gnbreg`) beyond its NB2 and Poisson comparison
# fits; the generalized Waring and three-parameter NB; the censored
# Poisson and NB (`cpoisson`, `cnbreg`); the Poisson inverse Gaussian
# (`pigreg`); the finite mixture of negative binomials (`fmm: nbreg`;
# `sp.fmm` has no NB family); the heaped Poisson model (`heapr`) beyond
# its Poisson fit; quantile regression for counts (`qcount`); the
# Poisson-lognormal and other user-written models of Sections 14.11–14.14.
#
# Original code for this chapter: [`alternate.do`](original/alternate.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

from glm4_data import read
from hhfit import Fit, allp, gfit, order, scalars
from hhsim import data


# %% [markdown]
# ## 14.2 Zero-truncated models
#
# Poisson counts with the zeros dropped: the Poisson fit of all the data,
# the Poisson fit of the positive counts (biased) and the zero-truncated
# Poisson fit.

# %%
ztp = data("ztp")
pos = ztp[ztp["yp"] > 0]
ex14_2_pois = order(sp.poisson("yp ~ x1 + x2", data=ztp))
ex14_2_pois_pos = order(sp.poisson("yp ~ x1 + x2", data=pos))
ex14_2_tpois = order(sp.tpoisson(formula="yp ~ x1 + x2", data=pos, ll=0))
ex14_2_tpois.params

# %% [markdown]
# The zero-truncated Poisson model of length of stay (the book's
# `trncregress`, a user-written command, with `dist(poisson) ltrunc(0)`;
# Stata's `tpoisson, ll(0)` fits the same model).
#
# ```stata
# use medpar, clear
# trncregress los white hmo i.type, dist(poisson) ltrunc(0) nolog eform
# ```

# %%
medpar = read("medpar")
ex14_2_trnc_poisson = order(sp.tpoisson(formula="los ~ white + hmo + type2 + type3", data=medpar, ll=0))
ex14_2_trnc_poisson.params

# %% [markdown]
# ## 14.3 Zero-inflated models
#
# Simulated zero-inflated Poisson data (50,000 observations); a smaller
# example with different covariates in the inflation equation, which the
# book fits with its own `ml` evaluator (the same model as `zip`).

# %%
zsim = data("zip_sim")
zip_fit = sp.zip_model("yz ~ x1 + x2", data=zsim, inflate=["x1", "x2"])
ex14_3_zip = allp(zip_fit, ["x1", "x2", "Intercept", "inflate:x1", "inflate:x2", "inflate:Intercept"])
ex14_3_zip_ll = zip_fit.model_info["ll"]
zsmall = data("zip_small")
ex14_3_zip_small = allp(
    sp.zip_model("y ~ x1 + x2", data=zsmall, inflate=["x1", "x3"]),
    ["x1", "x2", "Intercept", "inflate:x1", "inflate:x3", "inflate:Intercept"],
)
zip_fit.summary()

# %% [markdown]
# ## 14.5 Hurdle models
#
# The book's Poisson-logit hurdle: the logit equation models Pr(y = 0);
# `sp.hurdle` models Pr(y > 0), so those coefficients are negated. The two
# parts can be fitted separately: the logit of the zero indicator and the
# zero-truncated Poisson of the positive counts.

# %%
hd = data("hurdle")
hfit = sp.hurdle("yz ~ x1 + x2", data=hd)
b, se = hfit.params, hfit.std_errors
names = ["count:x1", "count:x2", "count:Intercept", "hurdle:x1", "hurdle:x2", "hurdle:Intercept"]
sign = [1, 1, 1, -1, -1, -1]
ex14_5_hurdle = Fit(
    pd.Series([s * b[t] for s, t in zip(sign, names)], index=[f"m{j}" for j in range(1, 7)]),
    pd.Series([se[t] for t in names], index=[f"m{j}" for j in range(1, 7)]),
    int(hfit.nobs),
)
ex14_5_hurdle_ll = hfit.model_info["ll"]
ex14_5_logit = order(sp.logit("yzero ~ x1 + x2", data=hd))
ex14_5_tpois = order(sp.tpoisson(formula="yz ~ x1 + x2", data=hd[hd["yz"] > 0], ll=0))
hfit.summary()

# %% [markdown]
# The second hurdle model has the covariates z1 and z2 in its binary part
# (`zero=`, StatsPAI 1.48.0).

# %%
h2 = sp.hurdle("yh ~ x1 + x2", data=hd, zero=["z1", "z2"])
names2 = ["count:x1", "count:x2", "count:Intercept", "hurdle:z1", "hurdle:z2", "hurdle:Intercept"]
ex14_5_hurdle2 = Fit(
    pd.Series([s * h2.params[t] for s, t in zip(sign, names2)], index=[f"m{j}" for j in range(1, 7)]),
    pd.Series([h2.std_errors[t] for t in names2], index=[f"m{j}" for j in range(1, 7)]),
    int(h2.nobs),
)
ex14_5_hurdle2.params

# %% [markdown]
# ## 14.6 Negative binomial(P)
#
# The NB-P model has no StatsPAI command; the NB1 and NB2 fits the book
# shows before it, on simulated data and on the German health data.

# %%
nbp = data("nbp")
nb1 = sp.nbreg("ynb1 ~ x1 + x2", data=nbp, dispersion="constant")
ex14_6_nb1 = order(nb1)
ex14_6_nb1_delta = nb1.model_info["dispersion"]
nb2 = sp.nbreg("ynb2 ~ x1 + x2", data=nbp)
ex14_6_nb2 = order(nb2)
ex14_6_nb2_alpha = nb2.model_info["dispersion"]

rwm = read("rwm5panel")
f = "docvis ~ outwork + age + female + edlevel3 + edlevel4"
r1 = sp.nbreg(f, data=rwm, dispersion="constant")
ex14_6_rwm_nb1 = order(r1)
ex14_6_rwm_nb1_ll = r1.model_info["ll"]
r2 = sp.nbreg(f, data=rwm)
ex14_6_rwm_nb2 = order(r2)
ex14_6_rwm_nb2_ll = r2.model_info["ll"]
r1.summary()

# %% [markdown]
# ## 14.9 Heterogeneous negative binomial
#
# `gnbreg` has no StatsPAI command; the NB2 and Poisson fits the book
# compares it with.

# %%
medpar = read("medpar")
f = "los ~ hmo + white + type2 + type3 + died"
nb = sp.nbreg(f, data=medpar)
ex14_9_nbreg = order(nb)
ex14_9_nbreg_alpha = nb.model_info["dispersion"]
ex14_9_poisson = gfit(sp.glm(f, data=medpar, family="poisson"))

# %% [markdown]
# ## 14.10 and 14.13 Information criteria and finite mixtures
#
# Length of stay for Arizona patients (diagnostic group 112): the Poisson
# fit and its information criteria, then a mixture of three Poisson
# classes. StatsPAI's class labels match Stata's here; in general the
# classes of a mixture can come out in another order.

# %%
az = read("azdrg112")
pois = sp.poisson("los ~ male + age75 + emergency", data=az)
ex14_10_poisson = order(pois)
mi = pois.model_info
ex14_10_ic = scalars(ll=mi["ll"], aic=mi["aic"], bic=mi["bic"])

mix = sp.fmm("los ~ male + emergency + age75", data=az, k=3, family="poisson", seed=1)
ex14_13_fmm = allp(
    mix,
    ["2.Class:_cons", "3.Class:_cons"]
    + [f"los:{c}.Class#{v}" for v in ("male", "emergency", "age75", "_cons") for c in (1, 2, 3)],
)
ex14_13_fmm_ll = mix.loglik
mix.summary()

# %% [markdown]
# The book's simulated mixture of two negative binomials: `sp.fmm` has no
# negative binomial family; the single NB2 fit.

# %%
fnb = data("fmm_nb")
# (StatsPAI 1.47.0 stopped here with "SVD did not converge"; 1.48.0 converges.)
nbf = sp.nbreg("yfmm ~ n1 + n2 + b1 + b2", data=fnb)
ex14_13_nbreg = order(nbf)
ex14_13_nbreg_alpha = nbf.model_info["dispersion"]

# %% [markdown]
# ## 14.15 Heaped data
#
# The heaped Poisson model (`heapr`) has no StatsPAI command; the Poisson
# fit of the heaped counts.

# %%
heap = data("heap")
ex14_15_poisson = order(sp.poisson("y ~ x1 + x2", data=heap))
ex14_15_poisson.params
