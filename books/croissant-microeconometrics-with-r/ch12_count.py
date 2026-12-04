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
# # Chapter 12 — Count data
#
# Croissant, *Microeconometrics with R* (2025), Chapter 12, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `glm(family = poisson / quasipoisson)` | `sp.poisson` (+ Pearson dispersion) | `poisson` |
# | `sandwich::vcovHC(type = "HC")` | `sp.poisson(robust = "hc0")` | `vce(robust)` rescaled to HC0 |
# | `micsr::poisreg(mixing = "gamma", vlink = "nb1"/"nb2")` | `sp.nbreg(dispersion = "constant"/"mean")` | `nbreg, dispersion()` |
# | `countreg::hurdle(zero.dist = "poisson")` | `sp.cloglog` + `sp.hurdle`'s truncated count part | `cloglog` + `tpoisson` |
# | `countreg::zeroinfl()` | `sp.zip_model`, `sp.zinb` | `zip`, `zinb` |
# | `micsr::expreg(method = "iv"/"gmm")` | `sp.ivpoisson(errors = "multiplicative")` | `ivpoisson gmm, multiplicative` |
# #
# §12.1's overview fits a Poisson model to 18 data sets; the nine whose
# formula uses only the variables as shipped are compared, with the
# dispersion statistics of the overview table. Not compared: the other
# nine overview models, the rootograms, the log-normal mixing model and
# the negative-binomial zero part of the hurdle model (no Stata or
# StatsPAI counterpart), and `escount` (see §12.4).
#
# Original code for this chapter: [`count.qmd`](original/chapters/count.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars, resid, fitted, vc, dummies, subset, with_se

# %% [markdown]
# ## 12.1 Poisson models and overdispersion
#
# Each model, then the mean and variance of the response, the share of
# zeros and the share predicted by the Poisson model, and the $t$
# statistic of Cameron and Trivedi's NB1-type overdispersion test
# (regression of $((y - \hat\mu)^2 - y)/\hat\mu$ on a constant).

# %%
def prep(name, transform=None):
    d = read_data(name)
    return transform(d) if transform else d


specs = {}
d = read_data("doctor_aus"); d["age2"] = d.age**2
specs["doctor_aus"] = (d, "doctorco", dummies(d, "sex") + ["age", "age2", "income"] + dummies(d, "insurance")
                       + ["illness", "actdays", "hscore"] + dummies(d, "chcond"))
d = read_data("micsr.count::strikes")
specs["strikes"] = (d, "strikes", ["output"])
d = read_data("micsr.count::trips")
specs["trips"] = (d, "trips", ["workschl", "size", "dist", "smsa", "fulltime", "distnod", "realinc", "weekend", "car"])
d = read_data("bids"); d["size2"] = d["size"] ** 2
specs["bids"] = (d, "numbids", ["legrest", "realrest", "finrest", "whtknght", "bidprem", "insthold", "size", "size2",
                                "regulation"])
d = read_data("doctor_us")
specs["doctor_us"] = (d, "doctvisits", ["age", "male", "white", "school", "married"] + dummies(d, "health"))
d = read_data("majordrg"); d = d[d.cardhldr == 1].copy()
specs["majordrg"] = (d, "majordrg", ["age", "income", "expinc", "avgexp", "major"])
d = read_data("publications")
specs["publications"] = (d, "articles", dummies(d, "sex") + dummies(d, "marital") + ["kids", "phd", "mentor"])
d = read_data("somerville")
specs["somerville"] = (d, "visits", ["quality"] + dummies(d, "ski") + ["income"] + dummies(d, "feesom")
                       + ["costcon", "costsom", "costhoust"])
d = read_data("micsr.count::cigmales"); d["age2"], d["educ2"] = d.age**2, d.educ**2
specs["cigmales"] = (d, "cigarettes", ["habit", "price", "restaurant", "income", "age", "age2", "educ", "educ2",
                                       "famsize"] + dummies(d, "race"))

disp = {}
for k, (d, y, xs) in specs.items():
    m = sp.poisson(f"{y} ~ " + " + ".join(xs), data=d)
    globals()[f"sec12_1_p_{k}"] = m
    yy, mu = d[y].to_numpy(), fitted(m)
    a = sp.regress("v ~ 1", data=pd.DataFrame({"v": ((yy - mu) ** 2 - yy) / mu}))
    disp[k] = scalars(mu=yy.mean(), omega=yy.var(ddof=1), zero=np.mean(yy == 0), fzero=np.mean(np.exp(-mu)),
                      test=a.tvalues["Intercept"])
sec12_1_disp_doctor_aus, sec12_1_disp_strikes, sec12_1_disp_trips = disp["doctor_aus"], disp["strikes"], disp["trips"]
sec12_1_disp_bids, sec12_1_disp_doctor_us, sec12_1_disp_majordrg = disp["bids"], disp["doctor_us"], disp["majordrg"]
sec12_1_disp_publications, sec12_1_disp_somerville = disp["publications"], disp["somerville"]
sec12_1_disp_cigmales = disp["cigmales"]
pd.DataFrame({k: v.params for k, v in disp.items()}).T

# %% [markdown]
# ## 12.2 The trips data: Poisson, quasi-Poisson and sandwich
#
# Number of trips by household (`trips`): the linear model, the Poisson
# model, the quasi-Poisson standard errors ($\sqrt{\hat\phi}$ times the
# Poisson ones), the sandwich (HC0) standard errors, and the two
# auxiliary regressions that test for overdispersion.

# %%
tr, _, xt = specs["trips"]
ft = "trips ~ " + " + ".join(xt)
sec12_2_lm = sp.regress(ft, data=tr)
pois = sec12_1_p_trips
yy, mu = tr.trips.to_numpy(), fitted(pois)
phi = np.sum((yy - mu) ** 2 / mu) / (len(yy) - len(pois.params))
sec12_2_phi = scalars(phi=phi, sqrt_phi=np.sqrt(phi))
sec12_2_qpois = with_se(pois, pois.std_errors * np.sqrt(phi))
sec12_2_sandwich = sp.poisson(ft, data=tr, robust="hc0")
aux = pd.DataFrame({"r": (yy - mu) ** 2 / mu - yy / mu, "hmu": mu})
sec12_2_areg1 = sp.regress("r ~ 1", data=aux)
sec12_2_areg2 = sp.regress("r ~ hmu - 1", data=aux)

# %% [markdown]
# ## 12.3 Overdispersion: negative binomial models, hurdle and zero-inflated models
#
# NB1 and NB2 (gamma mixing with constant or mean-proportional
# dispersion) and the implied variance-to-mean ratios at the mean.

# %%
nb1 = sp.nbreg(ft, data=tr, dispersion="constant")
nb2 = sp.nbreg(ft, data=tr, dispersion="mean")
sec12_3_nb1, sec12_3_nb2 = nb1, nb2
yb = tr.trips.mean()
sec12_3_disp = scalars(nb1=1 + nb1.model_info["dispersion"], nb2=1 + nb2.model_info["dispersion"] * yb)
sec12_3_disp.params

# %% [markdown]
# Hurdle model with a Poisson zero part (a complementary log-log binary
# model, since $P(y = 0) = e^{-\mu}$) and a zero-truncated Poisson for the
# positive counts; `sp.hurdle`'s binary part is a logit, so only its count
# part is used. Then the count part of the negative-binomial hurdle, and
# the zero-inflated Poisson and negative binomial models (logit
# inflation on the same covariates). AIC of each.

# %%
tr["pos"] = (tr.trips > 0).astype(float)
zero_part = sp.cloglog("pos ~ " + " + ".join(xt), data=tr)
# every household with a worker or student (workschl > 0) makes a trip: workschl's
# coefficient diverges in both zero parts (and in the inflation part of zip/zinb), so
# it is left out of the comparison (Stata's cloglog and zip are run with `asis`)
keep = lambda r, drop: subset(r, [t for t in r.params.index if t not in drop])
sec12_3_hurdle_zero = keep(zero_part, ("workschl",))
hp = sp.hurdle(ft, data=tr, count_model="poisson")
hn = sp.hurdle(ft, data=tr, count_model="negbin")
npos = int((tr.trips > 0).sum())
sec12_3_hurdle_count = subset(hp, [t for t in hp.params.index if t.startswith("count_")], nobs=npos)
sec12_3_hurdle_nb_count = subset(hn, [t for t in hn.params.index if t.startswith("count_")] + ["ln_alpha"], nobs=npos)
zip_ = sp.zip_model(ft, data=tr, inflate=xt)
zinb_ = sp.zinb(ft, data=tr, inflate=xt)
sec12_3_zip = keep(zip_, ("inflate_workschl",))
sec12_3_zinb = keep(zinb_, ("inflate_workschl",))

# log-likelihood of the zero-truncated Poisson part, for the hurdle's AIC
from scipy.special import gammaln
Xt = np.column_stack([np.ones(len(tr)), tr[xt]])
bc = hp.params[[t for t in hp.params.index if t.startswith("count_")]].to_numpy()
m_ = np.exp(Xt @ bc)
p_ = tr.trips.to_numpy() > 0
ll_tp = np.sum((yy * np.log(m_) - m_ - gammaln(yy + 1) - np.log1p(-np.exp(-m_)))[p_])
ll = lambda r: r.diagnostics.get("Log-likelihood", r.diagnostics.get("Log-Likelihood"))
sec12_3_aic = scalars(pois=-2 * ll(pois) + 2 * 10, nb2=-2 * ll(nb2) + 2 * 11,
                      hurdle=-2 * (ll(zero_part) + ll_tp) + 2 * 20, zip=-2 * ll(zip_) + 2 * 20)
sec12_3_aic.params

# %% [markdown]
# ## 12.4 Endogeneity
#
# Cigarette smoking (`cigmales`): the quasi-Poisson model, then the
# exponential model with multiplicative errors where `habit` is
# endogenous, by nonlinear IV (one-step GMM) and two-step GMM, with
# Hansen's overidentification statistic.

# %%
cg, _, xcg = specs["cigmales"]
cg["age3"], cg["educ3"], cg["educage"] = cg.age**3, cg.educ**3, cg.educ * cg.age
pc = sec12_1_p_cigmales
yc, mc = cg.cigarettes.to_numpy(), fitted(pc)
phic = np.sum((yc - mc) ** 2 / mc) / (len(yc) - len(pc.params))
sec12_4_qpois_cig = with_se(pc, pc.std_errors * np.sqrt(phic))
exo = [v for v in xcg if v != "habit"]
ins = ["age3", "educ3", "educage", "lagprice", "reslgth"]
sec12_4_iv_cig = sp.ivpoisson(cg, "cigarettes", x=exo, endog="habit", instruments=ins, errors="multiplicative",
                              method="onestep")
gmm_cig = sp.ivpoisson(cg, "cigarettes", x=exo, endog="habit", instruments=ins, errors="multiplicative",
                       method="twostep")
sec12_4_gmm_cig = gmm_cig
print(gmm_cig.summary())

# %% [markdown]
# Drinking and medical advice (`drinks`): the Poisson model. The
# endogenous-switching count model (`escount`) is not compared: `drinks`
# holds 233 non-integer values (averages of reported drinks), which
# `sp.etpoisson` and Stata's `etpoisson` both refuse.

# %%
dr = read_data("micsr.count::drinks")
xd = ["advice", "income"] + dummies(dr, "age") + ["educ"] + dummies(dr, "race") + dummies(dr, "marital") \
    + dummies(dr, "empstatus") + dummies(dr, "region")
sec12_4_kt_pois = sp.poisson("drinks ~ " + " + ".join(xd), data=dr)
print(sec12_4_kt_pois.summary())

# %%
_iv = ("sp.ivpoisson and Stata's ivpoisson gmm (multiplicative) converge to points that differ by "
       "{} relative; both are unchanged when the instruments are rescaled, so it is not a "
       "convergence-tolerance issue; the cause (moment or weighting definition) is not identified "
       "(see the StatsPAI problems file)")
PARITY_NOTES = {
    "sec12_3_hurdle_zero": "quasi-complete separation (workschl > 0 always makes a trip): workschl's "
    "coefficient diverges and each program stops it at a different large value, which moves the other "
    "coefficients by up to 9e-4 relative (Stata's cloglog with asis)",
    "sec12_4_iv_cig": _iv.format("up to 4e-4 (one-step)"),
    "sec12_4_gmm_cig": _iv.format("up to 1.2e-3 (two-step); Hansen J 7.4673 against 7.4677"),
}
