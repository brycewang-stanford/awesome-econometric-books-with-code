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
# # Chapter 20 — Count-Data Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 20,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch20.do`](stata/ch20.do) runs the authors' `mus220count.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Doctor and
# emergency-room visits of the elderly (MEPS).
#
# Left out: the random draws, the spost commands (`countfit`, `prcounts`,
# `prvalue`), `chi2gof`, `estat gof`, `gnbreg`, `gsem`, `qcount` (no
# StatsPAI counterpart), `margins` after `zinb` with factor terms, and the
# bootstrap.
#
# Original code for this chapter: [`mus220count.do`](original/mus220count.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import poisson as poisson_dist
from mus_data import read_data
from musfit import Fit, mg, summ

meps = read_data("mus220mepsdocvis")
xl = ["private", "medicaid", "age", "age2", "educyr", "actlim", "totchr"]
X = " + ".join(xl)
f = f"docvis ~ {X}"
sec20_3_summ = summ(meps, ["docvis"] + xl)

# %% [markdown]
# ## 20.3 — Poisson regression
#
# ```stata
# poisson docvis $xlist, vce(robust)
# glm docvis $xlist, family(poisson) link(log) robust
# regress ystar muhat, noconstant          // overdispersion test
# margins, dydx(*)
# ```
# The overdispersion regression is also `sp.dispersiontest(..., trafo=2)`
# (R AER's test): its z is the t statistic of `muhat`.

# %%
sec20_3_poisson = sp.poisson(f, data=meps)
meps["yphat"] = np.asarray(sec20_3_poisson.predict(meps))
sec20_3_rho2 = float(meps[["docvis", "yphat"]].corr().iloc[0, 1] ** 2)
sec20_3_poisson_rob = sp.poisson(f, data=meps, robust="robust")
sec20_3_glm = sp.glm(f, data=meps, family="poisson", robust="robust")
mu = np.asarray(sec20_3_poisson_rob.predict(meps))
meps["muhat"] = mu
meps["ystar"] = ((meps.docvis - mu) ** 2 - meps.docvis) / mu
sec20_3_overdisp = sp.regress("ystar ~ -1 + muhat", data=meps)
print(sec20_3_overdisp.summary())
sec20_3_disptest = sp.dispersiontest(sec20_3_poisson_rob, trafo=2)
pf = sp.poisson("docvis ~ C(private) + C(medicaid) + age + I(age**2) + educyr + C(actlim) + totchr",
                data=meps, robust="robust")
order = ["private", "medicaid", "age", "educyr", "actlim", "totchr"]
sec20_3_ame = mg(sp.margins(pf, meps, variables=order))

# %% [markdown]
# ## 20.4 — Negative binomial
#
# ```stata
# nbreg docvis $xlist, vce(robust)
# poisson docvis $xlist
# predict p2hat, pr(2)
# margins, predict(pr(2))
# nbreg docvis $xlist, vce(robust)
# margins, predict(pr(2)) at(private=1 medicaid=1)
# ```

# %%
nb = sp.nbreg(f, data=meps, robust="robust")
print(nb.summary())
alpha = float(nb.model_info["dispersion"])
order_nb = xl + ["_cons"]
b, s = nb.params, nb.std_errors
se_lna = float(nb.model_info["se_lnalpha"])
nb_names = [f"docvis_{v}" for v in order_nb] + ["/_lnalpha"]
sec20_4_nbreg = Fit(pd.Series(np.r_[b[order_nb].to_numpy(), np.log(alpha)], index=nb_names),
                    pd.Series(np.r_[s[order_nb].to_numpy(), se_lna], index=nb_names),
                    nobs=int(nb.nobs))
sec20_4_alpha = alpha
meps["ynbhat"] = np.asarray(nb.predict(meps))
sec20_4_rho2 = float(meps[["docvis", "ynbhat"]].corr().iloc[0, 1] ** 2)
sec20_4_p2mean = float(poisson_dist.pmf(2, meps.yphat).mean())
sec20_4_margins_pr2 = mg(sp.margins_at(sec20_3_poisson, meps, at={}, predict="pr(2)"))
sec20_4_nb_pr2_at = mg(sp.margins_at(nb, meps, at={"private": 1, "medicaid": 1}, predict="pr(2)"))

nlfit = sp.nls(lambda c, data: np.exp(sum(c[v] * data[v] for v in xl) + c["constant"]), meps, y="docvis",
               start={**{v: 0.0 for v in xl}, "constant": 0.0}, vce="robust")
names_nls = [f"xb_{v}" for v in xl] + ["constant__cons"]
sec20_4_nls = Fit(pd.Series(nlfit.params.to_numpy(), index=names_nls),
                  pd.Series(nlfit.std_errors.to_numpy(), index=names_nls), nobs=len(meps))

# %% [markdown]
# ## 20.5 — The hurdle negative binomial
#
# `hnblogit` reports the logit for Pr(y = 0); `sp.hurdle` models Pr(y > 0),
# so those coefficients change sign.

# %%
sec20_5_logit = sp.logit(f, data=meps.assign(docvis=(meps.docvis > 0).astype(float)), robust="robust")
h = sp.hurdle(f, data=meps, count_model="negbin", robust="robust")
print(h.summary())
src = [f"hurdle_{v}" for v in xl + ["const"]] + [f"count_{v}" for v in xl + ["const"]] + ["ln_alpha"]
names_h = [f"logit_{v}" for v in xl + ["_cons"]] + [f"negbinomial_{v}" for v in xl + ["_cons"]] + ["lnalpha__cons"]
sign = np.r_[-np.ones(len(xl) + 1), np.ones(len(xl) + 2)]
sec20_5_hurdle = Fit(pd.Series(sign * h.params[src].to_numpy(), index=names_h),
                     pd.Series(h.std_errors[src].to_numpy(), index=names_h), nobs=int(h.nobs))

# %% [markdown]
# The second part by itself: the zero-truncated negative binomial for the
# positives, and its average marginal effects.
#
# ```stata
# tnbreg docvis $xlist if docvis>0, vce(robust)
# tnbreg docvis $xlistfv if docvis>0, vce(robust)
# margins, dydx(*)
# ```

# %%
pos = meps[meps.docvis > 0].reset_index(drop=True)
tnb = sp.tnbreg(pos, formula=f, vce="robust")
keep = [t for t in tnb.params.index if t != "lnalpha"]
sec20_5_tnbreg = Fit(tnb.params[keep], tnb.std_errors[keep], nobs=int(tnb.nobs))
sec20_5_tnbreg_lnalpha = float(tnb.params["lnalpha"])
tnf = sp.tnbreg(pos, formula="docvis ~ C(private) + C(medicaid) + age + I(age**2) + educyr + C(actlim) + totchr",
                vce="robust")
sec20_5_tnbreg_ame = mg(sp.margins(tnf, pos, variables=["private", "medicaid", "age", "educyr", "actlim", "totchr"]))

# %% [markdown]
# ## 20.6 — A two-component mixture of Poissons
#
# ```stata
# fmm 2, vce(robust): poisson docvis i.private i.medicaid c.age##c.age ...
# ```
# The book's command stops at a local maximum (log likelihood −12,100.19).
# `sp.fmm` tries 10 starts and reaches −11,502.69, as does Stata with random
# starting values; that fit is the one compared.

# %%
fm = sp.fmm("docvis ~ C(private) + C(medicaid) + age + I(age**2) + educyr + C(actlim) + totchr", data=meps,
            k=2, family="poisson", vce="robust", seed=10101)
print(fm.summary())
# in the order of Stata's e(b): class membership, then each regressor for
# class 1 and class 2, then the constants
terms = ["C(private)[T.1.0]", "C(medicaid)[T.1.0]", "age", "I(age ** 2)", "educyr", "C(actlim)[T.1.0]",
         "totchr", "_cons"]
src = ["2.Class:_cons"] + [f"docvis:{c}.Class#{t}" for t in terms for c in (1, 2)]
lab = [f"t{j}" for j in range(len(src))]
sec20_6_fmm = Fit(pd.Series(fm.params[src].to_numpy(), index=lab),
                  pd.Series(fm.std_errors[src].to_numpy(), index=lab), nobs=fm.n_obs)
sec20_6_lcmean1, sec20_6_lcmean2 = (float(v) for v in fm.class_means["estimate"])
sec20_6_lcprob1 = float(fm.class_probs["estimate"].iloc[0])
sec20_6_ll = fm.loglik
sec20_6_ll_default = fm.loglik

# %% [markdown]
# ## 20.7 — Zero inflation: emergency-room visits

# %%
er = read_data("mus220mepsemergroom")
xe = ["age", "actlim", "totchr"]
fe = "er ~ " + " + ".join(xe)
nb_er = sp.nbreg(fe, data=er, robust="robust")
zi = sp.zinb(fe, data=er, inflate=xe, robust="robust")
print(zi.summary())
order_e = xe + ["_cons"]


def nbfit(m):
    a = float(m.model_info["dispersion"])
    names = [f"er_{v}" for v in order_e] + ["/_lnalpha"]
    return Fit(pd.Series(np.r_[m.params[order_e].to_numpy(), np.log(a)], index=names),
               pd.Series(np.r_[m.std_errors[order_e].to_numpy(), m.model_info["se_lnalpha"]], index=names),
               nobs=int(m.nobs))


sec20_7_nbreg = nbfit(nb_er)
idx = list(zi.params.index)
cnt = [t for t in idx if not t.startswith("inflate") and "alpha" not in t]
names_z = [f"er_{v}" for v in order_e] + [f"inflate_{v}" for v in order_e] + ["/_lnalpha"]


def zpick(prefix, v):
    cands = ["_cons", "const"] if v == "_cons" else [v]
    for c in cands:
        if prefix + c in idx:
            return prefix + c
    raise KeyError(prefix + v)


cpref = "count_" if any(t.startswith("count_") for t in idx) else ""
ipref = "inflate_" if any(t.startswith("inflate_") for t in idx) else "inflate:"
lna = next(t for t in idx if "alpha" in t)
src_z = [zpick(cpref, v) for v in order_e] + [zpick(ipref, v) for v in order_e] + [lna]
sec20_7_zinb = Fit(pd.Series(zi.params[src_z].to_numpy(), index=names_z),
                   pd.Series(zi.std_errors[src_z].to_numpy(), index=names_z), nobs=int(zi.nobs))
nb0 = sp.nbreg(fe, data=er)
sec20_7_nb_aic, sec20_7_nb_bic = nb0.model_info["aic"], nb0.model_info["bic"]
ll_z = zi.model_info.get("log_likelihood", zi.model_info.get("ll"))
k = len(zi.params)
sec20_7_zinb_aic, sec20_7_zinb_bic = 2 * k - 2 * ll_z, k * np.log(len(er)) - 2 * ll_z
efv = "er ~ age + C(actlim) + totchr"
# (sp.zinb takes column names only -- no C() terms -- so the marginal effects
# of the zero-inflated model with i.actlim are not computed)
nfv = sp.nbreg(efv, data=er, robust="robust")
sec20_7_nb_me = mg(sp.margins(nfv, er, variables=xe))

# %% [markdown]
# ## 20.8 — An endogenous regressor: private insurance
#
# ```stata
# poisson docvis private $xlist2 lpuhat, vce(robust)         // control function
# ivpoisson gmm docvis $xlist2 (private = income ssiratio) [, onestep multiplicative]
# ```

# %%
x2 = ["medicaid", "age", "age2", "educyr", "actlim", "totchr"]
X2 = " + ".join(x2)
sec20_8_first = sp.regress(f"private ~ {X2} + income + ssiratio", data=meps, robust="hc1")
meps["lpuhat"] = np.asarray(sec20_8_first.residuals())
sec20_8_cf = sp.poisson(f"docvis ~ private + {X2} + lpuhat", data=meps, robust="robust")
for tag, kw in [("add1", dict(method="onestep")), ("add2", {}),
                ("mult1", dict(method="onestep", errors="multiplicative")),
                ("mult2", dict(errors="multiplicative"))]:
    r = sp.ivpoisson(meps, "docvis", x=x2, endog="private", instruments=["income", "ssiratio"], **kw)
    names_iv = ["private"] + x2 + ["_cons"]
    const = next(c for c in ("_cons", "const", "Intercept") if c in r.params.index)
    src_iv = ["private"] + x2 + [const]
    globals()[f"sec20_8_{tag}"] = Fit(pd.Series(r.params[src_iv].to_numpy(), index=names_iv),
                                      pd.Series(r.std_errors[src_iv].to_numpy(), index=names_iv), nobs=int(r.nobs))
print(pd.DataFrame({t: globals()[f"sec20_8_{t}"].params for t in ["add1", "add2", "mult1", "mult2"]}).round(4))

# %%
PARITY_NOTES = {
    "sec20_6_ll_default": "Stata's default start stops at a local maximum: -12,100.19; StatsPAI and Stata "
                          "with random starts reach -11,502.69",
    "sec20_7_zinb": "weakly identified inflation term (actlim -4.2, standard error 19): a flat ridge; the "
                    "log likelihoods are equal (StatsPAI's 5e-7 higher), the Hessian differs along it",
}
