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
# # Chapter 21 — Duration Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 21,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch21.do`](stata/ch21.do) runs the authors'
# `mus221duration.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Unemployment spells of McCall's (1996) displaced workers.
#
# Left out: graphs, `stdescribe` / `stvary`, `margins` after `streg`, and
# the model with a randomly generated time-varying regressor.
#
# Original code for this chapter:
# [`mus221duration.do`](original/mus221duration.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import gamma as gamma_fn
from mus_data import read_data
from musfit import Fit, mg, summ

mc = read_data("mus221mccall")
sec21_2_summ = summ(mc, ["spell", "censor1", "ui", "logwage"])

# %% [markdown]
# ## 21.3 — Kaplan–Meier

# %%
km = sp.kaplan_meier(mc, "spell", "censor1")
tab = km.survival_table.set_index("time")
for t in range(1, 11):
    globals()[f"sec21_3_s{t}"] = float(tab.survival[t])
    globals()[f"sec21_3_se{t}"] = float(tab.std_err[t])
print(tab.head(10))
kmg = sp.kaplan_meier(mc, "spell", "censor1", group="ui")
med = kmg.median_survival
sec21_3_med0, sec21_3_med1 = float(med["0.0"]), float(med["1.0"])

# %% [markdown]
# ## 21.5 — Cox regression and the proportional-hazards test
#
# Stata's `stcox` breaks ties with Breslow's method: `ties="breslow"`.

# %%
cox = sp.cox("spell ~ ui + logwage", data=mc, event="censor1", hazard_ratio=False, robust="robust", ties="breslow",
             ssc="stata")
print(cox.summary())
sec21_5_cox = Fit(cox.params, cox.std_errors)
# estat phtest: time itself, the Grambsch-Therneau approximation
ph = cox.ph_test(transform="identity", method="approx")
print(ph)
ph = ph.set_index("variable")
sec21_5_ph_ui, sec21_5_ph_logwage = float(ph.chi2["ui"]), float(ph.chi2["logwage"])
sec21_5_ph_global = float(ph.chi2["GLOBAL"])
cox0 = sp.cox("spell ~ ui + logwage", data=mc, event="censor1", hazard_ratio=False, ties="breslow")
ph0 = cox0.ph_test(transform="identity", method="approx").set_index("variable")
sec21_5_phoim_ui, sec21_5_phoim_logwage = float(ph0.chi2["ui"]), float(ph0.chi2["logwage"])
sec21_5_phoim_global = float(ph0.chi2["GLOBAL"])

# %% [markdown]
# ## 21.6 — Competing risks (Fine and Gray)

# %%
cr = mc.assign(event=np.where(mc.censor1 == 1, 1, np.where((mc.censor2 == 1) | (mc.censor3 == 1), 2, 0)))
fg = sp.finegray(cr, "spell", "event", ["ui", "logwage"], small_sample=True)
print(fg.summary())
sec21_6_crr = Fit(pd.Series(np.asarray(fg.params), index=["ui", "logwage"]),
                  pd.Series(np.asarray(fg.std_errors), index=["ui", "logwage"]), nobs=fg.n_obs)

# %% [markdown]
# ## 21.7 — Parametric models
#
# `sp.survreg` fits the accelerated-failure-time form (Stata's `time`). For
# the Weibull, the proportional-hazards coefficients are −β/σ with
# ln p = −ln σ; their standard errors come from the delta method. The
# Gompertz model is proportional hazards already (`dist="gompertz"`), and
# `frailty="invgaussian", metric="ph"` gives the Weibull with
# inverse-Gaussian frailty in Stata's metric:
# ```stata
# streg ui logwage, dist(gompertz) nohr vce(robust)
# streg ui logwage, dist(weibull) frailty(invgau) nohr vce(robust)
# ```

# %%
X = ["ui", "logwage"]


def surv(dist, robust="robust", **kw):
    return sp.survreg("spell ~ ui + logwage", data=mc, event="censor1", dist=dist, robust=robust, **kw)


def aft(m, ancillary=None):
    """Coefficients and (optionally) the ancillary parameter under Stata's names."""
    b, V = m.params, np.asarray(m.vcov() if callable(m.vcov) else m.vcov)
    names = [f"_t_{v}" for v in X + ["_cons"]]
    est = list(b[X + ["_cons"]])
    se = list(m.std_errors[X + ["_cons"]])
    if ancillary:
        label, sign = ancillary
        key = next(t for t in b.index if "sigma" in t)
        names.append(label)
        est.append(sign * b[key])
        se.append(m.std_errors[key])
    return Fit(pd.Series(est, index=names), pd.Series(se, index=names), nobs=len(mc))


def weibull_ph(m):
    b = m.params
    V = np.asarray(m.vcov() if callable(m.vcov) else m.vcov)
    order = list(b.index)
    theta = b.to_numpy()
    k = order.index(next(t for t in order if "sigma" in t))

    def ph(t):
        s = np.exp(t[k])
        return np.r_[[-t[order.index(v)] / s for v in X + ["_cons"]], -t[k]]

    J = np.column_stack([(ph(theta + h) - ph(theta - h)) / (2 * h.sum()) for h in np.eye(len(theta)) * 1e-6])
    names = [f"_t_{v}" for v in X + ["_cons"]] + ["/ln_p"]
    return Fit(pd.Series(ph(theta), index=names), pd.Series(np.sqrt(np.diag(J @ V @ J.T)), index=names),
               nobs=len(mc))


wb = surv("weibull")
print(wb.summary())
sec21_7_weibull_ph = weibull_ph(wb)
sec21_7_weibull_aft = aft(wb, ("/ln_p", -1))
sec21_7_weibull_oim = weibull_ph(surv("weibull", robust="nonrobust"))
ex = surv("exponential")
sec21_7_expon = Fit(-ex.params[X + ["_cons"]], ex.std_errors[X + ["_cons"]], nobs=len(mc))
sec21_7_expon_aft = Fit(ex.params[X + ["_cons"]], ex.std_errors[X + ["_cons"]], nobs=len(mc))
ll_ = surv("loglogistic")
sec21_7_loglogistic = aft(ll_, ("/lngamma", 1))
ln_ = surv("lognormal")
sec21_7_lognormal = aft(ln_, ("/lnsigma", 1))
sigma = float(np.exp(wb.params["log(sigma)"]))
mu = np.exp(wb.params["_cons"] + wb.params["ui"] * mc.ui + wb.params["logwage"] * mc.logwage)
sec21_7_mu = summ(pd.DataFrame({"muspell": gamma_fn(1 + sigma) * mu}), ["muspell"])
for nm, m in [("exponential", ex), ("weibull", wb), ("loglogistic", ll_), ("lognormal", ln_)]:
    globals()[f"sec21_7_aic_{nm}"] = float(-2 * m.model_info["ll_log_time"] + 2 * len(m.params))
# streg ui logwage, dist(gompertz) nohr vce(robust): proportional hazards with the ancillary gamma
gz = surv("gompertz")
sec21_7_gompertz = Fit(pd.Series(np.r_[gz.params[X + ["_cons"]].to_numpy(), gz.params["gamma"]],
                                 index=[f"_t_{v}" for v in X + ["_cons"]] + ["/gamma"]),
                       pd.Series(np.r_[gz.std_errors[X + ["_cons"]].to_numpy(), gz.std_errors["gamma"]],
                                 index=[f"_t_{v}" for v in X + ["_cons"]] + ["/gamma"]), nobs=len(mc))
# streg ui logwage, dist(weibull) frailty(invgau) nohr vce(robust)
ig = surv("weibull", frailty="invgaussian", metric="ph")
src_ig = X + ["_cons", "ln_p", "log(theta)"]
names_ig = [f"_t_{v}" for v in X + ["_cons"]] + ["/ln_p", "/lntheta"]
sec21_7_weibull_ig = Fit(pd.Series(ig.params[src_ig].to_numpy(), index=names_ig),
                         pd.Series(ig.std_errors[src_ig].to_numpy(), index=names_ig), nobs=len(mc))
fr = surv("lognormal", frailty="gamma")
print(fr.summary())
names_f = ["_t_ui", "_t_logwage", "_t__cons", "/lnsigma", "/lntheta"]
sig_k = next(t for t in fr.params.index if "sigma" in t)
th_k = next(t for t in fr.params.index if "theta" in t)
src_f = ["ui", "logwage", "_cons", sig_k, th_k]
sec21_7_frailty = Fit(pd.Series(fr.params[src_f].to_numpy(), index=names_f),
                      pd.Series(fr.std_errors[src_f].to_numpy(), index=names_f), nobs=len(mc))

# %% [markdown]
# ## 21.8 — Discrete-time hazard models
#
# One record per spell-week (`stsplit, every(1)`): the outcome is 1 in the
# week the person finds a job.

# %%
mc2 = mc.assign(id=np.arange(1, len(mc) + 1))
rec = mc2.loc[mc2.index.repeat(mc2.spell.astype(int))].reset_index(drop=True)
rec["t"] = rec.groupby("id").cumcount().astype(float)
rec["stop"] = rec.t + 1
rec["demploy"] = ((rec.stop == rec.spell) & (rec.censor1 == 1)).astype(float)
cx = sp.cox("stop ~ ui + logwage", data=rec, event="demploy", start="t", hazard_ratio=False, cluster="id",
            ties="breslow", ssc="stata")
sec21_8_cox = Fit(cx.params, cx.std_errors)
sec21_8_logit_quad = sp.logit("demploy ~ ui + logwage + t + I(t**2)", data=rec, cluster="id")
cl = sp.cloglog("demploy ~ ui + logwage + C(t)", data=rec, cluster="id")
sec21_8_cloglog = Fit(cl.params[X], cl.std_errors[X], nobs=int(cl.nobs))
lg = sp.logit("demploy ~ ui + logwage + C(t)", data=rec, cluster="id")
sec21_8_logit = Fit(lg.params[X], lg.std_errors[X], nobs=int(lg.nobs))
used = rec.groupby("t").demploy.transform("sum") > 0       # weeks that predict failure perfectly drop out
for tag, fn in [("cloglog", sp.cloglog), ("logit", sp.logit)]:
    # margins, dydx(1.ui logwage) with a single factor level is a derivative
    m = fn("demploy ~ ui + logwage + C(t)", data=rec[used], cluster="id")
    globals()[f"sec21_8_{tag}_me"] = mg(sp.margins(m, rec[used], variables=["ui", "logwage"]))
print(pd.DataFrame({"cloglog": sec21_8_cloglog.params, "logit": sec21_8_logit.params}))
