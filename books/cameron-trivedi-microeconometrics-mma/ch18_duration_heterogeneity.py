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
# # Chapter 18 — Mixture Models and Unobserved Heterogeneity
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 18.9 (`mma18p1heterogeneity.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch18.do`](stata/ch18.do).
#
# The unemployment durations of Chapter 17 (`censor1 = 1`, reemployment in a
# full-time job): exponential and Weibull proportional-hazard models with and
# without frailty, and the Cox–Snell residuals whose Nelson–Aalen cumulative
# hazard should lie on the 45° line when the model is right (Figures
# 18.1–18.4).
#
# * exponential and Weibull: `sp.survreg`, converted to the hazard form;
# * exponential with gamma frailty: `sp.survreg(frailty="gamma")`;
# * Weibull with inverse-Gaussian frailty: `sp.survreg(dist="weibull",
#   metric="ph", frailty="invgaussian")` (StatsPAI 1.48.0; about two minutes,
#   as it tries two starting values).
#
# The book's exponential model with inverse-Gaussian frailty is commented
# out of its program (it did not converge) and is not repeated.
#
# Original code for this chapter:
# [`mma18p1heterogeneity.do`](original/mma18p1heterogeneity.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_duration import column_summary, hazard_form, ph_parts, sts_columns
from mmafit import scalars

ema = read("ema1996.dta").rename(columns={"reprate": "RR", "disrate": "DR", "ui": "UI", "logwage": "LOGWAGE"})
ema["RRUI"], ema["DRUI"] = ema.RR * ema.UI, ema.DR * ema.UI
XLIST = ("RR DR UI RRUI DRUI LOGWAGE tenure slack abolpos explose stateur houshead married female child "
         "ychild nonwhite age schlt12 schgt12 smsa bluecoll mining constr transp trade fire services pubadmin "
         "year85 year87 year89 midatl encen wncen southatl escen wscen mountain pacific").split()
n = len(ema)
X = np.column_stack([ema[XLIST].to_numpy(float), np.ones(n)])
t, d = ema.spell.to_numpy(float), ema.censor1.to_numpy(float)


def coxsnell(prefix, H):
    """Cox-Snell residuals H(t_i) and the Nelson-Aalen cumulative hazard of
    the residuals (Stata: predict, csnell; stset resid; sts gen s;
    -ln(s), i.e. the Kaplan-Meier version the book plots)."""
    cs = pd.DataFrame({"resid": H, "fail": d})
    km = sts_columns(cs, "resid", "fail")
    globals()[f"{prefix}_csnell"] = column_summary(cs.resid)
    globals()[f"{prefix}_csnell_cumhaz"] = column_summary(-np.log(km.surv))
    return cs.resid, -np.log(km.surv)


# %% [markdown]
# ## Table 18.1 — exponential, without and with gamma heterogeneity
#
# With gamma frailty of mean 1 and variance $\theta$, the survivor function
# is $[1 + \theta H_0(t)]^{-1/\theta}$; Stata reports $\ln\theta$
# (`/ln_the`). The Cox–Snell residual of the frailty model is
# $-\ln S(t_i) = \ln(1 + \theta H_0)/\theta$ (Stata's unconditional
# prediction).

# %%
exp_aft = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="exponential", robust="robust")
ex18_9_exponential, _ = hazard_form(exp_aft, XLIST, n, weibull=False)
ex18_9_exponential_ll = exp_aft.model_info["ll_log_time"]
H0 = np.exp(X @ ex18_9_exponential.params[XLIST + ["_cons"]].to_numpy()) * t
r_exp, c_exp = coxsnell("ex18_9_exponential", H0)

gam_aft = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="exponential", robust="robust",
                     frailty="gamma")
ex18_9_exponential_gamma, _ = hazard_form(gam_aft, XLIST, n, weibull=False)
ex18_9_exponential_gamma_aux = scalars(ln_the=gam_aft.params["log(theta)"],
                                       se_ln_the=gam_aft.std_errors["log(theta)"])
ex18_9_exponential_gamma_ll = gam_aft.model_info["ll_log_time"]
th = np.exp(gam_aft.params["log(theta)"])
H0 = np.exp(X @ ex18_9_exponential_gamma.params[XLIST + ["_cons"]].to_numpy()) * t
r_gam, c_gam = coxsnell("ex18_9_exponential_gamma", np.log1p(th * H0) / th)
print(pd.DataFrame({"exponential": ex18_9_exponential.params[XLIST[:6]],
                    "exp. + gamma": ex18_9_exponential_gamma.params[XLIST[:6]]}).round(3))
print("theta =", round(th, 4), " log L:", round(ex18_9_exponential_ll, 2), round(ex18_9_exponential_gamma_ll, 2))

# %% [markdown]
# ## Table 18.2 — Weibull, without and with inverse-Gaussian heterogeneity
#
# With inverse-Gaussian frailty $S(t) = \exp\{(1 - \sqrt{1 + 2\theta
# H_0(t)})/\theta\}$, $H_0(t) = e^{x'\beta} t^p$.

# %%
wei_aft = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="weibull", robust="robust")
ex18_9_weibull, (lnp, lnp_se) = hazard_form(wei_aft, XLIST, n, weibull=True)
ex18_9_weibull_aux = scalars(ln_p=lnp, se_ln_p=lnp_se)
ex18_9_weibull_ll = wei_aft.model_info["ll_log_time"]
p = np.exp(lnp)
H0 = np.exp(X @ ex18_9_weibull.params[XLIST + ["_cons"]].to_numpy()) * t ** p
r_wei, c_wei = coxsnell("ex18_9_weibull", H0)

wig = sp.survreg(data=ema, duration="spell", event="censor1", x=XLIST, dist="weibull", metric="ph",
                  frailty="invgaussian", robust="robust")
ex18_9_weibull_ig, ex18_9_weibull_ig_aux = ph_parts(wig, XLIST, n)
ex18_9_weibull_ig_ll = wig.model_info["ll_log_time"]
bw = wig.params[XLIST + ["_cons"]].to_numpy()
lnp_ig, lnth_ig = wig.params["ln_p"], wig.params["log(theta)"]
H0 = np.exp(X @ bw) * t ** np.exp(lnp_ig)
r_wig, c_wig = coxsnell("ex18_9_weibull_ig", (np.sqrt(1 + 2 * np.exp(lnth_ig) * H0) - 1) / np.exp(lnth_ig))
print(pd.DataFrame({"Weibull + IG": ex18_9_weibull_ig.params[XLIST[:6]],
                    "Weibull": ex18_9_weibull.params[XLIST[:6]]}).round(3))
print("ln p:", round(lnp_ig, 4), round(lnp, 4), " ln theta:", round(lnth_ig, 4),
      " log L:", round(ex18_9_weibull_ig_ll, 2), round(ex18_9_weibull_ll, 2))

# %% [markdown]
# ## Figures 18.1–18.4 — Cox–Snell residual plots

# %%
import matplotlib.pyplot as plt

fig, axes = plt.subplots(2, 2, figsize=(9, 8))
for ax, (lab, r, c) in zip(axes.ravel(), [("exponential", r_exp, c_exp), ("exponential, gamma", r_gam, c_gam),
                                          ("Weibull", r_wei, c_wei), ("Weibull, inverse Gaussian", r_wig, c_wig)]):
    o = np.argsort(r.to_numpy())
    ax.step(r.to_numpy()[o], c.to_numpy()[o], where="post")
    ax.plot([0, r.max()], [0, r.max()], "k--", lw=0.8)
    ax.set_title(lab)
    ax.set_xlabel("Cox-Snell residual")
plt.tight_layout()
