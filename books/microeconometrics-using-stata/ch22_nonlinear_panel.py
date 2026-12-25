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
# # Chapter 22 — Nonlinear Panel-Data Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 22,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch22.do`](stata/ch22.do) runs the authors'
# `mus222pannonlin.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Doctor visits in the RAND Health Insurance Experiment panel.
#
# Left out: the community-contributed `logitfe` (bias-corrected fixed
# effects), `xtheckman` (`sp.xtheckman` in StatsPAI 1.62.0, not ported yet) and
# graphs. Where StatsPAI has no robust variance for a random-effects model,
# both programs use the default one.
#
# Original code for this chapter:
# [`mus222pannonlin.do`](original/mus222pannonlin.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, mg, summ

rhie = read_data("mus218rhie")
x = ["lcoins", "ndisease", "female", "age", "lfam", "child"]
X = " + ".join(x)
sec22_3_summ = summ(rhie, ["dmdu", "med", "mdu"] + x)
rhie = rhie.sort_values(["id", "year"]).reset_index(drop=True)
lag = sp.lag(rhie, "dmdu", 1, id="id", time="year")
sec22_3_corr1 = float(np.corrcoef(rhie.dmdu[lag.notna()], lag[lag.notna()])[0, 1])


def pick(res, names, labels=None, src_se=None):
    labels = labels or names
    return Fit(pd.Series(res.params[names].to_numpy(), index=labels),
               pd.Series(res.std_errors[names].to_numpy(), index=labels), nobs=getattr(res, "nobs", None))


# %% [markdown]
# ## 22.4 — Binary outcome: pooled, population-averaged, random and fixed effects
#
# ```stata
# logit dmdu $x, vce(cluster id)
# xtlogit dmdu $x, pa corr(exch) vce(robust)
# xtlogit dmdu $x, re vce(robust)
# xtlogit dmdu $x, fe
# ```
# `sp.panel_logit(method="re")` integrates the random effect with 12
# adaptive Gauss–Hermite points (`intmethod="mvaghermite"`), as `xtlogit,
# re` does; `model_info["quadrature_check"]` is Stata's `quadchk`.

# %%
sec22_4_logit = sp.logit(f"dmdu ~ {X}", data=rhie, cluster="id")
pa = sp.gee(f"dmdu ~ {X}", data=rhie, id="id", family="binomial", corstr="exchangeable", dof_correction=False)
sec22_4_pa = pa
print(pa.summary())


re_m = sp.panel_logit(rhie, "dmdu", x, id="id", time="year", method="re", robust="robust")
print(re_m.summary())
names_re = x + ["_cons"]
sec22_4_re = pick(re_m, x + ["_cons"], names_re)
sec22_4_fe = pick(sp.panel_logit(rhie, "dmdu", x, id="id", time="year", method="fe"), ["age", "lfam", "child"])
m = rhie.copy()
for v in ["age", "lfam", "child"]:
    m[f"ave{v}"] = m.groupby("id")[v].transform("mean")
xc = x + ["aveage", "avelfam", "avechild"]
cre = sp.panel_logit(m, "dmdu", xc, id="id", time="year", method="re", robust="robust")
sec22_4_cre = pick(cre, xc + ["_cons"], xc + ["_cons"])
pa0 = sp.gee(f"dmdu ~ {X}", data=rhie, id="id", family="binomial", corstr="exchangeable", dof_correction=False,
             vce="model", scale=1)  # xtgee's model-based variance: the binomial scale is 1
sec22_4_me_pa = mg(sp.margins(pa0, rhie, variables=x))

# %% [markdown]
# ## 22.5 — Random-effects ordered logit for visit categories

# %%
o = rhie.copy()
o["cmdu"] = pd.cut(o.mdu, bins=[-1, 0, 2, 4, 6, 8, 12, np.inf], labels=False) + 1
ol = sp.meologit(o, "cmdu", x, group="id", nAGQ=12)
print(ol.summary())
names_o = x + ["/cut1", "/cut2", "/cut3", "/cut4", "/cut5", "/cut6"]
sec22_5_ologit = Fit(pd.Series(np.r_[ol.params[x].to_numpy(), np.asarray(ol.thresholds)], index=names_o),
                     pd.Series(np.r_[ol.bse[x].to_numpy(), np.asarray(ol.thresholds_se)], index=names_o),
                     nobs=len(o))
sec22_5_sigma2 = float(ol.variance_components["var(_cons)"])

# %% [markdown]
# ## 22.6 — Random-effects tobit for medical spending
#
# `sp.xttobit(rhie, "med", x, id="id", ll=0)` on spending in dollars gives
# Stata's estimates, but takes about seven minutes. The same model fitted
# for med/1000 and scaled back gives the same numbers in a fraction of that
# time.

# %%
s = rhie.assign(med1000=rhie.med / 1000)
tb = sp.xttobit(s, "med1000", x, id="id", ll=0)
names_t = [f"med_{v}" for v in x] + ["med__cons", "/_sigma_u", "/_sigma_e"]
src_t = x + ["Intercept", "sigma_u", "sigma_e"]
sec22_6_xttobit_scaled = Fit(pd.Series(1000 * tb.params[src_t].to_numpy(), index=names_t),
                             pd.Series(1000 * tb.std_errors[src_t].to_numpy(), index=names_t), nobs=len(rhie))
print(sec22_6_xttobit_scaled.params)

# %% [markdown]
# ## 22.8 — Counts: doctor visits
#
# ```stata
# xtpoisson mdu $xlist, re            // gamma random effects
# xtpoisson mdu $xlist, fe            // conditional fixed effects
# ```
# `sp.xtpoisson` is the gamma random-effects model (closed-form likelihood);
# `sp.fepois(..., vcov="iid", ssc=sp.ssc("xtpoisson"))` is the conditional
# fixed-effects Poisson with the default variance (no small-sample factor).

# %%
sec22_8_poisson = sp.poisson(f"mdu ~ {X}", data=rhie, cluster="id")
sec22_8_pa = sp.gee(f"mdu ~ {X}", data=rhie, id="id", family="poisson", corstr="unstructured", time="year",
                    dof_correction=False)
pn = sp.meglm(rhie, "mdu", x, group="id", family="poisson", nAGQ=12)
print(pn.summary())
sec22_8_sigma2 = float(pn.variance_components["var(_cons)"])
names_n = x + ["_cons"]
sec22_8_re_normal = Fit(pd.Series(pn.params[x + ["_cons"]].to_numpy(), index=names_n),
                        pd.Series(pn.bse[x + ["_cons"]].to_numpy(), index=names_n), nobs=len(rhie))
gre = sp.xtpoisson(rhie, "mdu", x, "id")
print(gre.summary())
sec22_8_re_gamma = pick(gre, x + ["_cons", "lnalpha"], [f"mdu_{v}" for v in x] + ["mdu__cons", "/_lnalpha"])
sec22_8_fe = pick(sp.fepois("mdu ~ age + lfam + child | id", data=rhie, vcov="iid", ssc=sp.ssc("xtpoisson")),
                  ["age", "lfam", "child"])
fe = sp.fepois("mdu ~ age + lfam + child | id", data=rhie, vcov={"CRV1": "id"}, ssc=sp.ssc("xtpoisson"))
sec22_8_fe_rob = pick(fe, ["age", "lfam", "child"])
sec22_8_pa_exch = sp.gee(f"mdu ~ {X}", data=rhie, id="id", family="poisson", corstr="exchangeable",
                         dof_correction=False)
sec22_8_nbpa = sp.gee(f"mdu ~ {X}", data=rhie, id="id", family="negative_binomial", link="log",
                      corstr="exchangeable", dof_correction=False)
nbre = sp.xtnbreg(data=rhie, y="mdu", x=x, entity="id", model="re")
print(nbre.summary())
sec22_8_nbre = pick(nbre, x + ["Intercept", "/ln_r", "/ln_s"], [f"mdu_{v}" for v in x] + ["mdu__cons", "/_ln_r", "/_ln_s"])

# %% [markdown]
# ## 22.9 — Quantile regression on the PSID wage panel

# %%
psid = read_data("mus208psid")
xw = ["exp", "exp2", "wks", "ed"]


def qfit(r):
    d = r.detail.set_index("variable")
    d.index = ["_cons" if i in ("const", "Intercept") else i for i in d.index]
    return Fit(d.coefficient[xw + ["_cons"]], d.se[xw + ["_cons"]], nobs=int(r.model_info["n_obs"]))


fw = "lwage ~ " + " + ".join(xw)
for q in (25, 75):
    globals()[f"sec22_9_q{q}_cl"] = qfit(sp.qreg(psid, fw, quantile=q / 100, vce="cluster", cluster="id"))
    globals()[f"sec22_9_q{q}"] = qfit(sp.qreg(psid, fw, quantile=q / 100, vce="kernel"))
psid["resid"] = np.asarray(sp.regress(fw, data=psid).residuals())
psid["alphahat_i"] = psid.groupby("id").resid.transform("mean")
sec22_9_alphahat = summ(psid, ["alphahat_i"])

# %%
PARITY_ZERO = {"sec22_9_alphahat": {"mean_alphahat_i": "se"}}     # psum writes the standard deviation there
PARITY_NOTES = {
    "sec22_4_me_pa": "scale=1: xtgee fixes the binomial scale at 1 in its model-based variance; with the default "
                     "(estimated scale) the standard errors are 2.4e-3 (relative) away",
    "sec22_8_fe_rob": "sp.fepois with ssc=sp.ssc('xtpoisson'), Stata's cluster factor; sp.ppmlhdfe's own factor gives "
                      "standard errors 1e-4 (relative) away",
    "sec22_4_re": "Stata run with tolerance(1e-10) nrtolerance(1e-12); at its default rule the constant is 0.8629898 "
                  "instead of 0.8629883",
    "sec22_4_cre": "Stata run with tolerance(1e-10) nrtolerance(1e-12); at its default rule the constant is 0.9578036 "
                   "instead of 0.9578021",
    "sec22_9_alphahat": "the mean of the individual effects is zero by construction: its difference is "
                        "divided by their standard deviation",
}
