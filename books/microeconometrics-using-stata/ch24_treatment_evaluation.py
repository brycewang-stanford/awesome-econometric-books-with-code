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
# # Chapter 24 — Treatment Evaluation
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 24,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch24.do`](stata/ch24.do) runs the authors' `mus224treat.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. The Oregon Health
# Insurance Experiment.
#
# Left out: the `pscore`/`atts` tables, `tebalance`, `poparms`, the
# multivalued-treatment (Medicare) examples — StatsPAI's `teffects`
# estimators take a binary treatment — quantile treatment effects and
# graphs.
#
# Original code for this chapter: [`mus224treat.do`](original/mus224treat.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, summ

# %% [markdown]
# ## 24.2 — Power for a difference of means

# %%
sec24_2_power = sp.power("twomeans", n=100, effect_size=3, sigma=6).power
sec24_2_n = sp.power("twomeans", n=None, effect_size=3, sigma=6, power_target=0.9).n
print(f"power with N = 100: {sec24_2_power:.4f}; N for power 0.9: {sec24_2_n}")

# %% [markdown]
# ## 24.4 — Intention-to-treat: winning the Medicaid lottery

# %%
d = read_data("mus224ohiesmallrecode")
wave = [c for c in d.columns if c.startswith("dlotdraw")] + [c for c in d.columns if c.startswith("dsurvdraw")]
z = ["dhhsize2", "dhhsize3"] + wave
x = ["dsmoke", "hhinc", "deduc2", "deduc3", "deduc4", "demploy2", "demploy3", "demploy4"]
sec24_4_summ = summ(d, ["oop", "dowe", "ervisits", "lottery", "medicaid", "dhhsize2", "dhhsize3"])
fz = "lottery ~ " + " + ".join(z)
sec24_4_first = sp.regress(fz, data=d, cluster="household_id")
t = sp.ttest(d.dropna(subset=["oop", "lottery"]), y="oop", by="lottery", unequal=True)
sec24_4_ttest = float(t.statistic)


def keep(m, names):
    src = [next(c for c in ("Intercept", "_cons", "const") if c in m.params.index) if n == "_cons" else n
           for n in names]
    return Fit(pd.Series(m.params[src].to_numpy(), index=names), pd.Series(m.std_errors[src].to_numpy(), index=names),
               nobs=int(m.nobs))


sec24_4_diff_rob = keep(sp.regress("oop ~ lottery", data=d, robust="hc1"), ["lottery", "_cons"])
sec24_4_diff_clu = keep(sp.regress("oop ~ lottery", data=d, cluster="household_id"), ["lottery", "_cons"])
for tag, cols in [("zlist", z), ("xlist", x), ("both", z + x)]:
    m = sp.regress("oop ~ lottery + " + " + ".join(cols), data=d, cluster="household_id")
    globals()[f"sec24_4_{tag}"] = keep(m, ["lottery"])
    if tag == "both":
        sec24_4_testz = sp.test(m, " ".join(z))["statistic"]
        sec24_4_testx = sp.test(m, " ".join(x))["statistic"]
        print(m.summary())

# %% [markdown]
# ## 24.6 — Regression adjustment, IPW, AIPW, IPWRA and matching
#
# ```stata
# teffects ra (oop $xlist $zlist) (lottery)
# teffects ipw (oop) (lottery $zlist), vce(cluster household_id)
# teffects aipw (oop $xlist) (lottery $zlist)
# teffects ipwra (oop $xlist $zlist) (lottery $zlist)
# teffects psmatch (oop) (lottery $zlist)
# ```
# `sp.g_computation(by_arm=True, se_method="analytic")` is `teffects ra`
# (and, with `ps_covariates`, `ipwra`). It has no cluster option, so the
# do-file uses the default (robust) standard errors where the book clusters
# on the household, except for IPW, where `sp.ipw` clusters.

# %%
s = d.dropna(subset=["oop", "lottery"] + x + z)


def ate_fit(r, po=None):
    """ATE and the control-arm potential-outcome mean."""
    names, b, se = ["ATE", "POM0"], [r.estimate, r.model_info["pomean0"]], [r.se, r.model_info["pomean0_se"]]
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names))


ra = sp.g_computation(s, "oop", "lottery", x + z, by_arm=True, se_method="analytic")
print(ra.summary())
sec24_6_ra = ate_fit(ra)
sec24_6_po0 = ra.model_info["pomean0"]
sec24_6_po0_se = ra.model_info["pomean0_se"]
ra_att = sp.g_computation(s, "oop", "lottery", x + z, estimand="ATT", by_arm=True, se_method="analytic")
sec24_6_ra_att = ate_fit(ra_att)

si = d.dropna(subset=["oop", "lottery", "household_id"] + z)
ipw = sp.ipw(si, "oop", "lottery", z, se_method="sandwich", cluster="household_id")
pom0_i = ipw.model_info.get("pomean0")
sec24_6_ipw = Fit(pd.Series({"ATE": ipw.estimate}), pd.Series({"ATE": ipw.se}))
lz = sp.logit("lottery ~ " + " + ".join(z), data=d, cluster="household_id")
lz_d = d.assign(lothat=np.asarray(lz.predict(d)))
sec24_6_lothat = summ(lz_d.dropna(subset=["lothat"]), ["lothat"])
sa = d.dropna(subset=["oop", "lottery"] + x + z)
# the outcome model uses xlist and the treatment model zlist: sp.aipw takes one
# covariate list, so the logit propensity score from zlist is passed in
ps = np.asarray(sp.logit("lottery ~ " + " + ".join(z), data=sa).predict(sa))
aipw = sp.aipw(sa.assign(ps=ps), "oop", "lottery", x, cross_fit=False, trim=0, propensity="ps")
print(aipw.summary())
sec24_6_aipw = Fit(pd.Series({"ATE": aipw.estimate}), pd.Series({"ATE": aipw.se}))
wr = sp.g_computation(sa, "oop", "lottery", x + z, by_arm=True, ps_covariates=z, se_method="analytic")
sec24_6_ipwra = Fit(pd.Series({"ATE": wr.estimate}), pd.Series({"ATE": wr.se}))
pm = sp.match(si, y="oop", treat="lottery", covariates=z, method="psm", estimand="ATE")
print(pm.summary())
# teffects psmatch reports Abadie-Imbens standard errors: nearest-neighbour
# matching on the fitted propensity score with method="nnmatch"
ps2 = np.asarray(sp.logit("lottery ~ " + " + ".join(z), data=si).predict(si))
pm2 = sp.match(si.assign(ps=ps2), y="oop", treat="lottery", covariates=["ps"], method="nnmatch",
               estimand="ATE", metric="euclidean")
sec24_6_psmatch = Fit(pd.Series({"ATE": pm2.estimate}), pd.Series({"ATE": pm2.se}))

# %% [markdown]
# Nearest-neighbour matching on the covariates, with exact matching on one
# variable: `sp.match(method="nnmatch", exact=...)` with Stata's metrics.
#
# ```stata
# generate dhhbig = dhhsize2 + dhhsize3
# teffects nnmatch (oop $wave) (lottery), ematch(dhhbig) metric(mahalanobis)
# teffects nnmatch (oop $zlist) (lottery), ematch(female_list) metric(euclidean)
# ```

# %%
d["dhhbig"] = d.dhhsize2 + d.dhhsize3
for tag, cov, ex, metric in [("mahal", wave, "dhhbig", "mahalanobis"), ("euclid", z, "female_list", "euclidean")]:
    sm = d.dropna(subset=["oop", "lottery", ex] + cov)
    nn = sp.match(sm, y="oop", treat="lottery", covariates=cov, method="nnmatch", estimand="ATE", metric=metric,
                  exact=[ex])
    globals()[f"sec24_6_nnm_{tag}"] = Fit(pd.Series({"ATE": nn.estimate}), pd.Series({"ATE": nn.se}), nobs=len(sm))
print(sec24_6_nnm_mahal.params, sec24_6_nnm_euclid.params)

# %%
PARITY_NOTES = {
    "sec24_6_aipw": "the estimate is identical; the standard error treats the passed propensity score as "
                    "known (3e-4 apart): sp.aipw cannot give the treatment model its own covariates",
}
