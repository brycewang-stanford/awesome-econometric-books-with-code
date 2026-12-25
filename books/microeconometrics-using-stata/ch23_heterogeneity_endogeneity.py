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
# # Chapter 23 — Parametric Models for Heterogeneity and Endogeneity
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 23,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch23.do`](stata/ch23.do) runs the comparable parts of the
# authors' `mus223endoghet.do`; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# Left out: finite mixtures of gamma, multinomial logit, tobit, negative
# binomial and Weibull classes (`sp.fmm` covers Gaussian, logit and Poisson),
# `sem` / `gsem` structural equation models (`sp.sem` is a spatial error
# model) and `eprobit`.
#
# Original code for this chapter:
# [`mus223endoghet.do`](original/mus223endoghet.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv
from musfit import Fit, summ

mep = read_data("mus203mepsmedexp")
mep = mep[mep.totexp > 0]
sec23_2_summ = summ(mep, ["totexp", "totchr", "age", "female", "educyr", "private", "hvgg"])

# %% [markdown]
# ## 23.2 — Gamma GLM with a log link
#
# ```stata
# glm totexp totchr age female educyr private hvgg, family(gamma) link(log) vce(robust)
# ```

# %%
f1 = "totexp ~ totchr + age + female + educyr + private + hvgg"
gr = sp.glm(f1, data=mep, family="gamma", link="log", robust="robust")
print(gr.summary())
sec23_2_gamma_rob = gr
# Stata's glm evaluates the gamma log likelihood at dispersion 1
sec23_2_aic = 2 * len(gr.params) - 2 * float(gr.model_info["ll_dispersion1"])
sec23_2_gamma_oim = sp.glm(f1, data=mep, family="gamma", link="log")
f2 = "totexp ~ suppins + phylim + actlim + totchr + age + female + income"
sec23_2_gamma2 = sp.glm(f2, data=mep, family="gamma", link="log", robust="robust")
sec23_2_lnormal = sp.glm(f2.replace("totexp", "ltotexp"), data=mep, family="gaussian", robust="robust")

# %% [markdown]
# ## 23.3 — Two-class mixtures of logits and Poissons

# %%
hrs = read_data("mus217hrs")
xl = ["hstatusg", "hhincome", "educyear", "married"]
fl = "ins ~ " + " + ".join(xl)
sec23_3_logit = sp.logit(fl, data=hrs)
# a logit mixture with one binary outcome per person is barely identified and
# has many local maxima (the book's command stops at log likelihood -1,991.8),
# so 50 random starts instead of the default 10. At the highest maximum found,
# hstatusg and the constant of class 1 run off together, so their values and
# standard errors have no meaning
fm = sp.fmm(fl, data=hrs, k=2, family="logit", vce="robust", seed=1, n_starts=50)
print(fm.summary())


def mix_fit(m, terms, depvar):
    """Stata's e(b) order: membership, then each term for class 1 and 2."""
    src = ["2.Class:_cons"] + [f"{depvar}:{c}.Class#{t}" for t in terms for c in (1, 2)]
    lab = [f"t{j}" for j in range(len(src))]
    return Fit(pd.Series(m.params[src].to_numpy(), index=lab), pd.Series(m.std_errors[src].to_numpy(), index=lab),
               nobs=m.n_obs)


sec23_3_fmmlogit = mix_fit(fm, xl + ["_cons"], "ins")
sec23_3_fmmlogit_ll = fm.loglik
docv = read_data("mus220mepsdocvis")
fp = sp.fmm("docvis ~ totchr", data=docv, k=2, family="poisson", vce="robust", seed=10101)
sec23_3_fmmpois1 = mix_fit(fp, ["totchr", "_cons"], "docvis")
sec23_3_fmmpois1_ll = fp.loglik

# %% [markdown]
# ## 23.7 — Mixed-effects Poisson with a random slope
#
# Pharmacy visits nested in communes. The book uses Stata's default
# mean–variance quadrature. With a random slope `sp.mepoisson` offers only
# the Laplace approximation (`nAGQ=1`), so both programs use it
# (`intmethod(laplace) difficult` in Stata).

# %%
v = read_data("mus206vlss")
v = v[v.lnhhexp.notna() & ~((v.lnhhexp > 2.579681) & (v.lnhhexp < 2.579683))]
sec23_7_summ = summ(v, ["pharvis", "lnhhexp", "illness", "commune"])
sec23_7_poisson = sp.poisson("pharvis ~ lnhhexp + illness", data=v, cluster="commune")
mm = sp.mepoisson(v, "pharvis", ["lnhhexp", "illness"], group="commune", x_random=["illness"], nAGQ=1,
                  cov_type="diagonal")
print(mm.summary())
names_m = ["lnhhexp", "illness", "_cons"]
sec23_7_mep = Fit(pd.Series(mm.params[names_m].to_numpy(), index=names_m),
                  pd.Series(mm.bse[names_m].to_numpy(), index=names_m), nobs=len(v))
vc = mm.variance_components
sec23_7_mep_var_slope = float(next(val for k, val in vc.items() if "illness" in k and "cov" not in k.lower()))
sec23_7_mep_var_cons = float(next(val for k, val in vc.items() if "_cons" in k and "cov" not in k.lower()))
sec23_7_mep_ll = float(mm.log_likelihood)

# %% [markdown]
# ## 23.8 — Simultaneous equations: 2SLS and 3SLS
#
# The design of Chapter 7.

# %%
s = pd.read_csv(sim_csv("ch07_simeq", 1000, {"e1": "normal", "e2": "normal", "f1": "normal", "f2": "normal"}, 10108))
s["u1"] = s.e1
s["u2"] = 0.7 * s.e1 + np.sqrt(1 - 0.7 ** 2) * s.e2
s["x1"] = s.f1
s["x2"] = 0.3 * s.f1 + np.sqrt(1 - 0.3 ** 2) * s.f2
s["y1"] = (1 / (1 - 0.25)) * (s.x1 + (s.x2 + s.u2) + s.u1)
s["y2"] = 0.25 * s.y1 + s.x2 + s.u2
sec23_8_2sls = sp.iv("y1 ~ x1 + (y2 ~ x2)", data=s, small=False)
r3 = sp.three_sls({"y1": ("y1", ["x1"], ["y2"]), "y2": ("y2", ["x2"], ["y1"])}, s, instruments=["x1", "x2"])
b, se = np.asarray(r3.params_all), np.asarray(r3.se_all)
sec23_8_3sls_y1 = Fit(pd.Series(b[[2, 1, 0]], index=["y2", "x1", "_cons"]),
                      pd.Series(se[[2, 1, 0]], index=["y2", "x1", "_cons"]), nobs=len(s))
sec23_8_3sls_y2 = Fit(pd.Series(b[[5, 4, 3]], index=["y1", "x2", "_cons"]),
                      pd.Series(se[[5, 4, 3]], index=["y1", "x2", "_cons"]), nobs=len(s))

# %%
PARITY_OBJECTIVE = {"sec23_3_fmmlogit": "sec23_3_fmmlogit_ll"}
_TIGHT = "Stata's glm run with ltolerance(1e-14) tolerance(1e-12); at its default tolerance "
PARITY_NOTES = {
    "sec23_2_aic": "computed from model_info['ll_dispersion1'], Stata's gamma log likelihood at dispersion 1 (57,794); "
                   "diagnostics['AIC'] uses the estimated dispersion (57,771)",
    "sec23_2_gamma_rob": _TIGHT + "age is 0.00566961 instead of 0.00566960",
    "sec23_2_gamma_oim": _TIGHT + "the standard error of age is 0.00479985 instead of 0.00479793",
    "sec23_3_fmmlogit": "a binary-outcome mixture with one observation per person is barely identified: at the highest "
                        "maximum found, hstatusg and the constant of class 1 run off together",
    "sec23_3_fmmlogit_ll": "the highest of several starts in both programs (Stata: random starts and, as one extra "
                           "start, StatsPAI's point; see stata/ch23.do); the book's command stops at -1,991.8",
}
