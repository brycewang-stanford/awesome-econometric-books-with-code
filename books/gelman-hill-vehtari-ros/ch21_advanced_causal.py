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
# # Chapter 21 — More advanced topics in causal inference
#
# Gelman, Hill & Vehtari, *Regression and Other Stories* (2020), Chapter 21,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch21.do`](stata/ch21.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `stan_glm(watched ~ encouraged)`, `stan_glm(postlet ~ encouraged)` (intent-to-treat) | `sp.regress` | `regress` |
# | Wald estimate `coef(itt_zy)/coef(itt_zt)` | ratio of the two coefficients | the same |
# | two-stage least squares by hand (`watched_hat`), or `brms`/`ivreg` | `sp.ivreg("postlet ~ (watched ~ encouraged)")` | `ivregress 2sls postlet (watched = encouraged)` |
# | with `prelet + as.factor(site) + setting` | `sp.ivreg(... + C(site) + ...)` | `ivregress 2sls ... i.site ...` |
# | `stan_glm(read92 ~ eligible + rule2, subset=abs(rule2) < 5)` (Chile schools, regression discontinuity) | `sp.regress` | `regress ... if abs(rule2) < 5` |
# | `ivreg(diff_read92 ~ p90 \| eligible, subset=abs(rule2) < 5)` | `sp.ivreg` | `ivregress 2sls` |
#
# **How the book's numbers compare.** The book's two-stage fit by hand
# (`stan_glm` on the fitted values) gives the 2SLS point estimate but not
# its standard error; the book says so and uses the IV fit for inference.
# Both programs compute 2SLS directly here; the standard errors use σ̂²
# with divisor n − k (Stata's `small` option, which `AER::ivreg` uses as
# well).
#
# **Not covered:** the bypass-surgery example (data only in the `rosdata`
# package's `.rda` file, no code), the `brms` joint model of the Chile
# example (Bayesian IV with correlated errors) and plots.
#
# Original code for this chapter:
# [`sesame.Rmd`](original/Sesame/sesame.Rmd),
# [`chile_schools.Rmd`](original/ChileSchools/chile_schools.Rmd)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

from ros_data import read
from rosfit import Fit, vec

sesame = read("sesame")
chile = read("chile")
chile["z_read88"] = (chile["read88"] - chile["read88"].mean()) / chile["read88"].std()
chile["z_math88"] = (chile["math88"] - chile["math88"].mean()) / chile["math88"].std()
chile["diff_read92"] = chile["read92"] - chile["read88"]
near = chile[chile["rule2"].abs() < 5]

# %% [markdown]
# Sesame Street: encouragement to watch as an instrument for regular watching.

# %%
sec21_1_itt_watched = sp.regress("watched ~ encouraged", data=sesame)
sec21_2_itt_postlet = sp.regress("postlet ~ encouraged", data=sesame)
sec21_3_wald = vec({"wald": sec21_2_itt_postlet.params["encouraged"] / sec21_1_itt_watched.params["encouraged"]})
sec21_4_iv = sp.ivreg("postlet ~ (watched ~ encouraged)", data=sesame)
iv5 = sp.ivreg("postlet ~ C(site) + prelet + setting + (watched ~ encouraged)", data=sesame)
# Stata lists the endogenous regressor first: the same terms in that order
order = ["watched"] + [t for t in iv5.params.index if t != "watched"]
sec21_5_iv_covariates = Fit(iv5.params[order], iv5.std_errors[order], int(iv5.nobs))
iv5.summary()

# %% [markdown]
# Chile schools: the 1992 reading score on eligibility for the P-900
# programme, which was assigned by a threshold on the 1988 scores
# (`rule2` is the running variable, centred at the cut-off).

# %%
sec21_6_chile_all = sp.regress("read92 ~ eligible + rule2", data=chile)
sec21_7_chile_near = sp.regress("read92 ~ eligible + rule2", data=near)
sec21_8_chile_near_inter = sp.regress("read92 ~ eligible + rule2 + eligible:rule2", data=near)
sec21_9_chile_pretest_all = sp.regress("read92 ~ eligible + rule2 + read88 + math88", data=chile)
sec21_10_chile_pretest_near = sp.regress("read92 ~ eligible + rule2 + read88 + math88", data=near)
sec21_11_chile_z_inter = sp.regress("read92 ~ eligible + rule2 + z_read88 + z_math88 + eligible:z_read88",
                                    data=chile)
sec21_10_chile_pretest_near.summary()

# %% [markdown]
# The programme's effect on the gain in reading score, eligibility as the
# instrument for participation (`p90`), near the cut-off.

# %%
sec21_12_chile_iv = sp.ivreg("diff_read92 ~ (p90 ~ eligible)", data=near)
sec21_12_chile_iv.summary()
