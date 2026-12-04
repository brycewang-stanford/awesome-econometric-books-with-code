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
# # Chapter 10 — Endogenous Regressors and Moment-Based Estimation
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 10,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch10.do`](stata/ch10.do) runs Adkins and Hill's
# `chap10.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.iv("y ~ exog + (endog ~ instruments)", small=True)` is
# `ivregress 2sls y exog (endog = instruments), small`; without `small` the
# standard errors use N rather than N − K, as Stata's default.
# `sp.estat(..., "firststage")` and `"overid"` are `estat firststage` and
# `estat overid`.
#
# Original code for this chapter: [`chap10.do`](original/chap10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import mc_iv_csv, read_data
from poefit import Fit

mroz = read_data("mroz")
mroz = mroz[mroz.lfp == 1].copy()
mroz["lwage"] = np.log(mroz.wage)
mroz["exper2"] = mroz.exper ** 2

# %% [markdown]
# ## Examples 10.1–10.2 — OLS and IV estimates of the return to education
#
# ```stata
# reg lwage educ exper exper2
# ivregress 2sls lwage (educ=mothereduc)
# ivregress 2sls lwage (educ=mothereduc), small
# ivregress 2sls lwage (educ=mothereduc), vce(robust) small
# ```

# %%
ex10_1 = sp.regress("lwage ~ educ + exper + exper2", data=mroz)
ex10_2_ols = sp.regress("lwage ~ educ", data=mroz)
ex10_2_corr = float(mroz.educ.corr(mroz.mothereduc))
ex10_2_iv = sp.iv("lwage ~ (educ ~ mothereduc)", data=mroz, small=False)
ex10_2_iv_small = sp.iv("lwage ~ (educ ~ mothereduc)", data=mroz, small=True)
ex10_2_iv_robust = sp.iv("lwage ~ (educ ~ mothereduc)", data=mroz, small=True, robust="hc1")
print(sp.regtable(ex10_2_ols, ex10_2_iv_small, ex10_2_iv_robust, model_labels=["OLS", "IV", "IV robust"]))

# %% [markdown]
# ## Example 10.3 — Two-stage least squares by hand
#
# The second-stage coefficients are the IV estimates; its standard errors
# are not, because the residual variance uses the fitted, not the actual,
# education.

# %%
ex10_3_first = sp.regress("educ ~ mothereduc", data=mroz)
ex10_3_f = sp.test(ex10_3_first, "mothereduc")["statistic"]
mroz["educhat"] = np.asarray(ex10_3_first.predict()).astype("float32").astype(float)
ex10_3_second = sp.regress("lwage ~ educhat", data=mroz)

# %% [markdown]
# ## Examples 10.4–10.7 — Two instruments, experience, first-stage strength,
# ## overidentification and a Hausman test
#
# ```stata
# ivregress 2sls lwage exper exper2 (educ=mothereduc fathereduc), small
# estat firststage
# estat overid
# reg lwage exper exper2 educ vhat           // control-function Hausman test
# ```

# %%
fs2 = sp.regress("educ ~ mothereduc + fathereduc", data=mroz)
ex10_4_f = sp.test(fs2, "mothereduc fathereduc")["statistic"]
ex10_4_f_robust = sp.test(sp.regress("educ ~ mothereduc + fathereduc", data=mroz, robust="hc1"),
                          "mothereduc fathereduc")["statistic"]
ex10_4_iv = sp.iv("lwage ~ (educ ~ mothereduc + fathereduc)", data=mroz, small=True)
ex10_5_first = sp.regress("educ ~ exper + exper2 + mothereduc + fathereduc", data=mroz)
fiv = "lwage ~ exper + exper2 + (educ ~ mothereduc + fathereduc)"
ex10_5_iv = sp.iv(fiv, data=mroz, small=True)
ex10_5_iv_robust = sp.iv(fiv, data=mroz, small=True, robust="hc1")
fs = sp.estat(ex10_5_iv, "firststage", print_results=False)
ex10_6_partial_r2, ex10_6_f = fs["partial_r2"], fs["statistic"]
ov = sp.estat(ex10_5_iv, "overid", print_results=False)["iid_errors"]
ex10_7_sargan, ex10_7_basmann = ov["sargan"], ov["basmann"]
ex10_6_mom_f = sp.estat(sp.iv("lwage ~ exper + exper2 + (educ ~ mothereduc)", data=mroz, small=True),
                        "firststage", print_results=False)["statistic"]
print(ex10_5_iv.summary())
print(f"first stage F = {ex10_6_f:.3f} (partial R2 {ex10_6_partial_r2:.4f}); Sargan = {ex10_7_sargan:.4f}")

mroz["vhat"] = np.asarray(ex10_5_first.residuals()).astype("float32").astype(float)
ex10_7_cf = sp.regress("lwage ~ exper + exper2 + educ + vhat", data=mroz)
ex10_7_cf_robust = sp.regress("lwage ~ exper + exper2 + educ + vhat", data=mroz, robust="hc1")
iv_res = np.asarray(sp.iv("lwage ~ exper + exper2 + (educ ~ mothereduc + fathereduc)", data=mroz,
                          small=True).residuals()).astype("float32").astype(float)
aux = sp.regress("ehat ~ exper + exper2 + mothereduc + fathereduc", data=mroz.assign(ehat=iv_res))
ex10_7_nr2 = aux.nobs * aux.r2
print(f"Hausman t (vhat) = {ex10_7_cf.tvalues['vhat']:.3f}; NR2 overidentification test = {ex10_7_nr2:.4f}")

# %% [markdown]
# ## Example 10.8 — Labor supply: instrumenting the marginal tax rate and education
#
# With two endogenous regressors `estat firststage` reports the minimum
# eigenvalue statistic (Cragg–Donald).

# %%
mroz["nwifeinc"] = (mroz.faminc - mroz.wage * mroz.hours) / 1000
specs = ["educ + kidsl6 + nwifeinc + (mtr ~ exper)",
         "educ + kidsl6 + nwifeinc + (mtr ~ exper + exper2 + largecity)",
         "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc)",
         "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc + exper)"]
for k, spec in enumerate(specs, start=1):
    m = sp.iv(f"hours ~ {spec}", data=mroz, small=True)
    globals()[f"ex10_8_iv{k}"] = m
    globals()[f"ex10_8_iv{k}_mineig"] = sp.estat(m, "firststage", print_results=False)["minimum_eigenvalue"]
ex10_8_fs1_f = sp.test(sp.regress("mtr ~ exper + educ + kidsl6 + nwifeinc", data=mroz), "exper")["statistic"]
ex10_8_fs2_f = sp.test(sp.regress("mtr ~ exper + exper2 + largecity + educ + kidsl6 + nwifeinc", data=mroz),
                       "exper exper2 largecity")["statistic"]
for v in ("mtr", "educ"):
    fsr = sp.regress(f"{v} ~ mothereduc + fathereduc + exper + kidsl6 + nwifeinc", data=mroz)
    globals()[f"ex10_8_fs4_{v}_f"] = sp.test(fsr, "mothereduc fathereduc exper")["statistic"]
print(sp.regtable(ex10_8_iv1, ex10_8_iv2, ex10_8_iv3, ex10_8_iv4))

# %% [markdown]
# ## Appendix 10 — The simulated data `ch10`

# %%
c10 = read_data("ch10")
ex10b_1_ols = sp.regress("y ~ x", data=c10)
for z in ("z1", "z2", "z3", "z1 + z2"):
    globals()[f"ex10b_1_iv_{z.replace(' + ', '')}"] = sp.iv(f"y ~ (x ~ {z})", data=c10, small=True)
fsz = sp.regress("x ~ z1 + z2", data=c10)
ex10b_1_f = sp.test(fsz, "z1 z2")["statistic"]
c10["vhat"] = np.asarray(fsz.residuals()).astype("float32").astype(float)
ex10b_1_cf = sp.regress("y ~ x + vhat", data=c10)
ex10b_1_sargan2 = sp.estat(ex10b_1_iv_z1z2, "overid", print_results=False)["iid_errors"]["sargan"]
ex10b_1_sargan3 = sp.estat(sp.iv("y ~ (x ~ z1 + z2 + z3)", data=c10, small=True), "overid",
                         print_results=False)["iid_errors"]["sargan"]

# %% [markdown]
# ## Appendix 10F — Monte Carlo: weak instruments
#
# x = 0.1 (z1 + z2 + z3) + v and y = x + e with corr(e, v) = 0.8 and N = 100:
# the instruments are weak and x is strongly endogenous. 1,000 replications
# drawn once (`poe_data.mc_iv_csv`). OLS is biased and its t test rejects the
# true slope far too often; 2SLS is less biased but much more variable.

# %%
mc = pd.read_csv(mc_iv_csv())
mc["e"] = mc.a
mc["v"] = 0.8 * mc.a + np.sqrt(1 - 0.8 ** 2) * mc.b
mc["x"] = 0.1 * (mc.z1 + mc.z2 + mc.z3) + mc.v
mc["y"] = mc.x + mc.e
from scipy import stats
rows = []
for _, d in mc.groupby("rep"):
    fs = sp.regress("x ~ z1 + z2 + z3", data=d)
    ols = sp.regress("y ~ x", data=d)
    cf = sp.regress("y ~ x + vhat", data=d.assign(vhat=np.asarray(fs.residuals())))
    iv = sp.iv("y ~ (x ~ z1 + z2 + z3)", data=d, small=True)
    n = len(d)
    rows.append({"rsq": fs.r2, "F": fs.diagnostics["F-statistic"],
                 "bols": ols.params["x"], "seols": ols.std_errors["x"],
                 "rols": float(abs((ols.params["x"] - 1) / ols.std_errors["x"]) > stats.t.ppf(0.975, n - 2)),
                 "haus": float(abs(cf.tvalues["vhat"]) > stats.t.ppf(0.975, n - 3)),
                 "b2sls": iv.params["x"], "se2sls": iv.std_errors["x"],
                 "r2sls": float(abs((iv.params["x"] - 1) / iv.std_errors["x"]) > stats.t.ppf(0.975, n - 2))})
sim = pd.DataFrame(rows)
sim["mseols"], sim["mse2sls"] = (sim.bols - 1) ** 2, (sim.b2sls - 1) ** 2
for v in sim:
    globals()[f"ex10f_1_{v}"] = Fit(pd.Series({"mean": sim[v].mean()}), pd.Series({"mean": sim[v].std(ddof=1)}))
print(sim.agg(["mean", "std"]).T.round(4))
