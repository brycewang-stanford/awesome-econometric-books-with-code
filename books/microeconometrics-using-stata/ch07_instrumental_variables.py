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
# # Chapter 7 — Instrumental-Variables Regression
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 7,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch07.do`](stata/ch07.do) runs the authors' `mus207iv.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.iv("y ~ exog + (endog ~ z)", small=False)` is `ivregress` with its
# default large-sample statistics; `robust="hc1"` with `small=False` is
# `vce(robust)` (HC0 without the N/(N−K) factor, as `ivregress` reports it).
# StatsPAI lists the instrumented variable after the exogenous ones; the
# do-file reposts Stata's `e(b)` in that order (`stata/endoglast.ado`).
#
# Left out: `eregress` (no StatsPAI counterpart; in these models it equals
# 2SLS when just identified and LIML when over-identified, both of which are
# compared), the Stock–Yogo and Montiel Olea–Pflueger critical values (tables,
# not estimates), and `condivreg` / `rivtest`, which are no longer
# distributed; `weakiv`, which supersedes them, is compared instead.
#
# Original code for this chapter: [`mus207iv.do`](original/mus207iv.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv, mc_csv
from musfit import Fit, summ


# %% [markdown]
# ## 7.2 — A simultaneous-equations model (simulated)
#
# y1 = 0.25 y2 + x1 + u1 and y2 = 0.25 y1 + x2 + u2 (written in reduced form),
# corr(u1, u2) = 0.7, corr(x1, x2) = 0.3. OLS of y1 on y2 is inconsistent;
# x2 is a valid instrument for y2.
# ```stata
# regress y1 y2 x1, vce(robust)
# ivregress 2sls y1 (y2=x2) x1, vce(robust)
# reg3 (y1 y2 x1) (y2 y1 x2)
# ```

# %%
sim = pd.read_csv(sim_csv("ch07_simeq", 1000, {"e1": "normal", "e2": "normal", "f1": "normal", "f2": "normal"}, 10108))
sim["u1"] = sim.e1
sim["u2"] = 0.7 * sim.e1 + np.sqrt(1 - 0.7 ** 2) * sim.e2
sim["x1"] = sim.f1
sim["x2"] = 0.3 * sim.f1 + np.sqrt(1 - 0.3 ** 2) * sim.f2
sim["y1"] = (1 / (1 - 0.25)) * (sim.x1 + (sim.x2 + sim.u2) + sim.u1)
sim["y2"] = 0.25 * sim.y1 + sim.x2 + sim.u2
sec7_2_summ = summ(sim, ["y1", "y2", "x1", "x2", "u1", "u2"])
print(sim[["y1", "y2", "x1", "x2", "u1", "u2"]].corr().round(3))
sec7_2_ols = sp.regress("y1 ~ y2 + x1", data=sim, robust="hc1")
sec7_2_iv = sp.iv("y1 ~ x1 + (y2 ~ x2)", data=sim, robust="hc1", small=False)
print(pd.DataFrame({"OLS": sec7_2_ols.params, "2SLS": sec7_2_iv.params}).round(4))

r3 = sp.three_sls({"y1": ("y1", ["x1"], ["y2"]), "y2": ("y2", ["x2"], ["y1"])}, sim, instruments=["x1", "x2"])
b, se = pd.Series(np.asarray(r3.params_all)), pd.Series(np.asarray(r3.se_all))
# params_all: per equation the constant, the exogenous, then the endogenous regressor
sec7_2_reg3_y1 = Fit(pd.Series(b[[2, 1, 0]].to_numpy(), index=["y2", "x1", "_cons"]),
                     pd.Series(se[[2, 1, 0]].to_numpy(), index=["y2", "x1", "_cons"]), nobs=len(sim))
sec7_2_reg3_y2 = Fit(pd.Series(b[[5, 4, 3]].to_numpy(), index=["y1", "x2", "_cons"]),
                     pd.Series(se[[5, 4, 3]].to_numpy(), index=["y1", "x2", "_cons"]), nobs=len(sim))
print(r3.summary())

# %% [markdown]
# ## 7.4 — IV example: drug expenditure and employer- or union-provided insurance
#
# ```stata
# ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
# ivregress 2sls  $ivmodel, vce(robust)              // ssiratio multlc
# ivregress gmm   $ivmodel, wmatrix(robust)
# ivregress gmm   $ivmodel, wmatrix(robust) igmm
# ivregress gmm   $ivmodel, wmatrix(cluster age)
# ivregress 2sls  $ivmodel
# ```

# %%
meps = read_data("mus207mepspresdrugs")
x2list = ["totchr", "age", "female", "blhisp", "linc"]
X2 = " + ".join(x2list)
sec7_4_summ = summ(meps, ["ldrugexp", "hi_empunion"] + x2list)
sec7_4_summ_iv = summ(meps[meps.linc.notna()], ["ssiratio", "lowincome", "multlc", "firmsz"])

sec7_4_iv = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio)", data=meps, robust="hc1", small=False)
print(sec7_4_iv.summary())
ivmodel = f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio + multlc)"
sec7_4_2sls = sp.iv(ivmodel, data=meps, robust="hc1", small=False)
sec7_4_gmm_het = sp.iv(ivmodel, data=meps, method="gmm", robust="hc1", small=False)
sec7_4_gmm_clu = sp.iv(ivmodel, data=meps, method="gmm", cluster="age", small=False)
sec7_4_2sls_def = sp.iv(ivmodel, data=meps, small=False)

# Iterated GMM (igmm): sp.gmm on the IV moments Z'(y - Xb), starting from the
# 2SLS weight matrix and iterating the robust one to convergence.
est = meps.dropna(subset=["ldrugexp", "hi_empunion", "ssiratio", "multlc"] + x2list)
n = len(est)
Xg = np.column_stack([est[x2list + ["hi_empunion"]].to_numpy(), np.ones(n)])
Zg = np.column_stack([est[x2list + ["ssiratio", "multlc"]].to_numpy(), np.ones(n)])
yg = est.ldrugexp.to_numpy()
sec7_4_gmm_igmm = sp.gmm(lambda th, _d: Zg * (yg - Xg @ th)[:, None], np.zeros(Xg.shape[1]),
                         W=np.linalg.inv(Zg.T @ Zg / n), method="iterative", tol=1e-12,
                         jacobian=lambda th, _d: -Zg.T @ Xg / n, small=False,
                         param_names=x2list + ["hi_empunion", "_cons"])
print(pd.DataFrame({m: r.params for m, r in [("2SLS", sec7_4_2sls), ("GMM_het", sec7_4_gmm_het),
                                              ("GMM_clu", sec7_4_gmm_clu)]}).round(5))

# %% [markdown]
# ### Endogeneity and over-identification tests
#
# ```stata
# regress ldrugexp hi_empunion $x2list, vce(robust)
# ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
# estat endogenous
# regress ldrugexp hi_empunion $x2list v1hat, vce(robust)   // control function
# ivregress gmm ldrugexp (hi_empunion = ssiratio multlc) $x2list, wmatrix(robust)
# estat overid
# ```

# %%
sec7_4_ols = sp.regress(f"ldrugexp ~ hi_empunion + {X2}", data=meps, robust="hc1")
d = sec7_4_iv.diagnostics
sec7_4_endog_score = d["Robust score chi2 (endogeneity)"]
sec7_4_endog_regF = d["Robust regression F (endogeneity)"]
en = sp.estat(sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio)", data=meps, small=False),
              "endogenous", print_results=False)
sec7_4_endog_durbin, sec7_4_endog_wu = en["durbin"], en["statistic"]
print(f"robust score chi2 = {sec7_4_endog_score:.4f}, robust regression F = {sec7_4_endog_regF:.4f}")

cf = meps.dropna(subset=["ldrugexp", "hi_empunion", "ssiratio"] + x2list).copy()
cf["v1hat"] = np.asarray(sp.regress(f"hi_empunion ~ ssiratio + {X2}", data=cf).residuals())
sec7_4_cf = sp.regress(f"ldrugexp ~ hi_empunion + {X2} + v1hat", data=cf, robust="hc1")
sec7_4_cf_test = sp.test(sec7_4_cf, "v1hat = 0")["statistic"]

sec7_4_overid_J = sec7_4_gmm_het.diagnostics["Hansen J statistic"]
sec7_4_gmm4 = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio + lowincome + multlc + firmsz)",
                    data=meps, method="gmm", robust="hc1", small=False)
sec7_4_overid4_J = sec7_4_gmm4.diagnostics["Hansen J statistic"]
print(f"Hansen J: 2 instruments {sec7_4_overid_J:.4f}, 4 instruments {sec7_4_overid4_J:.4f}")

# %% [markdown]
# ### LIML and the endogenous-treatment model
#
# ```stata
# ivregress liml ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
# etregress ldrugexp $x2list, treat(hi_empunion = ssiratio $x2list) vce(robust)
# ```

# %%
sec7_4_liml = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio)", data=meps, method="liml",
                    robust="hc1", small=False)
et = sp.etregress(meps.dropna(subset=["linc"]), "ldrugexp", x2list, "hi_empunion",
                  ["ssiratio"] + x2list, robust="robust")
print(et.summary())
out = list(x2list) + ["hi_empunion"]
sec7_4_etreg = Fit(pd.Series(et.params[out + ["Intercept"]].to_numpy(), index=out + ["_cons"]),
                   pd.Series(et.std_errors[out + ["Intercept"]].to_numpy(), index=out + ["_cons"]))
tr = ["hi_empunion:" + v for v in ["ssiratio"] + x2list]
sec7_4_etreg_treat = Fit(pd.Series(et.params[tr + ["hi_empunion:Intercept"]].to_numpy(), index=["ssiratio"] + x2list + ["_cons"]),
                         pd.Series(et.std_errors[tr + ["hi_empunion:Intercept"]].to_numpy(), index=["ssiratio"] + x2list + ["_cons"]))
sec7_4_etreg_rho, sec7_4_etreg_sigma = et.model_info["rho"], et.model_info["sigma"]

# %% [markdown]
# ## 7.5 — Weak instruments: a Monte Carlo experiment
#
# y2 = π z + v and y1 = 2 y2 + u with u = e + ecor·v, so corr(u, v) is 0 or
# 0.5. Six designs: N = 1,000 or 100, π = 0.1 (weak) or 0.5 (strong).
# `mus_data.mc_csv` draws (z, v, e) once; both programs build the samples
# from them, so their 1,000 replications are identical (the book's own
# draws come from Stata's generator).
# ```stata
# program weakivsim ... regress y1 y2 / ivregress 2sls y1 (y2=z) / regress y2 z
# simulate bols=r(bols) seols=r(seols) biv=r(biv) seiv=r(seiv) Fiv=r(Fiv), reps(1000): weakivsim
# mean bols seols biv seiv Fiv
# ```

# %%
designs = [(1000, 0.1, 0.0), (100, 0.1, 0.0), (100, 0.5, 0.0),
           (1000, 0.1, 0.5775), (100, 0.1, 0.5775), (100, 0.5, 0.5775)]
draws = {nn: pd.read_csv(mc_csv(f"ch07_weak{nn}", nn, {"z": "normal", "v": "normal", "e": "normal"},
                                10109 if nn == 1000 else 10110)) for nn in (1000, 100)}
mc_table = {}
for k, (nn, pi, ecor) in enumerate(designs, start=1):
    rows = []
    for _, s in draws[nn].groupby("rep"):
        s = s.assign(y2=pi * s.z + s.v)
        s = s.assign(y1=2 * pi * s.z + (s.e + ecor * s.v + 2 * s.v))
        ols = sp.regress("y1 ~ y2", data=s)
        iv = sp.iv("y1 ~ (y2 ~ z)", data=s, small=False, augmented_diagnostics=False)
        fs = sp.regress("y2 ~ z", data=s)
        rows.append((ols.params["y2"], ols.std_errors["y2"], iv.params["y2"], iv.std_errors["y2"],
                     (fs.params["z"] / fs.std_errors["z"]) ** 2))
    res = pd.DataFrame(rows, columns=["bols", "seols", "biv", "seiv", "Fiv"])
    mc_table[f"N={nn}, pi={pi}, corr={0.5 if ecor else 0}"] = res.mean()
    for v in res:
        globals()[f"sec7_5_d{k}_{v}"] = Fit(pd.Series({"mean": res[v].mean()}), pd.Series({"mean": res[v].std(ddof=1)}))
print(pd.DataFrame(mc_table).T.round(3))

# %% [markdown]
# ## 7.6 — Diagnostics and tests for weak instruments
#
# ```stata
# ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
# estat firststage, forcenonrobust all
# weakivtest
# ivreg2 ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, robust first
# ```

# %%
est = meps[meps.linc.notna()]
for z in ["ssiratio", "lowincome", "multlc", "firmsz"]:
    globals()[f"sec7_6_corr_{z}"] = est[["hi_empunion", z]].corr().iloc[0, 1]

fs1 = sp.regress(f"hi_empunion ~ ssiratio + {X2}", data=meps)
sec7_6_fs1_r2, sec7_6_fs1_r2a = fs1.r2, fs1.r2_adj
iv1 = sec7_4_iv
sec7_6_fs1_pr2 = iv1.diagnostics["Partial R² (hi_empunion)"]
sec7_6_fs1_robF = iv1.diagnostics["First-stage F (hi_empunion)"]
sec7_6_fs1_mineig = sp.estat(iv1, "firststage", print_results=False)["minimum_eigenvalue"]
sec7_6_feff1 = iv1.diagnostics["Olea-Pflueger effective F"]

inst4 = "ssiratio + lowincome + multlc + firmsz"
iv4 = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ {inst4})", data=meps, robust="hc1", small=False)
sec7_6_fs4_pr2 = iv4.diagnostics["Partial R² (hi_empunion)"]
sec7_6_fs4_robF = iv4.diagnostics["First-stage F (hi_empunion)"]
sec7_6_fs4_mineig = sp.estat(iv4, "firststage", print_results=False)["minimum_eigenvalue"]
sec7_6_feff4 = iv4.diagnostics["Olea-Pflueger effective F"]

gm1 = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio)", data=meps, method="gmm", robust="hc1", small=False)
sec7_6_fsg_robF = gm1.diagnostics["First-stage F (hi_empunion)"]
for tag, inst in [("g2", "ssiratio + multlc"), ("g2b", "lowincome + firmsz"), ("g4", inst4)]:
    g = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ {inst})", data=meps, method="gmm", robust="hc1", small=False)
    globals()[f"sec7_6_feff_{tag}"] = g.diagnostics["Olea-Pflueger effective F"]
print(f"effective F: one instrument {sec7_6_feff1:.3f}, four instruments {sec7_6_feff4:.3f}")

# ivreg2 ..., robust: the same 2SLS, with the Kleibergen-Paap statistics
sec7_6_ivreg2 = iv4
dg = iv4.diagnostics
sec7_6_ivreg2_widstat = dg["KP rk Wald F"]
sec7_6_ivreg2_idstat = dg["KP rk LM"]
sec7_6_ivreg2_cdf = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ {inst4})", data=meps,
                          small=False).diagnostics["First-stage F (hi_empunion)"]
sec7_6_ivreg2_j = dg["Hansen J statistic"]
ar4 = sp.anderson_rubin_test(est, "ldrugexp", "hi_empunion", ["ssiratio", "lowincome", "multlc", "firmsz"],
                             x2list, h0=0.0, ar_vcov="HC0")
sec7_6_ivreg2_archi2 = ar4["ar_stat"] * 4
print(f"KP Wald F = {sec7_6_ivreg2_widstat:.3f}, KP LM = {sec7_6_ivreg2_idstat:.3f}, Hansen J = {sec7_6_ivreg2_j:.3f}")

# %% [markdown]
# One instrument at a time, `ivreg2 ..., robust`:

# %%
sec7_6_ols0 = sec7_4_ols
for k, z in enumerate(["ssiratio", "lowincome", "multlc", "firmsz"], start=1):
    r = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ {z})", data=meps, robust="hc1", small=False)
    globals()[f"sec7_6_inst{k}"] = r
    globals()[f"sec7_6_inst{k}_widstat"] = r.diagnostics["KP rk Wald F"]
    print(f"{z:10s} b = {r.params['hi_empunion']:8.4f} ({r.std_errors['hi_empunion']:.4f})  "
          f"robust first-stage F = {r.diagnostics['KP rk Wald F']:.2f}")
sec7_6_feff_firmsz = sec7_6_inst4.diagnostics["Olea-Pflueger effective F"]

# %% [markdown]
# ## 7.7 — Inference that is robust to weak instruments
#
# The Anderson–Rubin test of β = β0 regresses y − β0·y2 on the instruments
# and the exogenous regressors and tests the instruments.
# ```stata
# regress ldrugexp ssiratio firmsz $x2list, vce(robust)
# test ssiratio firmsz
# generate yfordiffbeta = ldrugexp - (-0.6)*hi_empunion
# ...
# ivregress 2sls ldrugexp (hi_empunion = ssiratio firmsz) $x2list, vce(robust)
# weakiv, null(0)
# ```

# %%
sec7_7_ar_reg = sp.regress(f"ldrugexp ~ ssiratio + firmsz + {X2}", data=meps, robust="hc1")
sec7_7_ar0 = sp.test(sec7_7_ar_reg, ["ssiratio = 0", "firmsz = 0"])["statistic"]
meps["yfordiffbeta"] = meps.ldrugexp - (-0.6) * meps.hi_empunion
ar_m06 = sp.regress(f"yfordiffbeta ~ ssiratio + firmsz + {X2}", data=meps, robust="hc1")
sec7_7_ar_m06 = sp.test(ar_m06, ["ssiratio = 0", "firmsz = 0"])["statistic"]
fwl = est.copy()
for v in ["ldrugexp", "ssiratio", "firmsz"]:
    fwl["res" + v] = np.asarray(sp.regress(f"{v} ~ {X2}", data=fwl).residuals())
sec7_7_fwl = sp.regress("resldrugexp ~ resssiratio + resfirmsz", data=fwl, robust="hc1")

wr = sp.weakrobust(est, "ldrugexp", "hi_empunion", ["ssiratio", "firmsz"], x2list, h0=0.0,
                   test_vcov="robust")
print(wr.summary())
w = wr.to_dict()
sec7_7_weakiv_ar, sec7_7_weakiv_clr = w["ar_stat"], w["clr_stat"]
sec7_7_weakiv_k, sec7_7_weakiv_j = w["k_stat"], w["j_stat"]
iv2 = sp.iv(f"ldrugexp ~ {X2} + (hi_empunion ~ ssiratio + firmsz)", data=meps, robust="hc1", small=False)
sec7_7_weakiv_wald = float((iv2.params["hi_empunion"] / iv2.std_errors["hi_empunion"]) ** 2)

# %% [markdown]
# ## 7.8 — Other estimators of the over-identified model
#
# ```stata
# ivregress 2sls $ivmodel, vce(robust)
# ivregress liml $ivmodel, vce(robust)
# jive $ivmodel, robust
# ivregress gmm $ivmodel, wmatrix(robust)
# ivreg2 $ivmodel, gmm2s robust
# ```

# %%
ivm4 = f"ldrugexp ~ {X2} + (hi_empunion ~ {inst4})"
sec7_8_2sls = iv4
sec7_8_liml = sp.iv(ivm4, data=meps, method="liml", robust="hc1", small=False)
sec7_8_jive = sp.jive(meps, "ldrugexp", ["hi_empunion"], x2list, z=["ssiratio", "lowincome", "multlc", "firmsz"],
                      robust="hc0")
sec7_8_gmm = sec7_4_gmm4
sec7_8_ivreg2_gmm2s = sp.iv(ivm4, data=meps, method="gmm", robust="hc1", small=False, gmm_vcov="efficient")
print(pd.DataFrame({m: r.params for m, r in [("2SLS", sec7_8_2sls), ("LIML", sec7_8_liml),
                                              ("GMM", sec7_8_gmm), ("GMM2S", sec7_8_ivreg2_gmm2s)]}).round(4))
print(sec7_8_jive.summary())

# %% [markdown]
# ## 7.9 — Three-stage least squares
#
# ```stata
# reg3 (ldrugexp hi_empunion totchr age female blhisp linc) ///
#      (hi_empunion ldrugexp totchr female blhisp ssiratio)
# ```

# %%
x_ins = ["totchr", "female", "blhisp", "ssiratio"]
r3m = sp.three_sls({"ldrugexp": ("ldrugexp", x2list, ["hi_empunion"]),
                    "hi_empunion": ("hi_empunion", x_ins, ["ldrugexp"])},
                   est, instruments=x2list + ["ssiratio"])
b, se = np.asarray(r3m.params_all), np.asarray(r3m.se_all)
i1 = [6, 1, 2, 3, 4, 5, 0]
i2 = [12, 8, 9, 10, 11, 7]
sec7_9_reg3_drug = Fit(pd.Series(b[i1], index=["hi_empunion"] + x2list + ["_cons"]),
                       pd.Series(se[i1], index=["hi_empunion"] + x2list + ["_cons"]), nobs=len(est))
sec7_9_reg3_ins = Fit(pd.Series(b[i2], index=["ldrugexp"] + x_ins + ["_cons"]),
                      pd.Series(se[i2], index=["ldrugexp"] + x_ins + ["_cons"]), nobs=len(est))
print(r3m.summary())

# %%
PARITY_NOTES = {
    "sec7_7_fwl": "the constant of a regression of residuals on residuals is zero by construction: "
                  "1.3e-16 in Stata, -1.8e-16 in StatsPAI, a difference of 3e-16 that compare.py "
                  "measures against its 1e-12 floor; the slopes and all standard errors are identical",
}
