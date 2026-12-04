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
# # Chapter 8 — Linear Panel-Data Models: Basics
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 8,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch08.do`](stata/ch08.do) runs the authors'
# `mus208panlin.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# The data are the PSID wage panel of Baltagi and Khanti-Akom: 595 men over
# 7 years.
#
# Left out: graphs, `xttab` / `xttrans` / `xtdescribe` (tabulations of the
# panel structure), the `reshape` examples, and `xtreg, pa corr(ar 2)`
# (`sp.gee` offers exchangeable, AR(1), unstructured and independence working
# correlations, not AR(2)).
#
# Original code for this chapter:
# [`mus208panlin.do`](original/mus208panlin.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, summ

psid = read_data("mus208psid")
X = "exp + exp2 + wks + ed"
f = f"lwage ~ {X}"


def keep(res, terms):
    """Selected coefficients of a fit, in the given order."""
    names = ["Intercept" if t == "_cons" and "Intercept" in res.params.index else
             "const" if t == "_cons" else t for t in terms]
    return Fit(pd.Series(res.params[names].to_numpy(), index=terms),
               pd.Series(res.std_errors[names].to_numpy(), index=terms), nobs=int(res.nobs))


# %% [markdown]
# ## 8.3 — Summary statistics and pooled OLS
#
# `xtsum` splits each variable's standard deviation into between and within
# parts.
# ```stata
# xtsum id t lwage ed exp exp2 wks south tdum1
# regress lwage exp exp2 wks ed, vce(cluster id)
# ```

# %%
sec8_3_summ = summ(psid, ["lwage", "ed", "exp", "exp2", "wks", "south", "tdum1"])
xs = sp.xtsum(psid, ["lwage", "ed", "exp", "wks", "south"], id="id")
print(xs.round(4))
for v in ["lwage", "ed", "exp", "wks", "south"]:
    for key, part in [("sd", "overall"), ("sdb", "between"), ("sdw", "within")]:
        globals()[f"sec8_3_xtsum_{v}_{key}"] = float(xs.loc[(v, part), "sd"])

sec8_3_ols_cluster = sp.regress(f, data=psid, cluster="id")
sec8_3_ols = sp.regress(f, data=psid)
print(pd.DataFrame({"se_cluster": sec8_3_ols_cluster.std_errors, "se_iid": sec8_3_ols.std_errors}).round(5))

# %% [markdown]
# The autocorrelations of log wages and of the pooled OLS residuals:

# %%
psid = psid.sort_values(["id", "t"]).reset_index(drop=True)
psid["L_lwage"] = sp.lag(psid, "lwage", 1, id="id", time="t")
sec8_3_corr_lag = psid[["lwage", "L_lwage"]].corr().iloc[0, 1]
psid["uhat"] = np.asarray(sec8_3_ols_cluster.residuals())
for j in range(1, 7):
    psid[f"L{j}"] = sp.lag(psid, "uhat", j, id="id", time="t")
    globals()[f"sec8_3_ac_lag{j}"] = psid[["uhat", f"L{j}"]].corr().iloc[0, 1]
for s in range(2, 8):
    globals()[f"sec8_3_ac1_year{s}"] = psid.loc[psid.t == s, ["uhat", "L1"]].corr().iloc[0, 1]
print("autocorrelation of the residuals at lags 1-6:",
      [round(float(globals()[f"sec8_3_ac_lag{j}"]), 3) for j in range(1, 7)])

# %% [markdown]
# ## 8.5 — Fixed effects: within estimator, LSDV and `areg`
#
# `xtreg, fe vce(cluster id)` does not charge the 595 absorbed effects
# against the degrees of freedom; `areg` and the dummy-variable regression do.
# `sp.panel(method="fe")` is the former, `sp.feols(..., ssc=sp.ssc(...))`
# or OLS with dummies the latter.
# ```stata
# xtreg lwage exp exp2 wks ed, fe vce(cluster id)
# areg lwage exp exp2 wks ed, absorb(id) vce(cluster id)
# regress lwage exp exp2 wks ed i.id, vce(cluster id)
# xtreg lwage i.t exp exp2 wks ed, fe vce(cluster id)
# ```

# %%
sec8_5_fe_cluster = sp.panel(psid, f, entity="id", time="t", method="fe", cluster="id")
print(sec8_5_fe_cluster.summary())
lsdv_full = sp.regress(f"lwage ~ {X} + C(id)", data=psid, cluster="id")
sec8_5_lsdv = keep(lsdv_full, ["exp", "exp2", "wks", "ed"])
# areg: the same slopes and standard errors as the dummy-variable regression.
# (areg and xtreg, fe also report a constant, the average fixed effect;
# sp.panel(method="fe") reports none.)
sec8_5_areg = keep(lsdv_full, ["exp", "exp2", "wks"])
two = sp.panel(psid, "lwage ~ exp2 + wks + C(t)", entity="id", time="t", method="fe", cluster="id")
sec8_5_twoway = keep(two, ["exp2", "wks"])

# %% [markdown]
# ## 8.6 — Between and random-effects estimators
#
# ```stata
# xtreg lwage exp exp2 wks ed, be
# xtreg lwage exp exp2 wks ed, re vce(cluster id) theta
# xtreg lwage exp exp2 wks ed meanexp meanexp2 meanwks meaned, re vce(cluster id)
# ```
# StatsPAI does not report θ, σ_u and σ_e of the random-effects fit; they
# are computed from the within and between residuals (Swamy–Arora).

# %%
sec8_6_be = sp.panel(psid, f, entity="id", time="t", method="be")
sec8_6_re_cluster = sp.panel(psid, f, entity="id", time="t", method="re", cluster="id")
print(sec8_6_re_cluster.summary())


def sse(m) -> float:
    return float((np.asarray(m.residuals()) ** 2).sum())


fe = sp.panel(psid, f.replace(" + ed", ""), entity="id", time="t", method="fe")
n_id, T = 595, 7
s2e = sse(fe) / (len(psid) - n_id - 3)
s2u = sse(sec8_6_be) / (n_id - len(sec8_6_be.params)) - s2e / T
sec8_6_re_sigma_e, sec8_6_re_sigma_u = np.sqrt(s2e), np.sqrt(s2u)
sec8_6_re_theta = 1 - np.sqrt(s2e / (T * s2u + s2e))
print(f"theta = {sec8_6_re_theta:.6f}, sigma_u = {sec8_6_re_sigma_u:.6f}, sigma_e = {sec8_6_re_sigma_e:.6f}")

for v in ["exp", "exp2", "wks", "ed"]:
    psid[f"mean{v}"] = psid.groupby("id")[v].transform("mean")
# meaned equals ed (education does not vary over time), so Stata omits it
mund = sp.panel(psid, "lwage ~ exp + exp2 + wks + meanexp + meanexp2 + meanwks + ed",
                entity="id", time="t", method="re", cluster="id")
sec8_6_mundlak = keep(mund, ["exp", "exp2", "wks", "meanexp", "meanexp2", "meanwks", "ed", "_cons"])

# %% [markdown]
# ## 8.7 — Comparing the estimators; Hausman tests
#
# ```stata
# xtreg lwage $xlist, fe
# xtreg lwage $xlist, re
# hausman FE RE, sigmamore
# test meanexp meanexp2 meanwks          // robust Hausman, auxiliary regression
# xtoverid
# ```

# %%
sec8_7_fe = sp.panel(psid, f, entity="id", time="t", method="fe")
d = sec8_7_fe.diagnostics
sec8_7_fe_r2_w = d["R-squared (within)"]
sec8_7_fe_r2_b = d["R-squared (between)"]
sec8_7_fe_r2_o = d["R-squared (overall)"]
u_i = (psid.lwage - sum(sec8_7_fe.params[v] * psid[v] for v in ["exp", "exp2", "wks"])).groupby(psid.id).mean()
sec8_7_fe_sigma_u = float(u_i.std(ddof=1))
sec8_7_fe_sigma_e = sec8_6_re_sigma_e
sec8_7_fe_rho = sec8_7_fe_sigma_u ** 2 / (sec8_7_fe_sigma_u ** 2 + sec8_7_fe_sigma_e ** 2)
sec8_7_fe_robust = sec8_5_fe_cluster
for key, r in [("be", sec8_6_be)]:
    for k, name in [("r2_w", "within"), ("r2_b", "between"), ("r2_o", "overall")]:
        globals()[f"sec8_7_{key}_{k}"] = r.diagnostics.get(f"R-squared ({name})")
sec8_7_re = sp.panel(psid, f, entity="id", time="t", method="re")
for k, name in [("r2_w", "within"), ("r2_b", "between"), ("r2_o", "overall")]:
    globals()[f"sec8_7_re_{k}"] = sec8_7_re.diagnostics[f"R-squared ({name})"]
sec8_7_re_robust = sec8_6_re_cluster

sec8_7_hausman = sp.hausman(sec8_7_fe, sec8_7_re, sigmamore=True)["statistic"]
aux = sp.regress(f"lwage ~ {X} + meanexp + meanexp2 + meanwks", data=psid, cluster="id")
sec8_7_hausman_robust = sp.test(aux, ["meanexp = 0", "meanexp2 = 0", "meanwks = 0"])["statistic"]
xo = sp.xtoverid(psid, "lwage", ["exp", "exp2", "wks", "ed"], id="id", cluster="id")
sec8_7_xtoverid = xo["statistic"]
print(f"Hausman (sigmamore) = {sec8_7_hausman:.2f}, robust F = {sec8_7_hausman_robust:.2f}, "
      f"xtoverid = {sec8_7_xtoverid:.2f}")

# %% [markdown]
# ## 8.8 — Prediction

# %%
psid["xbols"] = sec8_3_ols_cluster.params["Intercept"] + sum(sec8_3_ols_cluster.params[v] * psid[v]
                                                             for v in ["exp", "exp2", "wks", "ed"])
psid["xbre"] = sec8_7_re.params["const"] + sum(sec8_7_re.params[v] * psid[v] for v in ["exp", "exp2", "wks", "ed"])
sec8_8_pred = summ(psid, ["xbols", "xbre"])
sec8_8_corr_ols = psid[["lwage", "xbols"]].corr().iloc[0, 1]
sec8_8_corr_re = psid[["lwage", "xbre"]].corr().iloc[0, 1]

# %% [markdown]
# ## 8.9 — First differences
#
# ```stata
# regress D.(lwage exp exp2 wks ed), vce(cluster id)
# ```
# D.exp is 1 for everyone and D.ed is 0, so both are dropped against the
# constant.

# %%
for v in ["lwage", "exp2", "wks"]:
    psid[f"d_{v}"] = psid[v] - sp.lag(psid, v, 1, id="id", time="t")
sec8_9_fd = sp.regress("d_lwage ~ d_exp2 + d_wks", data=psid, cluster="id")
sec8_9_fd = Fit(sec8_9_fd.params.rename({"d_exp2": "exp2", "d_wks": "wks"}),
                sec8_9_fd.std_errors.rename({"d_exp2": "exp2", "d_wks": "wks"}), nobs=int(sec8_9_fd.nobs))
print(sec8_9_fd.params)

# %%
PARITY_NOTES = {
    "sec8_6_be": "N reported differently: xtreg, be reports the 4,165 observations, sp.panel the 595 "
                 "individuals; coefficients and standard errors are identical",
}
