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
# # Chapter 7 — Time series data: strikes and stock trades
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 7, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch07.do`](stata/ch07.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: monthly
# contract strikes in US manufacturing, 1968–1976 (Kennan 1985), and the
# number of trades of Glatfelter (GLT) in 5-minute intervals on the NYSE
# over 39 days of 2005 (Jung, Liesenfeld and Richard 2011).
#
# | Stata | StatsPAI |
# |---|---|
# | `glm y x, family(poisson) vce(hac nwest L)` | `sp.GLMRegression(f, data, family="poisson").fit(robust="hac", lags=L)` |
# | `corrgram e, lags(12)` | `sp.corrgram(e, lags=12)` |
# | `poisson y x L.lnystar, vce(robust)` | `sp.poisson(..., robust="robust")` on the lagged column |
# | `nl (y = {rho1}*yL1 + exp({beta1}+{beta2}*x)), vce(robust)` | `sp.nls(callable, data, y=..., vce="robust")` |
# | `test x1 x2 x3 x4` | `result.test(...)` |
#
# `sp.glm(robust="hac")` takes no lag length (it uses
# floor(4 (n/100)^(2/9)) = 4 here), so the other lag lengths of Table 7.2
# go through the class `sp.GLMRegression` that `sp.glm` wraps.
#
# Not covered: the T* statistics and Box-Pierce sums built by hand from the
# autocorrelations (plain arithmetic on the numbers compared below),
# `countfit` and the graphs.
#
# Original code for this chapter: [`racd07.do`](original/racd07.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import nbinom
from scipy.stats import poisson as pois
from racd_data import read
from racdfit import acf, relabel, summ, vec

st = read("racd07data1strikes").astype(float)
n = len(st)

# %% [markdown]
# ## 7.3 Static Poisson regression with HAC standard errors (Table 7.2)
#
# ```stata
# glm STRIKES OUTPUT, family(poisson) vce(robust)
# glm STRIKES OUTPUT, family(poisson) vce(hac nwest 4)     // and 8, 12, 16
# ```

# %%
sec7_3_summ = summ(st, ["STRIKES", "OUTPUT"])
sec7_3_hac0 = sp.glm("STRIKES ~ OUTPUT", data=st, family="poisson", robust="robust")
for L in (4, 8, 12, 16):
    globals()[f"sec7_3_hac{L}"] = sp.GLMRegression("STRIKES ~ OUTPUT", data=st, family="poisson").fit(
        robust="hac", lags=L)
print(pd.DataFrame({L: globals()[f"sec7_3_hac{L}"].std_errors for L in (4, 8, 12, 16)}).round(4))

# %% [markdown]
# ## 7.3 R-squared and residual autocorrelations (Table 7.3)
#
# ```stata
# quietly glm STRIKES MONTH, family(poisson) vce(robust)   // the authors' MONTH, as printed
# predict RESIDUAL, score
# generate PEARSON = RESIDUAL/sqrt(PREDICTED)
# corrgram STRIKES / RESIDUAL / PEARSON, lags(12)
# regress PEARSON L.PEARSON ... L12.PEARSON, vce(robust)
# ```

# %%
p = sp.poisson("STRIKES ~ OUTPUT", data=st, robust="robust")
pred = np.asarray(p.predict(st), dtype=float)
gm = sp.glm("STRIKES ~ MONTH", data=st, family="poisson", robust="robust")
g0 = sp.glm("STRIKES ~ 1", data=st, family="poisson", robust="robust")
sec7_3_r2_dev = 1 - gm.diagnostics["Deviance"] / g0.diagnostics["Deviance"]
sec7_3_r2_pears = 1 - gm.diagnostics["Pearson chi2"] / g0.diagnostics["Pearson chi2"]
sec7_3_rho2 = float(np.corrcoef(st.STRIKES, pred)[0, 1] ** 2)
st["RESIDUAL"] = st.STRIKES - pred
st["PEARSON"] = st.RESIDUAL / np.sqrt(pred)
sec7_3_acf_strikes = acf(st.STRIKES, 12)
sec7_3_acf_residual = acf(st.RESIDUAL, 12)
sec7_3_acf_pearson = acf(st.PEARSON, 12)
for j in range(1, 13):
    st[f"PL{j}"] = st.PEARSON.shift(j)
lags = " + ".join(f"PL{j}" for j in range(1, 13))
sec7_3_ar12 = sp.regress(f"PEARSON ~ {lags}", data=st, robust="hc1")
sec7_3_ar12_x = sp.regress(f"PEARSON ~ OUTPUT + {lags}", data=st, robust="hc1")

# %% [markdown]
# ## 7.3 Predicted probabilities (Table 7.4)
#
# ```stata
# quietly poisson STRIKES OUTPUT
# predict poissfit`i', pr(`i')      // i = 0, ..., 10
# quietly nbreg STRIKES OUTPUT
# predict nb2fit`i', pr(`i')
# ```

# %%
sec7_3_pr_poisson = vec({f"poissfit{i}": pois.pmf(i, pred).mean() for i in range(11)})
nb = sp.nbreg("STRIKES ~ OUTPUT", data=st)
a = nb.model_info["dispersion"]
mnb = np.asarray(nb.predict(st), dtype=float)
sec7_3_pr_nb2 = vec({f"nb2fit{i}": nbinom.pmf(i, 1 / a, 1 / (1 + a * mnb)).mean() for i in range(11)})

# %% [markdown]
# ## 7.11.1 Dynamic models for strikes (Table 7.5)
#
# Zeger–Qaqish: Poisson with lags of ln y*, y* = max(y, 0.5); and Brännäs'
# conditional NLS of the INAR model, E[y|·] = Σ ρⱼ y₋ⱼ + exp(β₁ + β₂ OUTPUT).
#
# ```stata
# poisson STRIKES OUTPUT L.lnystar [L2.lnystar L3.lnystar], vce(robust)
# poisson STRIKES OUTPUT L.lnytwostar L.dy0, vce(robust)
# nl (STRIKES = {rho1}*yL1 + exp({beta1}+{beta2}*OUTPUT)) if yL1 != ., vce(robust)
# ```

# %%
st["lnystar"] = np.log(st.STRIKES.clip(lower=0.5))
st["lnytwostar"] = np.log(st.STRIKES.clip(lower=1))
st["dy0"] = (st.STRIKES == 0).astype(float)
for j in (1, 2, 3):
    st[f"L{j}lnystar"] = st.lnystar.shift(j)
    st[f"yL{j}"] = st.STRIKES.shift(j)
st["L1lnytwostar"] = st.lnytwostar.shift(1)
st["L1dy0"] = st.dy0.shift(1)
sec7_11_zq0 = p
sec7_11_zq1 = sp.poisson("STRIKES ~ OUTPUT + L1lnystar", data=st, robust="robust")
sec7_11_zq2 = sp.poisson("STRIKES ~ OUTPUT + L1lnystar + L2lnystar", data=st, robust="robust")
sec7_11_zq3 = sp.poisson("STRIKES ~ OUTPUT + L1lnystar + L2lnystar + L3lnystar", data=st, robust="robust")
sec7_11_zq1c = sp.poisson("STRIKES ~ OUTPUT + L1lnytwostar + L1dy0", data=st, robust="robust")


def brannas(nlags, start):
    d = st.dropna(subset=[f"yL{j}" for j in range(1, nlags + 1)])
    rhos = [f"rho{j}" for j in range(1, nlags + 1)]
    fit = sp.nls(lambda c, data: sum(c[r] * data[f"yL{j}"] for j, r in enumerate(rhos, 1))
                 + np.exp(c["beta1"] + c["beta2"] * data.OUTPUT),
                 d, y="STRIKES", start={**dict(zip(rhos, start)), "beta1": 0.0, "beta2": 0.0}, vce="robust")
    return relabel(fit, [f"/_{r}" for r in rhos] + ["/_beta1", "/_beta2"], rhos + ["beta1", "beta2"])


sec7_11_b0 = relabel(sp.nls(lambda c, data: np.exp(c["beta1"] + c["beta2"] * data.OUTPUT), st, y="STRIKES",
                            start={"beta1": 0.0, "beta2": 0.0}, vce="robust"),
                     ["/_beta1", "/_beta2"], ["beta1", "beta2"])
sec7_11_b1 = brannas(1, [0.5])
sec7_11_b2 = brannas(2, [0.4, 0.1])
sec7_11_b3 = brannas(3, [0.1, 0.1, 0.0])
print(pd.Series(sec7_11_b1.params).round(4))

# %% [markdown]
# ### Brännäs' model with ρ₁ depending on output
#
# ```stata
# nl (STRIKES = (1/(1 + exp(-{gamma1}-{gamma2}*OUTPUT)))*yL1 + exp({beta1}+{beta2}*OUTPUT)) if yL1 != .,
#    initial(gamma1 0.1 gamma2 0.1) vce(robust)
# ```

# %%
d1 = st.dropna(subset=["yL1"])
b1z = sp.nls(lambda c, data: data.yL1 / (1 + np.exp(-c["gamma1"] - c["gamma2"] * data.OUTPUT))
             + np.exp(c["beta1"] + c["beta2"] * data.OUTPUT),
             d1, y="STRIKES", start={"gamma1": 0.1, "gamma2": 0.1, "beta1": 0.0, "beta2": 0.0}, vce="robust")
sec7_11_b1z = relabel(b1z, ["/_gamma1", "/_gamma2", "/_beta1", "/_beta2"], ["gamma1", "gamma2", "beta1", "beta2"])

# %% [markdown]
# ## 7.11.2 Stock trades (Table 7.6)
#
# ```stata
# poisson glt, vce(robust)
# poisson glt x1 x2 x3 x4, vce(robust)
# test x1 x2 x3 x4
# poisson glt x1 x2 x3 x4 L.pearsP0 [L2.pearsP0 L3.pearsP0], vce(robust)
# poisson glt x1 x2 x3 x4 L.lngltstar, vce(robust)
# nl (glt = {rho1}*gltL1 + exp({xb: $XLIST one})) if gltL1 != ., initial(rho1 0.3) vce(robust)
# ```

# %%
tr = read("racd07data2stocktrades").astype(float)
XT = ["x1", "x2", "x3", "x4"]
sec7_11_trades_acf = acf(tr.glt, 10)
sec7_11_intonly = sp.poisson("glt ~ 1", data=tr, robust="robust")
s0 = sp.poisson("glt ~ x1 + x2 + x3 + x4", data=tr, robust="robust")
sec7_11_static = s0
sec7_11_static_test = s0.test("x1 = x2 = x3 = x4 = 0")
mu0 = np.asarray(s0.predict(tr), dtype=float)
tr["pearsP0"] = (tr.glt - mu0) / np.sqrt(mu0)
for j in (1, 2, 3):
    tr[f"L{j}pearsP0"] = tr.pearsP0.shift(j)
sec7_11_p1 = sp.poisson("glt ~ x1 + x2 + x3 + x4 + L1pearsP0", data=tr, robust="robust")
sec7_11_p2 = sp.poisson("glt ~ x1 + x2 + x3 + x4 + L1pearsP0 + L2pearsP0", data=tr, robust="robust")
sec7_11_p3 = sp.poisson("glt ~ x1 + x2 + x3 + x4 + L1pearsP0 + L2pearsP0 + L3pearsP0", data=tr, robust="robust")
tr["L1lngltstar"] = np.log(tr.glt.clip(lower=0.5)).shift(1)
sec7_11_trades_zq1 = sp.poisson("glt ~ x1 + x2 + x3 + x4 + L1lngltstar", data=tr, robust="robust")
tb0 = sp.nls(lambda c, data: np.exp(sum(c[v] * data[v] for v in XT) + c["one"]), tr, y="glt",
             start={**{v: 0.0 for v in XT}, "one": 0.0}, vce="robust")
sec7_11_trades_b0 = relabel(tb0, [f"xb_{v}" for v in XT + ["one"]], XT + ["one"])
tr["gltL1"] = tr.glt.shift(1)
t1 = tr.dropna(subset=["gltL1"])
tb1 = sp.nls(lambda c, data: c["rho1"] * data.gltL1 + np.exp(sum(c[v] * data[v] for v in XT) + c["one"]), t1,
             y="glt", start={"rho1": 0.3, **{v: 0.0 for v in XT}, "one": 0.0}, vce="robust")
sec7_11_trades_b1 = relabel(tb1, ["/_rho1"] + [f"xb_{v}" for v in XT + ["one"]], ["rho1"] + XT + ["one"])
print(sec7_11_p3.summary())
