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
# # Chapter 3 — Basic count regression: doctor visits
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 3, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: doctor
# visits in the 1977-78 Australian Health Survey (Cameron and Trivedi 1986),
# 5,190 single adults.
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson y x, vce(robust)` | `sp.poisson(f, data=d, robust="robust")` |
# | `poisson y x, vce(opg)`; `glm ..., vce(opg)`; `nbreg ..., vce(opg)` | `robust="opg"` in `sp.poisson`, `sp.glm`, `sp.nbreg` |
# | `glm y x, family(nbinomial a)` | `sp.glm(f, data=d, family="negative_binomial", nb_alpha=a)` |
# | `glm y x, family(poisson) scale(x2)` | `sp.glm(f, data=d, family="poisson", scale="x2")` |
# | `nbreg y x [, dispersion(constant)]` | `sp.nbreg(f, data=d [, dispersion="constant"])` |
# | `gmm (...), instruments() onestep` | `sp.gmm(moments, theta0, method="onestep", W=...)` |
# | `margins, dydx(*) [atmeans]` | `sp.margins(m, d, method="ame" / "mem")` |
# | `margins, eyex(*)` | `sp.margins(m, d, slope="eyex")` |
# | `cloglog`, `probit`, `logit`, `oprobit` | `sp.cloglog`, `sp.probit`, `sp.logit`, `sp.oprobit` |
# | `nl (y = exp({xb: x one})), vce(robust)` | `sp.nls(callable, d, y=..., vce="robust")` |
#
# Left out: the bootstrap and jackknife (commented out by the authors), `countfit` and the graphs. The
# `ml` programs `lfpois` and `lfnb2` reproduce `poisson` and `nbreg` and are
# not repeated. The simulation of 3.3.6 draws its data here with NumPy and
# writes them to the data cache for the Stata run.
#
# Original code for this chapter: [`racd03.do`](original/racd03.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from racd_data import read
from racdfit import Fit, mg, nbfull, relabel, simfile, stata_names, summ, vec

# The .dta file stores the variables as float32. Stata computes in double
# precision; so does Python here (sp.nls on the float32 columns did its
# arithmetic in float32 and stopped early in StatsPAI 1.47.0).
d = read("racd03data").astype(float)
X = ["SEX", "AGE", "AGESQ", "INCOME", "LEVYPLUS", "FREEPOOR", "FREEREPA", "ILLNESS", "ACTDAYS", "HSCORE",
     "CHCOND1", "CHCOND2"]
f = "DVISITS ~ " + " + ".join(X)
XC = X + ["_cons"]

# %% [markdown]
# ## 3.2 Data (Table 3.2) and Poisson with various standard errors (Table 3.3)
#
# ```stata
# poisson DVISITS $XLIST, vce(robust)
# glm DVISITS $XLIST, family(poisson) link(log) vce(robust)
# poisson DVISITS $XLIST
# glm DVISITS $XLIST, family(poisson) link(log) scale(x2)    // NB1 standard errors
# poisson DVISITS $XLIST, vce(opg)
# glm DVISITS $XLIST, family(poisson) link(log) vce(opg)
# ```

# %%
sec3_2_summ = summ(d, ["DVISITS"] + X)
sec3_2_poisson_rob = sp.poisson(f, data=d, robust="robust")
sec3_2_glm_rob = sp.glm(f, data=d, family="poisson", robust="robust")
sec3_2_poisson = sp.poisson(f, data=d)
sec3_2_glm = sp.glm(f, data=d, family="poisson")
sec3_2_glm_x2 = sp.glm(f, data=d, family="poisson", scale="x2")
sec3_2_poisson_opg = sp.poisson(f, data=d, robust="opg")
sec3_2_glm_opg = sp.glm(f, data=d, family="poisson", robust="opg")
print(sec3_2_poisson_rob.summary())

# %% [markdown]
# ### Poisson with NB2 standard errors
#
# The book's sandwich `H⁻¹ (Σ wᵢ xᵢxᵢ') H⁻¹` with `wᵢ = μᵢ + α μᵢ²` and
# `α = Σ((yᵢ − μᵢ)² − μᵢ)/μᵢ² / (n − k)`, built from the Poisson fit.
#
# ```stata
# matrix accum Vmiddle = $XLIST [pweight = NB2weight]
# matrix VNB2 = InvHessian*Vmiddle*InvHessian
# ```

# %%
p = sec3_2_poisson
mu = np.asarray(p.predict(d), dtype=float)
y = d["DVISITS"].to_numpy(float)
n, k = len(d), len(XC)
sec3_2_alphanb2 = float((((y - mu) ** 2 - mu) / mu ** 2).sum() / (n - k))
Z = np.column_stack([d[X].to_numpy(float), np.ones(n)])
w = mu + sec3_2_alphanb2 * mu ** 2
Vp = stata_names(p.vcov()).loc[XC, XC].to_numpy()
V = Vp @ (Z.T * w) @ Z @ Vp
sec3_2_poisson_nb2se = Fit(stata_names(p.params)[XC], pd.Series(np.sqrt(np.diag(V)), index=XC), nobs=n)

# %% [markdown]
# ## 3.3 Negative binomial: NB2 and NB1 with default and robust standard errors
#
# ```stata
# nbreg DVISITS $XLIST, dispersion(mean) [vce(robust)]
# nbreg DVISITS $XLIST, dispersion(constant) [vce(robust)]
# nbreg DVISITS $XLIST, dispersion(mean) vce(opg)
# glm DVISITS $XLIST, family(nbinomial $aglm) [vce(robust)]     // NB2 QGPMLE, alpha fixed
# ```
#
# The QGPMLE holds α at the moment estimate of the Poisson fit above
# (`alphanb2`); the authors' "NB1 OPG" line repeats `dispersion(mean)`, so
# it is the NB2 OPG fit again and is not repeated.

# %%
nb2 = sp.nbreg(f, data=d)
sec3_3_nb2 = nbfull(nb2, "DVISITS", XC)
sec3_3_nb2_rob = nbfull(sp.nbreg(f, data=d, robust="robust"), "DVISITS", XC)
nb1 = sp.nbreg(f, data=d, dispersion="constant")
sec3_3_nb1 = nbfull(nb1, "DVISITS", XC)
sec3_3_nb1_rob = nbfull(sp.nbreg(f, data=d, dispersion="constant", robust="robust"), "DVISITS", XC)
sec3_3_nb2_opg = nbfull(sp.nbreg(f, data=d, robust="opg"), "DVISITS", XC)
sec3_3_qgpmle = sp.glm(f, data=d, family="negative_binomial", nb_alpha=sec3_2_alphanb2)
sec3_3_qgpmle_rob = sp.glm(f, data=d, family="negative_binomial", nb_alpha=sec3_2_alphanb2, robust="robust")
print(nb2.summary())

# %% [markdown]
# ### NB2 quasi-generalized pseudo-ML as GMM
#
# The first-order conditions `Σ xᵢ (yᵢ − μᵢ)/(1 + α μᵢ) = 0` with the
# α of the Poisson fit, estimated by one-step GMM with Stata's initial
# weight `(Z'Z/n)⁻¹`. The authors' command gives AGE and AGESQ the same
# parameter `{b2}` (a typo in the do-file), so 13 moments identify 12
# parameters; the port keeps that.
#
# ```stata
# gmm ( (DVISITS - exp({b1}*SEX+{b2}*AGE+{b2}*AGESQ+...+{b0})) / (1 + alphanb2*exp(...)) ),
#     instruments($XLIST) onestep
# ```

# %%
a = sec3_2_alphanb2
cols = ["SEX", "AGE", "INCOME", "LEVYPLUS", "FREEPOOR", "FREEREPA", "ILLNESS", "ACTDAYS", "HSCORE",
        "CHCOND1", "CHCOND2"]
Xg = np.column_stack([d.SEX, d.AGE + d.AGESQ] + [d[c] for c in cols[2:]] + [np.ones(n)]).astype(float)


def qgp_moments(theta, data):
    m = np.exp(Xg @ theta)
    return Z * ((y - m) / (1 + a * m))[:, None]


gm = sp.gmm(qgp_moments, np.r_[nb2.params[["SEX", "AGE"]].to_numpy(), nb2.params[cols[2:]].to_numpy(),
                               nb2.params["Intercept"]],
            W=np.linalg.inv(Z.T @ Z / n), method="onestep", se="robust", small=False,
            param_names=[f"b{j}" for j in range(1, 12)] + ["b0"])
sec3_3_qgpmle_gmm = gm

# %% [markdown]
# ## 3.3.6 Simulation: Poisson, NB2 and NB1 data (Table 3.5)
#
# n = 10,000, x ~ U(0, 1), μ = exp(2x), α = 2. NB2 and NB1 draws are
# Poisson–gamma mixtures as in the do-file. The draws are NumPy's (seed
# 10101), written to the data cache so that Stata fits the same data.
#
# ```stata
# poisson yP x, vce(robust)
# nbreg yNB1 x [, vce(robust)]
# nbreg yNB2 x, dispersion(constant) [vce(robust)]
# ```

# %%
rng = np.random.default_rng(10101)
x = rng.uniform(size=10000)
msim = np.exp(0 + 2 * x)
sim = pd.DataFrame({"x": x, "yP": rng.poisson(msim)})
sim["yNB2"] = rng.poisson(rng.gamma(1 / 2, 2 * msim))
sim["yNB1"] = rng.poisson(rng.gamma(msim / 2, 2))
sim.to_csv(simfile("sim_ch03"), index=False)
xc = ["x", "_cons"]
sec3_3_sim_p_yP = sp.poisson("yP ~ x", data=sim, robust="robust")
sec3_3_sim_p_yNB1 = sp.poisson("yNB1 ~ x", data=sim, robust="robust")
sec3_3_sim_p_yNB2 = sp.poisson("yNB2 ~ x", data=sim, robust="robust")
for yv in ("yNB1", "yNB2"):
    for disp, tag in (("mean", "nb2"), ("constant", "nb1")):
        for rob, rt in (("nonrobust", "def"), ("robust", "rob")):
            globals()[f"sec3_3_sim_{tag}{rt}_{yv}"] = nbfull(
                sp.nbreg(f"{yv} ~ x", data=sim, dispersion=disp, robust=rob), yv, xc)

# %% [markdown]
# ## 3.4 Overdispersion tests
#
# ```stata
# display 2*(llnb2 - llpoisson)               // LR test against NB2 (and NB1)
# generate ystar = ((DVISITS - mu)^2 - DVISITS) / mu
# regress ystar mu, noconstant [vce(robust)]  // LM test against NB2
# regress ystar [, vce(robust)]               // LM test against NB1
# ```

# %%
sec3_4_varmean = float(d.DVISITS.var() / d.DVISITS.mean())
ll_p = p.model_info["ll"]
sec3_4_lr_nb2 = 2 * (nb2.model_info["ll"] - ll_p)
sec3_4_lr_nb1 = 2 * (nb1.model_info["ll"] - ll_p)
od = pd.DataFrame({"mu": mu, "ystar": ((y - mu) ** 2 - y) / mu})
sec3_4_lm_nb2 = sp.regress("ystar ~ -1 + mu", data=od)
sec3_4_lm_nb2_rob = sp.regress("ystar ~ -1 + mu", data=od, robust="hc1")
sec3_4_lm_nb1 = sp.regress("ystar ~ 1", data=od)
sec3_4_lm_nb1_rob = sp.regress("ystar ~ 1", data=od, robust="hc1")

# %% [markdown]
# ## 3.6 Marginal effects (Table 3.6)
#
# ```stata
# regress DVISITS $XLIST, vce(robust)                 // OLS column
# poisson DVISITS $XLIST, vce(robust)
# margins, dydx(*)                                    // AME column
# margins, dydx(*) atmeans                            // MEM column
# margins, eyex(*)                                    // Elast column
# poisson DVISITS i.SEX c.AGE##c.AGE ... i.CHCOND2, vce(robust)
# margins, dydx(*)                                    // treatment effects of the dummies
# ```

# %%
sec3_6_ols = sp.regress(f, data=d, robust="hc1")
pr = sec3_2_poisson_rob
sec3_6_ame = mg(sp.margins(pr, d, variables=X))
sec3_6_mem = mg(sp.margins(pr, d, variables=X, method="mem"))
sec3_6_eyex = mg(sp.margins(pr, d, variables=X, slope="eyex").rename(columns={"ey/ex": "margin"}))
ff = ("DVISITS ~ C(SEX) + AGE + I(AGE**2) + INCOME + C(LEVYPLUS) + C(FREEPOOR) + C(FREEREPA) + ILLNESS"
      " + ACTDAYS + HSCORE + C(CHCOND1) + C(CHCOND2)")
pf = sp.poisson(ff, data=d, robust="robust")
xf = ["SEX", "AGE", "INCOME", "LEVYPLUS", "FREEPOOR", "FREEREPA", "ILLNESS", "ACTDAYS", "HSCORE", "CHCOND1",
      "CHCOND2"]
sec3_6_ame_fv = mg(sp.margins(pf, d, variables=xf))
sec3_6_mem_fv = mg(sp.margins(pf, d, variables=xf, method="mem"))
sd = sp.sumstats(d, vars=X, output="numeric", stats=["sd"])["Std. Dev."]
sec3_6_ssc = vec({v: pr.params[v] * sd[v] for v in X})
print(sp.margins(pr, d, variables=X).round(4))

# %% [markdown]
# ## 3.7 Other models (Table 3.7)
#
# ```stata
# cloglog DVISITS $XLIST, vce(robust)      // the binary Poisson
# probit DVISITS $XLIST, vce(robust)
# logit DVISITS $XLIST, vce(robust)
# oprobit DVISITS8ormore $XLIST, vce(robust)
# regress DVISITS / LNDVISITS / SQRTDVISITS $XLIST, vce(robust)
# nl (DVISITS = exp({xb: $XLIST one})), vce(robust)
# ```

# %%
d["BINARYVISIT"] = (d.DVISITS > 0).astype(float)
fb = "BINARYVISIT ~ " + " + ".join(X)
sec3_7_cloglog = sp.cloglog(fb, data=d, robust="robust")
sec3_7_probit = sp.probit(fb, data=d, robust="robust")
sec3_7_logit = sp.logit(fb, data=d, robust="robust")
d["DVISITS8ormore"] = d.DVISITS.clip(upper=8)
op = sp.oprobit("DVISITS8ormore ~ " + " + ".join(X), data=d, robust="robust")
cuts = [c for c in op.params.index if c.startswith("/cut")]
sec3_7_oprobit = relabel(op, [f"DVISITS8ormore_{v}" for v in X] + [f"/_{c[1:]}" for c in cuts], X + cuts)
rmse = float(np.sqrt((np.asarray(sp.regress(f, data=d).residuals()) ** 2).sum() / (n - k)))  # e(rmse)
sec3_7_oprobit_rescaled = vec({v: op.params[v] * rmse for v in X})
sec3_7_ols_y = sec3_6_ols
d["LNDVISITS"] = np.log(d.DVISITS + 0.1)
d["SQRTDVISITS"] = np.sqrt(d.DVISITS)
sec3_7_ols_lny = sp.regress("LNDVISITS ~ " + " + ".join(X), data=d, robust="hc1")
sec3_7_ols_sqrty = sp.regress("SQRTDVISITS ~ " + " + ".join(X), data=d, robust="hc1")
nlfit = sp.nls(lambda c, data: np.exp(sum(c[v] * data[v] for v in X) + c["one"]), d, y="DVISITS",
               start={**{v: 0.0 for v in X}, "one": 0.0}, vce="robust")
sec3_7_nls = relabel(nlfit, [f"xb_{v}" for v in X + ["one"]], X + ["one"])
print(pd.DataFrame({"cloglog": sec3_7_cloglog.params, "Poisson": pr.params}).round(3))
