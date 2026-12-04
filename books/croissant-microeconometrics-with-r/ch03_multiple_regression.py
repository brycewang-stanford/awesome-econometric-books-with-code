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
# # Chapter 3 — Multiple regression model
#
# Croissant, *Microeconometrics with R* (2025), Chapter 3, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm()`, `summary()`, `confint()` | `sp.regress`, `.conf_int()` | `regress` |
# | sum of two coefficients by hand | `sp.lincom` | `lincom` |
# | `car::linearHypothesis()` | `sp.test` | `test` |
# | `rsq()`, `ftest()` | `.r2`, `.r2_adj`, `diagnostics["F-statistic"]` | `e(r2)`, `e(r2_a)`, `e(F)` |
# | `clm(ols_unconst, R)`, `systemfit(restrict.matrix = R)` | `sp.cnsreg` on the stacked system | `cnsreg` on the stacked system |
#
# The Solow model of Mankiw, Romer and Weil on the `growth` data, then a
# translog cost function with its two share equations (`apples`). Not
# compared: the matrix algebra of Sections 3.2–3.3 (`solve`, `crossprod`,
# QR) that reproduces `lm()`'s coefficients, and the confidence ellipse.
#
# Original code for this chapter:
# [`multiple_regression.qmd`](original/chapters/multiple_regression.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mx_data import read_data
from mxfit import scalars, lc, resid, vc

growth = read_data("growth")
growth["v"] = growth.popgwth + 0.05
growth = growth.rename(columns={"inv": "i", "school": "e"})
for c in ("gdp85", "i", "v", "e"):
    growth["l" + c] = np.log(growth[c])

# %% [markdown]
# ## 3.4 Computation with R
#
# R: `lm(log(gdp85) ~ log(i) + log(v), growth)`, all 121 countries with data.

# %%
sec3_4_full = sp.regress("lgdp85 ~ li + lv", data=growth)
print(sec3_4_full.summary())

# %% [markdown]
# ## 3.5 Properties of the estimators
#
# The book drops the oil producers and the countries with poor data.

# %%
growth_sub = growth[~growth.group.isin(["oil", "lqdata"])].copy()
slw_tot = sp.regress("lgdp85 ~ li + lv", data=growth_sub)
sec3_5_sub = slw_tot
print(slw_tot.summary())

# %% [markdown]
# ## 3.6 Confidence interval and test
#
# `confint()`, the t statistics of `beta_i = 0.5` and `beta_v = -0.5`, the
# model with these two constraints imposed, and the test of
# `beta_i + beta_v = 0` by hand, with `sp.lincom` and by reparametrising.

# %%
ci = slw_tot.conf_int(alpha=0.05)
sec3_6_confint = scalars(**{f"{k}_{j}": ci.iloc[r, c] for r, k in enumerate(["cons", "li", "lv"])
                            for c, j in enumerate(["lo", "hi"])})
b, se = slw_tot.params, slw_tot.std_errors
t_i = (b["li"] - 0.5) / se["li"]
t_v = (b["lv"] + 0.5) / se["lv"]
sec3_6_t = scalars(t_i=t_i, t_v=t_v)

growth_sub["lgdp85b"] = np.log(growth_sub.gdp85 * np.sqrt(growth_sub.v / growth_sub.i))
sec3_6_constr = sp.regress("lgdp85b ~ li + lv", data=growth_sub)

sec3_6_sum = lc(sp.lincom(slw_tot, "li + lv"))
s = sp.lincom(slw_tot, "li + lv")
sec3_6_sum_t = scalars(t=s["estimate"] / s["se"],
                       p=2 * stats.t.sf(abs(s["estimate"] / s["se"]), slw_tot.df_resid))
growth_sub["lvi"] = np.log(growth_sub.v / growth_sub.i)
sec3_6_repar = sp.regress("lgdp85 ~ li + lvi", data=growth_sub)

# %% [markdown]
# The joint hypothesis `beta_i = 0.5, beta_v = -0.5`: the sum of the
# squared t statistics, the F statistic that corrects it for the
# correlation of the two estimates, and `sp.test`.

# %%
lmf = growth_sub.dropna(subset=["lgdp85", "li", "lv"])
r_iv = np.corrcoef(lmf.li, lmf.lv)[0, 1]
Fstat = (t_i ** 2 + t_v ** 2 + 2 * r_iv * t_i * t_v) / (1 - r_iv ** 2) / 2
sec3_6_joint = scalars(St2=t_i ** 2 + t_v ** 2, Mt2=(t_i ** 2 + t_v ** 2) / 2, r_iv=r_iv, F=Fstat)
sec3_6_joint_test = sp.test(slw_tot, ["li = 0.5", "lv = -0.5"])["statistic"]

# %% [markdown]
# The augmented model with human capital, `y ~ i + v + e` (logs), and the
# two constraints `i + v + e = 0` and `e = 2 i - 1`: constrained and
# unconstrained reparametrised regressions, then the Wald (F), likelihood
# ratio and score statistics.

# %%
g2 = growth_sub.dropna(subset=["lgdp85", "li", "lv", "le"]).copy()
g2["y"], g2["ii"], g2["vv"], g2["ee"] = g2["lgdp85"], g2["li"], g2["lv"], g2["le"]
mrw2 = sp.regress("y ~ ii + vv + ee", data=g2)
sec3_6_mrw = mrw2
g2["y2"] = g2.y + g2.ee - g2.vv
g2["i2"] = g2.ii + 2 * g2.ee - 3 * g2.vv
g2["e2"] = g2.ee - g2.vv
mrw_c = sp.regress("y2 ~ i2", data=g2)
mrw_nc = sp.regress("y2 ~ i2 + e2 + vv", data=g2)
sec3_6_mrw_c, sec3_6_mrw_nc = mrw_c, mrw_nc
tt = mrw_nc.tvalues
appr = tt["e2"] ** 2 + tt["vv"] ** 2
sec3_6_approx = scalars(chisq=appr, F=appr / 2, p_chisq=stats.chi2.sf(appr, 2),
                        p_F=stats.f.sf(appr / 2, 2, 71))
sec3_6_wald = sp.test(mrw2, ["ii + vv + ee = 0", "ee = 2*ii - 1"])["statistic"]
dev_c = float((resid(mrw_c) ** 2).sum())
dev_2 = float((resid(mrw2) ** 2).sum())
sig2 = dev_2 / mrw2.df_resid
sec3_6_lr = (dev_c - dev_2) / sig2 / 2

ec = resid(mrw_c)
Z1 = np.column_stack([np.ones(len(g2)), g2.i2])
X2 = g2[["e2", "vv"]].to_numpy()
M1X2 = X2 - Z1 @ np.linalg.lstsq(Z1, X2, rcond=None)[0]
g = X2.T @ ec
sig_c2 = dev_c / mrw_c.df_resid
sec3_6_score = float(g @ np.linalg.solve(M1X2.T @ M1X2, g)) / sig_c2 / 2

# %% [markdown]
# R², adjusted R² and the F statistic of the Solow regression; the
# Frisch–Waugh regression of the residuals of `y2`, `e2` and `v` on `i2`
# (no intercept) gives the coefficients of `mrw_nc`, and its F statistic is
# the F test of the two constraints.

# %%
d = slw_tot.diagnostics
sec3_6_fit = scalars(r2=slw_tot.r2, r2_adj=slw_tot.r2_adj, F=d["F-statistic"])
for v in ("y2", "e2", "vv"):
    g2[v + "b"] = resid(sp.regress(f"{v} ~ i2", data=g2))
sec3_6_fwl = sp.regress("y2b ~ e2b + vvb - 1", data=g2)
sec3_6_fwl_F = sec3_6_fwl.diagnostics["F-statistic"]

# %% [markdown]
# ## 3.7 System estimation and constrained least squares
#
# A translog cost function and the labour and materials share equations,
# apple producers in 1985. The three equations are stacked and estimated
# by OLS, then with the six cross-equation constraints of symmetry
# (`clm()` in the book; `systemfit` gives the same coefficients).

# %%
apples = read_data("apples")
a = apples[apples.year == 1985].copy()
ap = pd.DataFrame(index=a.index)
y = a.otherprod + a.apples
ct = a.capital + a.labor + a.materials
ap["sl"] = a.labor / ct
ap["sm"] = a.materials / ct
pk = np.log(a.pc / a.pc.mean())
ap["pl"] = np.log(a.pl / a.pl.mean()) - pk
ap["pm"] = np.log(a.pm / a.pm.mean()) - pk
ap["ct"] = np.log(ct / ct.mean()) - pk
ap["y"] = np.log(y / y.mean())
ap["y2"] = 0.5 * ap.y ** 2
ap["pl2"] = 0.5 * ap.pl ** 2
ap["pm2"] = 0.5 * ap.pm ** 2
ap["plm"] = ap.pl * ap.pm
n = len(ap)
cost_x = ["y", "y2", "pl", "pm", "pl2", "plm", "pm2"]
blocks = []
for eq, resp, xs in (("cost", "ct", cost_x), ("sl", "sl", ["pl", "pm"]), ("sm", "sm", ["pl", "pm"])):
    blk = pd.DataFrame({"response": ap[resp].to_numpy()})
    for e2, _, xs2 in (("cost", None, cost_x), ("sl", None, ["pl", "pm"]), ("sm", None, ["pl", "pm"])):
        blk[f"{e2}_cst"] = float(e2 == eq)
        for x in xs2:
            blk[f"{e2}_{x}"] = ap[x].to_numpy() if e2 == eq else 0.0
    blocks.append(blk)
stack = pd.concat(blocks, ignore_index=True)
cols = [c for c in stack.columns if c != "response"]
sec3_7_ols = sp.regress("response ~ " + " + ".join(cols) + " - 1", data=stack)
cons = ["cost_pl = sl_cst", "cost_pm = sm_cst", "cost_pl2 = sl_pl", "cost_plm = sl_pm",
        "cost_plm = sm_pl", "cost_pm2 = sm_pm"]
sec3_7_cls = sp.cnsreg("response ~ " + " + ".join(cols) + " - 1", data=stack, constraints=cons)
print(sec3_7_cls.summary())
