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
# # Chapter 6 — Non-spherical disturbances
#
# Croissant, *Microeconometrics with R* (2025), Chapter 6, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm()`, `lmtest::bptest(studentize = FALSE)` | `sp.regress` + auxiliary regression | `regress`, `estat hettest` |
# | `plm::plmtest(type = "bp")` | `sp.panel(method="re").bp_lm_test()` | `xttest0` |
# | `sandwich::vcovHC(type = "HC0" / "HC3")` | `sp.regress(robust="hc0" / "hc3")` | `vce(robust)` rescaled / `vce(hc3)` |
# | `vcovCL(type = "HC0", cadjust = FALSE)` | `sp.regress(cluster=)` rescaled to CR0 | `vce(cluster)` rescaled |
# | `lm(weights = cust)` | `sp.regress(weights=)` | `regress [aw=cust]` |
# | `plm(model = "random", random.method = "walhus")` | `sp.panel(method="re", random_method="walhus")` | quasi-demeaning by hand (no Stata command) |
# | `pglm(family = gaussian)` (ML random effects) | `sp.mixed(method="ml")` | `xtreg, mle` |
# | `plm(model = "random")` (Swamy–Arora) | `sp.panel(method="re")` | `xtreg, re` |
# | `systemfit(method = "SUR", restrict.matrix =)` | Cholesky transform + `sp.cnsreg` | same + `cnsreg` |
#
# Not compared: the LaTeX displays of the meat matrix and
# `pdim()`. In the `twins` regressions, `poly(age, 2)`'s orthogonal
# polynomial is replaced by the raw `age` and `age2`: the fit, the
# residuals, the `educ` coefficient and every test are the same; only
# the coefficients on the age terms and the intercept are expressed in
# another basis.
#
# Original code for this chapter:
# [`non_spherical.qmd`](original/chapters/non_spherical.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars, resid, fitted, vc, with_se

# %% [markdown]
# ## 6.2 Testing for heteroskedasticity
#
# Electricity demand in 42 British towns (`uk_elec`). The variance is
# supposed to be inversely proportional to the number of customers: the
# Breusch–Pagan statistic (half the explained sum of squares of the
# regression of $1 - \hat\epsilon^2/\hat\sigma^2$ on $1/\mathrm{cust}$) and
# its $N R^2$ version.

# %%
uk = read_data("uk_elec")
uk["imc6"] = 1 / uk.mc6
uk["icust"] = 1 / uk.cust
lm_elec = sp.regress("kwh ~ inc + imc6 + gas6 + cap", data=uk)
sec6_2_lm_elec = lm_elec
e = resid(lm_elec)
uk["f"] = 1 - e**2 / np.mean(e**2)
aux = sp.regress("f ~ icust", data=uk)
sec6_2_bp_elec = scalars(bp1=np.sum(fitted(aux) ** 2) / 2, bp2=len(uk) * aux.r2)
sec6_2_bp_elec.params

# %% [markdown]
# Earnings of twins (`twins`): the Breusch–Pagan test of individual
# (family) effects, by hand from the OLS residuals and with
# `bp_lm_test()`; the same test for Tobin's q investment equation.

# %%
twins = read_data("twins")
twins["lnearn"] = np.log(twins.earning)
twins["age2"] = twins.age**2
lm_twins = sp.regress("lnearn ~ age + age2 + educ", data=twins)
sec6_2_lm_twins = lm_twins
twins["e"] = resid(lm_twins)
twins["Be"] = twins.groupby("family").e.transform("mean")
N_tw, T_tw = twins.family.nunique(), 2
bp = 0.5 * T_tw * N_tw / (T_tw - 1) * (T_tw * np.sum(twins.Be**2) / np.sum(twins.e**2) - 1) ** 2
re_tw = sp.panel(twins, "lnearn ~ age + age2 + educ", entity="family", time="twin", method="re")
tobinq = read_data("tobinq")
gls_q = sp.panel(tobinq, "ikn ~ qn", entity="cusip", time="year", method="re")
sec6_2_plmtest = scalars(twins_hand=bp, twins=re_tw.bp_lm_test()["statistic"],
                         tobinq=gls_q.bp_lm_test()["statistic"])
sec6_2_plmtest.params

# %% [markdown]
# Apple producers' translog cost system (§3.7): the constrained OLS
# residuals of the three equations, their covariance and correlation
# matrices, and the Breusch–Pagan test that the correlations are zero.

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
ap["y2"] = 0.5 * ap.y**2
ap["pl2"] = 0.5 * ap.pl**2
ap["pm2"] = 0.5 * ap.pm**2
ap["plm"] = ap.pl * ap.pm
N_ap = len(ap)
cost_x = ["y", "y2", "pl", "pm", "pl2", "plm", "pm2"]
eqs = (("cost", "ct", cost_x), ("sl", "sl", ["pl", "pm"]), ("sm", "sm", ["pl", "pm"]))
blocks = []
for eq, resp, _ in eqs:
    blk = pd.DataFrame({"response": ap[resp].to_numpy()})
    for e2, _, xs2 in eqs:
        blk[f"{e2}_cst"] = float(e2 == eq)
        for x in xs2:
            blk[f"{e2}_{x}"] = ap[x].to_numpy() if e2 == eq else 0.0
    blocks.append(blk)
stack = pd.concat(blocks, ignore_index=True)
cols = [c for c in stack.columns if c != "response"]
form = "response ~ " + " + ".join(cols) + " - 1"
cons = ["cost_pl = sl_cst", "cost_pm = sm_cst", "cost_pl2 = sl_pl", "cost_plm = sl_pm",
        "cost_plm = sm_pl", "cost_pm2 = sm_pm"]
ols_const = sp.cnsreg(form, data=stack, constraints=cons)
EPS = resid(ols_const).reshape(3, N_ap).T
Sigma = EPS.T @ EPS / N_ap
sd = np.sqrt(np.diag(Sigma))
d = Sigma / np.outer(sd, sd)
r = d[np.triu_indices(3, 1)]
sec6_2_sur_bp = scalars(s11=Sigma[0, 0], s22=Sigma[1, 1], s33=Sigma[2, 2], r12=r[0], r13=r[1], r23=r[2],
                        bp=N_ap * np.sum(r**2))
sec6_2_sur_bp.params

# %% [markdown]
# ## 6.3 Robust inference
#
# Urban density gradient (`urban_gradient`): log density on the distance
# to the centre; the HC0 standard error of the slope and the clustered
# (by metropolitan area) one without small-sample adjustment (CR0).
# StatsPAI's `cluster=` applies Stata's $\frac{G}{G-1}\frac{N-1}{N-K}$, so
# that factor is taken out.

# %%
ug = read_data("urban_gradient")
ug["ldens"] = np.log(ug.population / ug.area)
ols_ug = sp.regress("ldens ~ distance", data=ug)
sec6_3_ols_ug = ols_ug
hc0 = sp.regress("ldens ~ distance", data=ug, robust="hc0")
cl = sp.regress("ldens ~ distance", data=ug, cluster="msa")
G_, N_, K_ = ug.msa.nunique(), len(ug), 2
sec6_3_ug_hc0 = hc0
sec6_3_ug_cr0 = with_se(cl, cl.std_errors * np.sqrt((G_ - 1) / G_ * (N_ - K_) / (N_ - 1)))
sec6_3_ug_cr0.std_errors

# %% [markdown]
# HC0 and HC3 (`vcovHC()`'s default) for the electricity demand, and the
# twins' earnings equation with family-clustered CR0 standard errors.

# %%
sec6_3_elec_hc0 = sp.regress("kwh ~ inc + imc6 + gas6 + cap", data=uk, robust="hc0")
sec6_3_elec_hc3 = sp.regress("kwh ~ inc + imc6 + gas6 + cap", data=uk, robust="hc3")
clt = sp.regress("lnearn ~ age + age2 + educ", data=twins, cluster="family")
N_, K_ = len(twins), 4
sec6_3_twins_cr0 = with_se(clt, clt.std_errors * np.sqrt((N_tw - 1) / N_tw * (N_ - K_) / (N_ - 1)))
sec6_3_twins_cr0.std_errors

# %% [markdown]
# ## 6.4 Generalized least squares
#
# Weighted least squares for the electricity demand, by transforming the
# variables with $\sqrt{\mathrm{cust}}$ and with `weights=`.

# %%
sq = np.sqrt(uk.cust)
wd = pd.DataFrame({"kwh": uk.kwh * sq, "sq": sq, "inc": uk.inc * sq, "imc6": uk.imc6 * sq,
                   "gas6": uk.gas6 * sq, "cap": uk.cap * sq})
sec6_4_wls_elec = sp.regress("kwh ~ sq + inc + imc6 + gas6 + cap - 1", data=wd)
sec6_4_wls_elec2 = sp.regress("kwh ~ inc + imc6 + gas6 + cap", data=uk, weights="cust")
sec6_4_wls_elec2.params

# %% [markdown]
# Random effects for the twins: Wallace and Hussain's variance components
# (from the OLS residuals, between and within), $\theta$, and GLS.
# `sp.panel(random_method="walhus")` is plm's estimator; Stata has no
# Wallace–Hussain option, so the do-file computes the components by hand
# and runs OLS on the quasi-demeaned data, as the book does.

# %%
re_wh = sp.panel(twins, "lnearn ~ age + age2 + educ", entity="family", time="twin", method="re",
                 random_method="walhus")
s2eta, s2nu = re_wh.model_info["sigma_u"] ** 2, re_wh.model_info["sigma_e"] ** 2
sec6_4_walhus = scalars(s2iota=s2nu + T_tw * s2eta, s2nu=s2nu, s2eta=s2eta, theta=re_wh.model_info["theta"])
nm_wh = {"Intercept": "one"}
sec6_4_gls_twins = Fit(re_wh.params.rename(nm_wh), re_wh.std_errors.rename(nm_wh), int(re_wh.nobs))
print(re_wh.summary())

# %% [markdown]
# Maximum-likelihood random effects (`pglm(family = gaussian)`): the
# Gaussian linear mixed model with a random intercept per family,
# fitted by maximum likelihood (not REML), as `xtreg, mle` does.

# %%
mlre = sp.mixed(twins, "lnearn", ["age", "age2", "educ"], "family", method="ml")
vcomp = mlre.variance_components
sec6_4_ml_twins = scalars(cst=mlre.params["_cons"], age=mlre.params["age"], age2=mlre.params["age2"],
                          educ=mlre.params["educ"], sd_id=np.sqrt(vcomp["var(_cons)"]),
                          sd_idios=np.sqrt(vcomp["var(Residual)"]), lnl=mlre.log_likelihood)
sec6_4_ml_twins.params

# %% [markdown]
# Tobin's q: the Swamy–Arora random-effects model, its variance
# components and $\theta$, and the pooled OLS with clustered standard
# errors (`vcovCL`'s default, Stata's adjustment).

# %%
sec6_4_gls_q = gls_q
mi = gls_q.model_info
sec6_4_ercomp_q = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"], theta=mi["theta"])
sec6_4_ols_q_cl = sp.regress("ikn ~ qn", data=tobinq, cluster="cusip")
print(gls_q.summary())

# %% [markdown]
# Seemingly unrelated regressions for the translog cost system: the
# system is premultiplied by the Cholesky factor of $\hat\Sigma^{-1}$ and
# estimated by constrained OLS; then the Allen elasticities of
# substitution from the share-equation coefficients.

# %%
V = np.linalg.cholesky(np.linalg.inv(Sigma)).T  # upper, V'V = Sigma^-1 (R's chol)
arr = stack.to_numpy().reshape(3, N_ap, -1)
tr = np.einsum("ij,jnk->ink", V, arr).reshape(3 * N_ap, -1)
stack_t = pd.DataFrame(tr, columns=stack.columns)
sur = sp.cnsreg(form, data=stack_t, constraints=cons)
sec6_4_sur = sur
b = sur.params
B = np.array([[b["sl_pl"], b["sm_pl"]], [b["sl_pm"], b["sm_pm"]]])
add = -B.sum(1)
B = np.block([[B, add[:, None]], [add[None, :], np.array([[-add.sum()]])]])
shares = np.array([ap.sl.mean(), ap.sm.mean(), 1 - ap.sl.mean() - ap.sm.mean()])
el = B / np.outer(shares, shares) + 1
el[np.diag_indices(3)] -= 1 / shares
lab = "lmk"
sec6_4_elast = scalars(**{f"e_{lab[i]}{lab[j]}": el[i, j] for i in range(3) for j in range(3)})
print(sur.summary())
