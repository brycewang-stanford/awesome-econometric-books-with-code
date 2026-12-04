# %% [markdown]
# # Chapter 5 — Instrumental variables
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 5,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# The Oregon health insurance lottery (Finkelstein et al. 2012): the
# reduced form, the first stage, two-stage least squares by hand and by
# `ivregress`, and indirect least squares. The Hajj lottery (Clingingsmith
# et al. 2009): compliance and the characteristics of compliers by Abadie's
# kappa. Twins and fertility (Bhalotra and Clarke 2020): the effect of a
# twin birth on the number of children, by country-level fixed-effects
# regressions. Teaching at the Right Level (Duflo et al. 2024): 2SLS with
# covariates as a weighted average of covariate-specific IV estimates.
#
# The Bhalotra and Clarke data used here are the 10% sample of the
# authors' full file (the full file is 1.3 GB), so the twin estimates
# differ from those printed in the book; the Stata reference runs on the
# same 10% sample.
#
# Original code for this chapter: [`ch05.do`](original/ch05.do),
# [`ch05.py`](original/ch05.py) and [`ch05.R`](original/ch05.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import cl_data
from clfit import Fit, scalars, vec, coefs, f32

warnings.filterwarnings("ignore")

# %% [markdown]
# ## The Oregon health insurance experiment
#
# `Y`: any emergency-room visit in 12 months; `D`: ever on Medicaid; `Z`:
# selected in the lottery; `ddd*`: lottery-draw and household-size
# indicators. Survey weights and clustering by household throughout.
# ```stata
# rename (er_any_12m ohp_all_ever_survey treatment) (Y D Z)
# drop if Y == "NA"
# destring Y, replace
# reg Y Z ddd* [pw = weight_12m], vce(cluster household_id)
# ```

# %%
ok = cl_data.read("Finkelstein_et_al_2012.dta")
ok = ok.rename(columns={"er_any_12m": "Y", "ohp_all_ever_survey": "D", "treatment": "Z"})
ok["Y"] = pd.to_numeric(ok["Y"], errors="coerce")
ok = ok[ok["Y"].notna()].reset_index(drop=True)
ddd = [c for c in ok.columns if c.startswith("ddd")]
rhs = " + ".join(ddd)
kw = dict(weights="weight_12m", cluster="household_id")
ex5_1_itt = sp.regress(f"Y ~ Z + {rhs}", data=ok, **kw)
print(ex5_1_itt.summary())

# %% [markdown]
# Two-stage least squares by hand: the fitted first stage (stored as a
# float, as `predict` does) in place of `D`. The coefficient is 2SLS; the
# standard errors are not, since they ignore the first stage.

# %%
ex5_1_fs = sp.regress(f"D ~ Z + {rhs}", data=ok, **kw)
ok["D_hat"] = f32(ex5_1_fs.predict(ok))
ex5_1_manual = sp.regress(f"Y ~ D_hat + {rhs}", data=ok, **kw)
iv_fit = sp.ivreg(f"Y ~ (D ~ Z) + {rhs}", data=ok, **kw, small=False)
print(iv_fit.summary())
ex5_1_2sls = coefs(iv_fit, ["D"])

# %% [markdown]
# Indirect least squares: the reduced form over the first stage.

# %%
ex5_1_ils = scalars(itt=ex5_1_itt.params["Z"], fs=ex5_1_fs.params["Z"],
                    ils=ex5_1_itt.params["Z"] / ex5_1_fs.params["Z"])
print(f"indirect least squares: {ex5_1_ils.params['ils']:.5f}")

# %% [markdown]
# With a binary instrument and no covariates, 2SLS, the Wald estimator
# and the ratio of covariances are the same number.
# ```stata
# ivregress 2sls Y (D=Z)
# ```

# %%
ex5_2_iv = sp.ivreg("Y ~ (D ~ Z)", data=ok, small=False)
m = ok.groupby("Z")[["Y", "D"]].mean()
wald = (m.loc[1, "Y"] - m.loc[0, "Y"]) / (m.loc[1, "D"] - m.loc[0, "D"])
covr = np.cov(ok.Y, ok.Z)[0, 1] / np.cov(ok.D, ok.Z)[0, 1]
ex5_2_wald = scalars(wald=wald, cov_ratio=covr)
print(f"2SLS {ex5_2_iv.params['D']:.6f}; Wald {wald:.6f}; Cov(Y,Z)/Cov(D,Z) {covr:.6f}")

# %% [markdown]
# ## Who complies? The Hajj lottery
#
# ```stata
# rename (hajj2006 success) (D Z)
# reg D Z
# ```

# %%
hj = cl_data.read("Clingingsmith_et_al_2009.dta")[["success", "hajj2006", "female", "age", "urban", "literate"]]
hj = hj.rename(columns={"hajj2006": "D", "success": "Z"})
ex5_3_fs = sp.regress("D ~ Z", data=hj)
ex5_3_compliance = ex5_3_fs.params["Z"] + ex5_3_fs.params["Intercept"]
print(f"rate of Hajj among successful applicants: {ex5_3_compliance:.4f}")

# %% [markdown]
# Abadie's kappa: with the instrument's propensity score from a probit on
# the covariates, kappa = 1 - D(1-Z)/Pr(Z=0) - (1-D)Z/Pr(Z=1); the mean of
# kappa times a covariate over the mean of kappa is the compliers' mean of
# that covariate. (Stata stores the score, kappa and the kappa-weighted
# covariates as floats, which is mirrored here.)
# ```stata
# probit Z female age urban literate
# predict PrZ1, pr
# gen Kappa = 1 - ((D*(1-Z))/PrZ0) - (((1-D)*Z)/PrZ1)
# ```

# %%
hj["illiterate"] = 1 - hj.literate
hj["rural"] = 1 - hj.urban
ex5_3_probit = sp.probit("Z ~ female + age + urban + literate", data=hj)
hj["PrZ1"] = f32(ex5_3_probit.predict(hj))
hj["PrZ0"] = f32(1 - hj.PrZ1)
hj["Kappa"] = f32(1 - (hj.D * (1 - hj.Z)) / hj.PrZ0 - ((1 - hj.D) * hj.Z) / hj.PrZ1)
xvars = ["age", "female", "illiterate", "urban", "rural"]
full = hj[xvars].mean()
compliers = pd.Series({v: f32(hj[v] * hj.Kappa).mean() / hj.Kappa.mean() for v in xvars})
ex5_3_means = vec(np.column_stack([full, compliers]), "m")
print(pd.DataFrame({"Full sample": full, "Compliers": compliers}).round(3))

# %% [markdown]
# ## Twins and fertility
#
# The effect of a twin at the third birth on having at least j children,
# j = 4, ..., 11, in the developing-country (DHS) sample: survey weights,
# fixed effects for mother's age, country, year of birth, contraceptive
# intention, age and birth order, clustered by mother.
# ```stata
# reghdfe fert`j' twin_three_fam malec agefirstbirth [pw=sweight], ///
#     absorb(motherage num_cou year_birth num_contracep_intent age bord) vce(cluster id)
# ```

# %%
bc = cl_data.read("Bhalotra_Clarke_10percent_2020.dta")
for j in range(4, 12):
    bc[f"fert{j}"] = ((bc.fert >= j) & bc.fert.notna()).astype(float)
dhs = bc[(bc.datasource == "DHS") & (bc.three_plus == 1)].copy()
# encode: the empty string becomes missing
for v in ("_cou", "contracep_intent"):
    dhs[v] = dhs[v].replace("", np.nan).astype("category").cat.codes.replace(-1, np.nan)
rows = []
for j in range(4, 12):
    r = sp.feols(f"fert{j} ~ twin_three_fam + malec + agefirstbirth | motherage + _cou + year_birth + "
                 "contracep_intent + age + bord", data=dhs, weights="sweight", vcov={"CRV1": "id"})
    globals()[f"ex5_4_dhs_{j}"] = coefs(r, ["twin_three_fam"], nobs=int(r.nobs))
    rows.append((j, r.params["twin_three_fam"], r.std_errors["twin_three_fam"]))
dhs_tab = pd.DataFrame(rows, columns=["j", "b", "se"])

# %% [markdown]
# The same in the United States (NHIS), with fixed effects for mother's
# age, survey year, age at interview, region, race and child's sex,
# clustered by mother.

# %%
nhis = bc[(bc.datasource == "NHIS") & (bc.three_plus == 1)].copy()
rows = []
for j in range(4, 12):
    r = sp.feols(f"fert{j} ~ twin_three_fam + agefirstbirth | motherage + surveyyear + ageinterview + "
                 "region + motherrace + childsex", data=nhis, weights="sweight", vcov={"CRV1": "mid"})
    globals()[f"ex5_4_nhis_{j}"] = coefs(r, ["twin_three_fam"], nobs=int(r.nobs))
    rows.append((j, r.params["twin_three_fam"], r.std_errors["twin_three_fam"]))
nhis_tab = pd.DataFrame(rows, columns=["j", "b", "se"])

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, t, title in ((axes[0], dhs_tab, "DHS"), (axes[1], nhis_tab, "NHIS")):
    ax.plot(t.j, t.b, color="blue")
    ax.errorbar(t.j, t.b, yerr=1.96 * t.se, fmt="none", color="black", capsize=3)
    ax.axhline(0, color="red", ls="--")
    ax.set_xticks(t.j, [f"{j}+" for j in t.j])
    ax.set_title(title)
plt.show()

# %% [markdown]
# ## 2SLS as a weighted average of IV estimates
#
# Teaching at the Right Level: attending (`tarl`) instrumented by the
# school's assignment (`anytreat`), English and maths score at endline.
# ```stata
# keep if e2_testtaker==1
# ivregress 2sls e2_engmath_ASER_theta female i.strata (tarl=anytreat), cluster(schcode)
# ```

# %%
cols = ["e2_testtaker", "e2_engmath_ASER_theta", "female", "strata", "tarl", "anytreat", "schcode"]
du = cl_data.read("Duflo_et_al_2024.dta")[cols]
du = du[du.e2_testtaker == 1].reset_index(drop=True)
du = du.rename(columns={"e2_engmath_ASER_theta": "y"})
ex5_5_iv = sp.ivreg("y ~ (tarl ~ anytreat) + female + C(strata)", data=du, cluster="schcode", small=False)
ex5_5_iv = coefs(ex5_5_iv, ["tarl", "female"])

# %% [markdown]
# Instruments interacted with sex: 2SLS equals the IV estimates for girls
# and boys weighted by the share of each group times the variance of the
# fitted first stage within it.

# %%
du["Z1"] = du.anytreat * du.female
du["Z2"] = du.anytreat * (1 - du.female)
ex5_5_iv_sex = sp.ivreg("y ~ (tarl ~ Z1 + Z2) + female", data=du, cluster="schcode", small=False)
iv_sex = ex5_5_iv_sex.params["tarl"]
ex5_5_iv_sex = coefs(ex5_5_iv_sex, ["tarl", "female"])
iv1 = sp.ivreg("y ~ (tarl ~ anytreat)", data=du[du.female == 1], cluster="schcode", small=False).params["tarl"]
iv2 = sp.ivreg("y ~ (tarl ~ anytreat)", data=du[du.female == 0], cluster="schcode", small=False).params["tarl"]
fs = sp.regress("tarl ~ Z1 + Z2 + female", data=du)
dsub = du.dropna(subset=["Z1", "Z2", "female"])
dhat = f32(fs.predict(dsub))                       # predict Dhat (a float)
v1 = np.var(dhat[dsub.female.to_numpy() == 1], ddof=1)
v2 = np.var(dhat[dsub.female.to_numpy() == 0], ddof=1)
p1 = du.female.mean()
p2 = 1 - p1
vtot = p1 * v1 + p2 * v2
om1, om2 = p1 * v1 / vtot, p2 * v2 / vtot
ex5_5_weighted = scalars(iv_2sls=iv_sex, iv1=iv1, iv2=iv2, omega1=om1, omega2=om2, iv_weighted=iv1 * om1 + iv2 * om2)
print(f"2SLS {iv_sex:.5f}; weighted IV {iv1 * om1 + iv2 * om2:.5f}")

# %% [markdown]
# Saturated in strata x sex cells: an indicator `X` and an instrument
# `Z = X * anytreat` per cell, cells without variation in the instrument
# left out, as are cells 33 and 34 (stratum 17), which the book drops for
# having no variation in attendance by assignment. Rows with missing sex
# fall in no cell and stay in the sample, as in the book's code. The
# cell-specific IV estimates are just-identified with a constant, so each
# is the ratio of within-cell covariances, the same number `ivregress`
# returns.

# %%
strata = sorted(du.strata.unique())
cells = []
i = 1
for s in strata:
    for w in (0, 1):
        x = ((du.strata == s) & (du.female == w)).astype(float)
        sd = du.loc[x == 1, "anytreat"].std()
        if not (sd == 0) and i not in (33, 34):
            du[f"X{i}"], du[f"Z{i}"] = x, x * du.anytreat
            cells.append(i)
        i += 1
X = [f"X{i}" for i in cells]
Zs = [f"Z{i}" for i in cells]
ex5_5_iv_cells = sp.ivreg(f"y ~ (tarl ~ {' + '.join(Zs)}) + {' + '.join(X)}", data=du, cluster="schcode", small=False)
iv_cells = ex5_5_iv_cells.params["tarl"]
ex5_5_iv_cells = coefs(ex5_5_iv_cells, ["tarl"])


def wald_iv(d):
    return np.cov(d.y, d.anytreat)[0, 1] / np.cov(d.tarl, d.anytreat)[0, 1]


ivs = np.array([wald_iv(du[du[x] == 1]) for x in X])
fs_cells = sp.regress(f"tarl ~ {' + '.join(Zs + X)}", data=du)
du["Dhat"] = f32(fs_cells.predict(du))
V = np.array([du.loc[du[x] == 1, "Dhat"].var(ddof=1) for x in X])
P = np.array([du[x].mean() for x in X])
omega = P * V / (P * V).sum()
ex5_5_cells = scalars(iv_2sls=iv_cells, omega_sum=omega.sum(), iv_weighted=ivs @ omega)
print(f"weights sum to {omega.sum():.5f}; 2SLS {iv_cells:.5f}; weighted IV {ivs @ omega:.5f}")
