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
# # Module CM1 — Randomised controlled trials
#
# Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*,
# notebooks of module CM1 (book Chapter 2) with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
#
# * `python-rct-vaccines.ipynb` (Section 6.1): vaccine efficacy in the Salk
#   polio and Pfizer/BioNTech trials;
# * `python-sim-precision-adj.ipynb` (Section 6.2): regression adjustment in a
#   simulated experiment;
# * `python-rct-penn-precision-adj.ipynb` (Section 6.3): the Pennsylvania
#   re-employment bonus experiment.
#
# Stata reference: [`stata/ch06.do`](stata/ch06.do); run this script first, it
# writes the random draws, the simulated data and the Penn designs to the data
# cache.
#
# Original code for this chapter: [`CM1/`](original/CM1/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import patsy
import statspai as sp
from cml_data import read, save
from cmfit import RLasso, est, scalars


def quantile7(x, q):
    """numpy's default quantile (linear interpolation), written out for the do-file."""
    return float(np.quantile(x, q))


# %% [markdown]
# ## 6.1 Vaccine efficacy
#
# Effect per 100,000, its standard error and the efficacy
# VE = (RU − RV) / RU, with a normal-approximation bootstrap of VE
# (10,000 draws, seed 123; the draws are saved for the do-file).

# %%
def trial(NV, NU, cv, cu, *, name, binomial=False):
    RV, RU = cv / NV, cu / NU
    VE = (RU - RV) / RU
    effect = 1e5 * (RV - RU)
    var_rv, var_ru = RV * (1 - RV) / NV, RU * (1 - RU) / NU
    se = 1e5 * np.sqrt(var_rv + var_ru)
    np.random.seed(123)
    B = 10000
    if binomial:
        RVs = np.random.binomial(NV, RV, size=B) + 1e-10
        RUs = np.random.binomial(NU, RU, size=B) + 1e-10
        save(pd.DataFrame({"rv": RVs, "ru": RUs}), f"ch06_{name}_draws")
    else:
        zv, zu = np.random.normal(0, 1, B), np.random.normal(0, 1, B)
        save(pd.DataFrame({"zv": zv, "zu": zu}), f"ch06_{name}_draws")
        shift = 1e-10 if name == "pfizer_old" else 0.0
        RVs = RV + zv * np.sqrt(var_rv) + shift
        RUs = RU + zu * np.sqrt(var_ru) + shift
    VEs = (RUs - RVs) / RUs
    return scalars(ve=VE, effect=effect, se=se, lower=effect - 1.96 * se, upper=effect + 1.96 * se,
                   ve_q025=quantile7(VEs, .025), ve_q975=quantile7(VEs, .975), ve_q05=quantile7(VEs, .05))


sec6_1_polio = trial(200745, 201229, 33, 115, name="polio")
sec6_1_pfizer = trial(19965, 20172, 9, 169, name="pfizer")
sec6_1_pfizer_old = trial(3239 + 805, 3255 + 812, 1, 14 + 5, name="pfizer_old")
sec6_1_pfizer_old_binom = trial(3239 + 805, 3255 + 812, 1, 14 + 5, name="pfizer_old_binom", binomial=True)
pd.DataFrame({k: v.params for k, v in [("polio", sec6_1_polio), ("pfizer", sec6_1_pfizer),
                                       ("pfizer 65+", sec6_1_pfizer_old),
                                       ("pfizer 65+ binomial", sec6_1_pfizer_old_binom)]}).round(4)

# %% [markdown]
# Risk ratios with a 95% interval on the log scale (`Table2x2` in the
# notebook; Stata's `csi`).

# %%
def risk_ratio(a, n1, c, n0):
    rr = (a / n1) / (c / n0)
    s = np.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n0)
    return scalars(rr=rr, lower=rr * np.exp(-1.959963984540054 * s), upper=rr * np.exp(1.959963984540054 * s))


sec6_1_rr_pfizer = risk_ratio(9, 19965, 169, 20172)
sec6_1_rr_pfizer_old = risk_ratio(1, 3239 + 805, 19, 3255 + 812)
print(sec6_1_rr_pfizer.params.round(4).to_dict(), sec6_1_rr_pfizer_old.params.round(4).to_dict())

# %% [markdown]
# ## 6.2 Regression adjustment in a simulated experiment
#
# n = 1000, Z ~ N(0, 1), Y0 = −Z + noise, Y1 = Z + noise, 20% treated; the
# covariate is stored as 1 + Z. Classical difference in means (CL),
# additive adjustment (CRA) and interactive adjustment (IRA).

# %%
def gen_data(seed):
    np.random.seed(seed)
    n = 1000
    Z = np.random.normal(size=n)
    Y0 = -Z + np.random.normal(0, 0.1, size=n)
    Y1 = Z + np.random.normal(0, 0.1, size=n)
    D = np.random.binomial(1, .2, size=n)
    return pd.DataFrame({"Y": Y1 * D + Y0 * (1 - D), "D": D.astype(float), "Z": 1 + Z})


sim = gen_data(123)
save(sim, "ch06_sim")
sim["Zdemean"] = sim["Z"] - sim["Z"].mean()
sec6_2_cl = sp.regress("Y ~ D", data=sim, robust="hc0")
sec6_2_cra = sp.regress("Y ~ D + Z", data=sim, robust="hc0")
sec6_2_cra_dm = sp.regress("Y ~ D + Zdemean", data=sim, robust="hc0")
sec6_2_ira = sp.regress("Y ~ D + Zdemean + D:Zdemean", data=sim, robust="hc1")
n = len(sim)
J = np.mean(1 - sim["D"])
res_cra = np.asarray(sec6_2_cra_dm.residuals())
score = res_cra * (1 - sim["D"]) / J + sim["Zdemean"] * sec6_2_cra_dm.params["Zdemean"]
ira_hc0 = sp.regress("Y ~ D + Zdemean + D:Zdemean", data=sim, robust="hc0")
correction = np.var(sim["Zdemean"] * sec6_2_ira.params["D:Zdemean"]) / n
res_ira = np.asarray(sec6_2_ira.residuals())
score_ira = (res_ira * (1 - sim["D"]) + J * sim["Zdemean"] * sec6_2_ira.params["Zdemean"]) / J
sec6_2_corrected = scalars(cra_intercept_se=np.sqrt(np.mean(score ** 2) / n),
                           ira_d_se=np.sqrt(ira_hc0.std_errors["D"] ** 2 + correction),
                           ira_intercept_se=np.sqrt(np.mean(score_ira ** 2) / n))
sec6_2_corrected.params

# %% [markdown]
# Monte Carlo: 1,000 data sets (seeds 0–999); the spread of the three ATE
# and baseline estimates. The data sets are saved for the do-file.

# %%
reps = []
coefs = []
for it in range(1000):
    dd = gen_data(it)
    dd["Zdemean"] = dd["Z"] - dd["Z"].mean()
    reps.append(dd[["Y", "D", "Z"]].assign(rep=it))
    row = []
    for f in ["Y ~ D", "Y ~ D + Zdemean", "Y ~ D + Zdemean + D:Zdemean"]:
        r = sp.regress(f, data=dd, coef_only=True)
        row += [r.params["D"], r.params["Intercept"]]
    coefs.append(row)
save(pd.concat(reps, ignore_index=True)[["rep", "Y", "D", "Z"]], "ch06_sim_reps")
coefs = np.array(coefs)
sec6_2_mc = scalars(cl_ate_sd=coefs[:, 0].std(), cra_ate_sd=coefs[:, 2].std(), ira_ate_sd=coefs[:, 4].std(),
                    cl_base_sd=coefs[:, 1].std(), cra_base_sd=coefs[:, 3].std(), ira_base_sd=coefs[:, 5].std())
sec6_2_mc.params

# %% [markdown]
# ## 6.3 The Pennsylvania re-employment bonus experiment
#
# Treatment group 4 against the control group; outcome log unemployment
# duration. The controls are all pairwise interactions of 14 covariates
# (`dep` as a factor). The design is rank deficient; for the balance check
# the notebook keeps the columns whose QR pivot exceeds 1e-6.

# %%
penn = read("penn_jae.dat")
penn = penn[penn["tg"].isin([0, 4])].reset_index(drop=True)
penn["T4"] = (penn["tg"] == 4).astype(float)
penn["ly"] = np.log(penn["inuidur1"])
covs = "(female + black + othrace + C(dep) + q2 + q3 + q4 + q5 + q6 + agelt35 + agegt54 + durable + lusd + husd)**2"
X = patsy.dmatrix(covs, data=penn, return_type="dataframe")
Q, R = np.linalg.qr(X.to_numpy())
xS = X.iloc[:, np.where(np.abs(np.diag(R)) > 1e-6)[0]]
print(X.shape, xS.shape)

# %% [markdown]
# Covariate balance: T4 on the kept columns (HC1); the joint Wald test that
# all slopes are zero and the number of slopes that Holm's procedure rejects.

# %%
bal = pd.concat([penn[["T4"]], xS.drop(columns="Intercept").set_axis(
    [f"b{j}" for j in range(1, xS.shape[1])], axis=1)], axis=1)
save(bal, "ch06_penn_balance")
fit_bal = sp.regress("T4 ~ " + " + ".join(bal.columns[1:]), data=bal, robust="hc1")
pv = np.sort(fit_bal.pvalues.drop("Intercept").to_numpy())
m = len(pv)
holm = 0
for i in range(m):
    if pv[i] > 0.05 / (m - i):
        break
    holm += 1
sec6_3_balance = scalars(k=xS.shape[1], holm_rejections=holm)
print(sec6_3_balance.params.to_dict())

# %% [markdown]
# CL, CRA (additive) and IRA (interactive, controls demeaned) with HC0
# standard errors; the IRA standard error adds the variance of the fitted
# heterogeneity term, as in the notebook. The designs are rank deficient, with
# columns that are only nearly collinear, so the interactive estimate depends on
# which of them are dropped; `collinear="stata"` drops the ones that Stata's
# `regress` drops. (The notebook's statsmodels fit keeps singular values at
# rounding level and returns −1.1e7 for the interactive design.)

# %%
Xc = patsy.dmatrix("0 + " + covs, data=penn, return_type="dataframe")
Xc.columns = [f"x{t}" for t in range(1, Xc.shape[1] + 1)]
Xd = Xc - Xc.mean()
inter = Xd.mul(penn["T4"], axis=0)
inter.columns = [f"t{t}" for t in range(1, Xc.shape[1] + 1)]
Xcra = X.drop(columns="Intercept").set_axis([f"c{t}" for t in range(1, X.shape[1])], axis=1)
penn_design = pd.concat([penn[["ly"]], penn[["T4"]].set_axis(["bonus"], axis=1), Xd, inter, Xcra], axis=1)
save(penn_design, "ch06_penn")


yv = penn["ly"].to_numpy()
T4 = penn["T4"].to_numpy()
sec6_3_cl = sp.regress("ly ~ T4", data=penn, robust="hc0")
f = sp.regress("ly ~ bonus + " + " + ".join(Xcra), data=penn_design, robust="hc0", collinear="stata")
sec6_3_cra = est(f.params["bonus"], f.std_errors["bonus"])
f = sp.regress("ly ~ bonus + " + " + ".join([*Xd, *inter]), data=penn_design, robust="hc0", collinear="stata")
kept = [t for t in inter if t in f.params.index]
cate = inter[kept].to_numpy() @ f.params[kept].to_numpy()
sec6_3_ira = est(f.params["bonus"], np.sqrt(f.std_errors["bonus"] ** 2 + np.var(cate) / len(yv)))
pd.DataFrame({k: [v.params.iloc[-1] if k == "CL" else v.params["b"], v.std_errors.iloc[-1] if k == "CL" else v.std_errors["b"]]
              for k, v in [("CL", sec6_3_cl), ("CRA", sec6_3_cra), ("IRA", sec6_3_ira)]}, index=["estimate", "se"])

# %% [markdown]
# The same with the rigorous lasso (`post=False`; lassopack scheme, see
# Module PM2): the outcome residual from the lasso on the controls (CRA) or
# on the demeaned controls and their interactions with T4 (IRA), regressed
# on T4 − mean(T4) without a constant (HC0).

# %%
keep = Xc.columns[Xc.std() > 0]
Dres = T4 - T4.mean()


def resid_ols(yres):
    r = sp.regress("yres ~ Dres - 1", data=pd.DataFrame({"yres": yres, "Dres": Dres}), robust="hc0")
    return r.params["Dres"], r.std_errors["Dres"]


lasso_cra = RLasso().fit(Xc[keep], yv)
b, s = resid_ols(yv - lasso_cra.predict(Xc[keep]))
sec6_3_cra_lasso = est(b, s)
XI = pd.concat([Xd, inter], axis=1)
XI = XI.loc[:, XI.std() > 0]
lasso_ira = RLasso().fit(XI, yv)
b, s = resid_ols(yv - lasso_ira.predict(XI))
tcols = [c.startswith("t") for c in XI.columns]
cate = XI.loc[:, tcols].to_numpy() @ lasso_ira.coef_[tcols]
sec6_3_ira_lasso = est(b, np.sqrt(s ** 2 + np.var(cate) / len(yv)))
for iteration in ["hdm"]:
    l1 = RLasso(iteration=iteration).fit(Xc[keep], yv)
    l2 = RLasso(iteration=iteration).fit(XI, yv)
    print("book (hdm): CRA w lasso", resid_ols(yv - l1.predict(Xc[keep])),
          "IRA w lasso", resid_ols(yv - l2.predict(XI))[0])
print(sec6_3_cra_lasso.params["b"], sec6_3_ira_lasso.params["b"])

# %%
PARITY_NOTES = {
    "sec6_3_cra": "119-column design, rank deficient with nearly collinear columns: sp.regress is run with "
                  "collinear='stata', the rule by which regress omits columns. The do-file takes HC0 "
                  "standard errors from regress, vce(robust) by removing its factor n/e(df_r)",
    "sec6_3_ira": "as sec6_3_cra (242 columns, rank 203). sp.regress's default rule for collinear columns "
                  "(R's lm) gives -0.07550, numpy's pinv -0.07522, regress and collinear='stata' -0.07510",
}
