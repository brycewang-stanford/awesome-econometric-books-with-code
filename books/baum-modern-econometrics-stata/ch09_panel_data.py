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
# # Chapter 9 — Panel-data models
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch9.do`](original/ch9.do); the Stata
# reference run is [`stata/ch09.do`](stata/ch09.do). Results are numbered
# `ex9_1`, `ex9_2`, ... in the order of the do-file.
#
# Two commands of the book are new in Stata 19. `xtreg ..., cre` (correlated
# random effects) is the Mundlak regression, `sp.panel(method="mundlak")`;
# the Stata 18 reference adds the panel means by hand. `xtreg ..., fe
# absorb(year ind_code)` gives the same estimates as the fixed-effects
# regression with year and industry dummies.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from scipy.linalg import block_diag
from bm_data import read, webuse
from bmfit import Fit, f32, ordered, scalars, summ, test_dict, vec


def fac(model, var):
    """The dummy coefficients of factor ``var``: ``sp.panel`` labels them
    ``year[1983.0]`` (StatsPAI 1.47) or ``C(year)[T.1983.0]`` (later)."""
    return [t for t in model.params.index if t.startswith((f"{var}[", f"C({var})["))]


# %% [markdown]
# ## Describing a panel: `xtsum`

# %%
traffic = read("traffic")
# Stata: xtsum fatal beertax spircons unrate perincK state year
# (sp.xtsum fails when the panel variable itself is in the list, so state is left out)
xs = sp.xtsum(traffic, ["fatal", "beertax", "spircons", "unrate", "perincK", "year"], id="state")
print(xs.round(4))
vals = {}
for v in ["fatal", "beertax", "spircons", "unrate", "perincK"]:
    o, b, w = xs.loc[(v, "overall")], xs.loc[(v, "between")], xs.loc[(v, "within")]
    vals.update({f"mean_{v}": o["mean"], f"sd_{v}": o["sd"], f"sdb_{v}": b["sd"],
                 f"sdw_{v}": w["sd"], f"min_{v}": o["min"], f"max_{v}": o["max"],
                 f"minb_{v}": b["min"], f"maxb_{v}": b["max"], f"minw_{v}": w["min"],
                 f"maxw_{v}": w["max"]})
ex9_1 = scalars(**vals)

# %% [markdown]
# ## Fixed effects, between and random effects

# %%
f = "fatal ~ beertax + spircons + unrate + perincK"
# Stata: xtreg fatal beertax spircons unrate perincK, fe
ex9_2 = sp.panel(traffic, f, entity="state", time="year", method="fe")
print(ex9_2.summary())
# sigma_u: the standard deviation of the estimated state effects
# u_i = ȳ_i − x̄_i'b − _cons, one per state; sigma_e: the root mean
# squared error with N − n − k degrees of freedom
xv = ["beertax", "spircons", "unrate", "perincK"]
b2 = ex9_2.params[xv]
means = traffic.groupby("state")[["fatal"] + xv].transform("mean")
cons = traffic["fatal"].mean() - traffic[xv].mean() @ b2
u_i = means["fatal"] - means[xv] @ b2 - cons
e_it = traffic["fatal"] - traffic[xv] @ b2 - cons - u_i
sigma_u = float(u_i.groupby(traffic["state"]).first().std(ddof=1))
sigma_e = float(np.sqrt(np.sum(e_it ** 2) / (len(traffic) - traffic["state"].nunique() - len(xv))))
ftest = ex9_2.f_test_effects()
ex9_2_stats = scalars(sigma_u=sigma_u, sigma_e=sigma_e,
                      rho_fe=sigma_u ** 2 / (sigma_u ** 2 + sigma_e ** 2), r2_w=ex9_2.r2,
                      F_f=ftest["statistic"])
print(ex9_2_stats.params)

# %%
# Stata: xtreg fatal beertax spircons unrate perincK i.year, fe; testparm i.year
ex9_3 = sp.panel(traffic, f + " + C(year)", entity="state", time="year", method="fe")
years = fac(ex9_3, "year")
ex9_3_test = test_dict(ex9_3.test(years))
# Stata: xtreg ..., be
ex9_4 = sp.panel(traffic, f, entity="state", time="year", method="be")
# Stata: xtreg ..., re
ex9_5 = sp.panel(traffic, f, entity="state", time="year", method="re")
mi = ex9_5.model_info
ex9_5_stats = scalars(sigma_u=mi["sigma_u"], sigma_e=mi["sigma_e"], theta=mi["theta"])
print(sp.esttab(ex9_2, ex9_4, ex9_5, se=True))

# %%
# Stata: hausman fix ran
h = sp.hausman(ex9_2, ex9_5)
ex9_6 = scalars(chi2=h["statistic"], df=h["df"], p=h["pvalue"])
print(h["table"])

# %% [markdown]
# ## Correlated random effects (Mundlak)

# %%
# Stata 19: xtreg fatal beertax spircons unrate perincK i.year i.reg, cre
mund = sp.panel(traffic, f + " + C(year) + C(reg)", entity="state", time="year", method="mundlak")
ex9_7 = ordered(mund, "beertax", "spircons", "unrate", "perincK", *fac(mund, "year"), *fac(mund, "reg"),
                "_mean_beertax", "_mean_spircons", "_mean_unrate", "_mean_perincK")
print(ex9_7.params)
# Stata: test 2.reg 3.reg 4.reg  (a chi2 test after the random-effects fit)
regs = fac(mund, "reg")
r = mund.test(regs)
ex9_7_test = scalars(stat=r["chi2"], df=len(regs), p=stats.chi2.sf(r["chi2"], len(regs)))

# %% [markdown]
# ## Fixed effects with further absorbed factors

# %%
nlswork = webuse("nlswork")
# Stata 19: xtreg ln_wage south ttl_exp tenure i.occ_code, fe absorb(year ind_code)
fe8 = sp.panel(nlswork, "ln_wage ~ south + ttl_exp + tenure + C(occ_code) + C(year) + C(ind_code)",
               entity="idcode", time="year", method="fe")
ex9_8 = ordered(fe8, "south", "ttl_exp", "tenure", *fac(fe8, "occ_code"))
ex9_8_test = test_dict(fe8.test(fac(fe8, "occ_code")))
print(ex9_8.params.head(3), ex9_8_test.params)

# %% [markdown]
# ## Dynamic panels: difference and system GMM
#
# `xtabond2 fatal L.fatal spircons i.year, gmm(L.fatal) iv(spircons i.year)
# twostep robust noleveleq` is `sp.xtabond(..., twostep=True)`. With
# `i.year`, `xtabond2` drops the dummies that are collinear; which one goes
# is a normalisation of the year effects, so the dummies are passed here as
# regressors, without the ones Stata dropped. With `time_dummies=True`,
# difference GMM gives the same `L.fatal` and `spircons` coefficients under
# another normalisation; system GMM leaves out the 1983 dummy, which the
# level equation needs (see `ex9_10_td`).

# %%
traffic = traffic.sort_values(["state", "year"]).reset_index(drop=True)
for y in range(1982, 1989):
    traffic[f"y{y}"] = (traffic["year"] == y).astype(float)


def gmm_stats(res):
    mi = res.model_info
    return scalars(j=mi["hansen_stat"], jdf=mi["hansen_df"], ar1=mi["ar1_z"], ar2=mi["ar2_z"],
                   ninst=mi["n_instruments"])


def gmm_fit(res):
    t = res.detail.set_index("variable")
    return Fit(t["coefficient"], t["se"], int(res.model_info["n_obs"]))


diff = sp.xtabond(traffic, "fatal", x=["spircons", "y1983", "y1984", "y1985", "y1986", "y1988"],
                  id="state", time="year", lags=1, twostep=True, robust=True)
ex9_9, ex9_9_stats = gmm_fit(diff), gmm_stats(diff)
print(diff.detail)
td = sp.xtabond(traffic, "fatal", x=["spircons"], id="state", time="year", lags=1, twostep=True,
                robust=True, time_dummies=True)
print(td.detail)

# %%
# Stata: xtabond2 fatal L.fatal spircons i.year, gmm(L.fatal) iv(spircons i.year, eq(level)) twostep robust
sysg = sp.xtabond(traffic, "fatal", x=["spircons", "y1983", "y1985", "y1986", "y1987", "y1988"],
                  id="state", time="year", lags=1, twostep=True, robust=True, method="system",
                  iv_equation="level")
ex9_10, ex9_10_stats = gmm_fit(sysg), gmm_stats(sysg)
print(sysg.detail)
# The same with time_dummies=True: the 1983 dummy is missing
ex9_10_td = gmm_fit(sp.xtabond(traffic, "fatal", x=["spircons"], id="state", time="year", lags=1,
                               twostep=True, robust=True, method="system", iv_equation="level",
                               time_dummies=True))
print(ex9_10_td.params)

# %% [markdown]
# ## Seemingly unrelated regressions
#
# `sp.sureg` gives the two-step FGLS estimates. It has no cross-equation
# tests or constraints and does not return the joint covariance matrix, so
# the Wald test and the constrained fit (`sureg ..., c(1 2 3)`) are written
# out below: the GLS normal equations with `Σ` from the first-step OLS
# residuals (with the constraints imposed on that first step too, as Stata
# does), and the restricted estimator
# `b_c = b − A R'(R A R')⁻¹ R b`.

# %%
klem = read("4klem_wide_defl").sort_values("year").reset_index(drop=True)
ex9_11 = summ(klem, ["pi32d", "pk32d", "pl32d", "pe32d", "pm32d", "pi35d", "pe35d"])
eqs = {}
for i in range(32, 36):
    klem[f"L_pi{i}d"] = klem[f"pi{i}d"].shift(1)
    eqs[f"pi{i}d"] = (f"pi{i}d", [f"L_pi{i}d", f"pk{i}d", f"pl{i}d", f"pe{i}d", f"pm{i}d"])
klem_s = klem.dropna(subset=["L_pi32d"])
# Stata: sureg (pi32d L.pi32d pk32d pl32d pe32d pm32d) ... , corr
sur = sp.sureg(eqs, klem_s)
print(sur.summary())


def sur_eq(params, se, e, n):
    xs = eqs[e][1] + ["_cons"]
    return Fit(pd.Series([params[f"{e}:{x}"] for x in xs], index=xs),
               pd.Series([se[f"{e}:{x}"] for x in xs], index=xs), n)


n = len(klem_s)
ex9_12_pi32d, ex9_12_pi33d, ex9_12_pi34d, ex9_12_pi35d = (
    sur_eq(sur.params, sur.std_errors, e, n) for e in eqs)
# The Breusch-Pagan test of a diagonal Σ, from the OLS residuals (the Σ of the FGLS step)
Xs = [np.column_stack([klem_s[x].to_numpy(), np.ones(n)]) for _, (_, x) in eqs.items()]
ys = [klem_s[y].to_numpy() for _, (y, _) in eqs.items()]
U = np.column_stack([y - X @ np.linalg.lstsq(X, y, rcond=None)[0] for X, y in zip(Xs, ys)])
C = np.corrcoef(U.T)
bp_ols = n * np.sum(np.tril(C, -1) ** 2)
S = sur.sigma.to_numpy()
ex9_12_sigma = scalars(s11=S[0, 0], s21=S[1, 0], s44=S[3, 3], chi2bp=bp_ols)
print("Breusch-Pagan: OLS residuals", bp_ols, "| sp.sureg", sur.breusch_pagan["chi2"])

# %%
X, Y = block_diag(*Xs), np.concatenate(ys)
names = [f"{e}:{x}" for e, (_, xs) in eqs.items() for x in xs + ["_cons"]]
pos = {nm: j for j, nm in enumerate(names)}
R = np.zeros((3, X.shape[1]))
for r, i in enumerate([33, 34, 35]):
    R[r, pos["pi32d:pe32d"]], R[r, pos[f"pi{i}d:pe{i}d"]] = 1, -1


def gls(W, restrict):
    A = np.linalg.inv(X.T @ W @ X)
    b = A @ X.T @ W @ Y
    if not restrict:
        return b, A
    K = A @ R.T @ np.linalg.inv(R @ A @ R.T)
    return b - K @ R @ b, A - K @ R @ A


def sur_fit(restrict):
    b0, _ = gls(np.eye(len(Y)), restrict)
    U0 = (Y - X @ b0).reshape(len(eqs), n).T
    return gls(np.kron(np.linalg.inv(U0.T @ U0 / n), np.eye(n)), restrict)


b, V = sur_fit(False)
# a check of the hand-built FGLS against sp.sureg (they agree to ~3e-6 relative;
# the default rtol of 1e-5 is too tight across platforms' floating point)
assert np.allclose(b, sur.params[names].to_numpy(), rtol=1e-4)
# Stata: test ([pi32d]pe32d = [pi33d]pe33d) ([pi32d]pe32d = [pi34d]pe34d) ([pi32d]pe32d = [pi35d]pe35d)
w = float((R @ b) @ np.linalg.solve(R @ V @ R.T, R @ b))
ex9_13 = scalars(stat=w, df=3, p=stats.chi2.sf(w, 3))
# Stata: constraint define 1-3; sureg ..., c(1 2 3)
bc, Vc = sur_fit(True)
bc_s, se_c = pd.Series(bc, index=names), pd.Series(np.sqrt(np.diag(Vc)), index=names)
ex9_14_pi32d, ex9_14_pi33d, ex9_14_pi34d, ex9_14_pi35d = (sur_eq(bc_s, se_c, e, n) for e in eqs)
print(ex9_13.params, bc_s.filter(like=":pe"))

# %% [markdown]
# ## Rolling regressions
#
# `rolling _b, window(8): regress mvalue invest kstock time` on a panel
# moves the window within each company; `sp.rolling` runs on one series, so
# it is applied company by company. `rolling, saving()` stores the
# coefficients as floats.

# %%
grun = webuse("grunfeld")
grun = grun[grun["company"] < 5].sort_values(["company", "year"])
roll = pd.concat([sp.rolling("mvalue ~ invest + kstock + time", data=g.reset_index(drop=True),
                             window=8).assign(company=c, end=lambda d, g=g: g["year"].to_numpy()[d["end"]])
                  for c, g in grun.groupby("company")], ignore_index=True)
ex9_15_invest = vec(f32(roll["invest"]))
ex9_15_kstock = vec(f32(roll["kstock"]))
ex9_15_time = vec(f32(roll["time"]))
ex9_15_cons = vec(f32(roll["Intercept"]))
ex9_15_n = scalars(n=len(roll))
fig, axes = plt.subplots(1, 4, figsize=(11, 3), sharey=True)
for ax, (c, d) in zip(axes, roll.groupby("company")):
    ax.plot(d["end"], d["invest"]); ax.axhline(0, color="grey", lw=0.8)
    ax.set_title(f"company {int(c)}"); ax.set_xlabel("End year of rolling window")
axes[0].set_ylabel("Coefficient on current investment")
fig.suptitle("Moving coefficient of investment on market value")
plt.show()

# %%
PARITY_NOTES = {
    "ex9_4": "coefficients match; sp.panel(method='be') reports nobs = 48 (the panel means), xtreg, be e(N) = 336 observations",
    "ex9_10_td": "StatsPAI bug: system GMM with time_dummies=True leaves out the 1983 dummy that the level equation needs; ex9_10 passes the dummies by hand and matches",
    "ex9_7": "book: xtreg ..., cre (Stata 19); reference: the Mundlak regression with xtreg, re",
    "ex9_8": "book: xtreg ..., fe absorb(year ind_code) (Stata 19); reference: xtreg, fe with the dummies",
}
