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
# # Chapter 4 — Instrumental Variables in Action
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 4, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: the 1980 census extract of Angrist and Krueger (1991), men born
# 1930–39 (`asciiqob.txt`, 329,509 men), and the JTPA experiment of Abadie,
# Angrist and Imbens (2002) (`jtpa.raw`), both from the Angrist Data Archive.
# Tables 4.1.3, 4.4.2–4.4.3 and 4.6.1 (Vietnam draft lottery, Angrist–Evans
# SAS files) and the Monte Carlo Figures 4.6.1–4.6.3 are not covered.
#
# Original code for this chapter: [`AK1991/`](original/AK1991/) and
# [`mc_2sls.do`](original/mc_2sls.do)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from mhe_data import read_data

# %% [markdown]
# ## Figure 4.1.1 — First stage and reduced form by quarter of birth
#
# Stata:
# ```stata
# gen yqob = yq(1900 + yob, qob)
# collapse (mean) educ lwklywge, by(yqob)
# ```

# %%
ak = read_data("asciiqob.txt")
cells = ak.groupby(["yob", "qob"])[["educ", "lwklywge"]].mean().reset_index()
ex4_1_1_ncells = len(cells)
for i, row in enumerate(cells.itertuples(), start=1):
    globals()[f"ex4_1_1_educ_{i}"] = row.educ
    globals()[f"ex4_1_1_lwage_{i}"] = row.lwklywge

t = 1900 + cells.yob + (cells.qob - 1) / 4
fig, axes = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
for ax, v, title in [(axes[0], "educ", "A. Average education by quarter of birth (first stage)"),
                     (axes[1], "lwklywge", "B. Average weekly wage by quarter of birth (reduced form)")]:
    ax.plot(t, cells[v], color="black", lw=0.8)
    for q in range(1, 5):
        sel = cells.qob == q
        ax.scatter(t[sel], cells.loc[sel, v], marker="s", s=18,
                   facecolors="black" if q == 1 else "white", edgecolors="black")
        for x, y in zip(t[sel], cells.loc[sel, v]):
            ax.annotate(str(q), (x, y), textcoords="offset points", xytext=(0, 5), fontsize=7, ha="center")
    ax.set_title(title, fontsize=10)
axes[0].set_ylabel("Years of education")
axes[1].set_ylabel("Log weekly earnings")
axes[1].set_xlabel("Year of birth")
plt.tight_layout()
plt.show()

# %% [markdown]
# Men born in the first quarter (filled squares) have less schooling and
# lower earnings: they could leave school at 16 having completed less of it.
#
# ## The dummies
#
# The do-file writes the dummies out, as `xi` would: year of birth (base
# 1930), state of birth (base: the lowest code), quarter of birth, and the
# quarter × year and quarter × state interactions (180 instruments in all).
# The StatsPAI formulas use the same columns.
#
# Age in quarters on the census date enters as `(age − 160)/10` and its
# square. That is the same model as age and age², but it keeps the design
# well conditioned: with the raw age in quarters squared, Stata's
# `ivregress liml` drops the constant and a year dummy and returns a wrong
# LIML estimate (0.154 instead of the book's 0.539 in Table 4.6.2, column 2).

# %%
for y in range(31, 40):
    ak[f"yob{y}"] = (ak.yob == y).astype(np.int8)
states = sorted(ak.pob.unique())[1:]
for p in states:
    ak[f"st{p}"] = (ak.pob == p).astype(np.int8)
for q in range(1, 5):
    ak[f"qob{q}"] = (ak.qob == q).astype(np.int8)
for q in range(2, 5):
    for y in range(31, 40):
        ak[f"q{q}y{y}"] = ((ak.qob == q) & (ak.yob == y)).astype(np.int8)
    for p in states:
        ak[f"q{q}p{p}"] = ((ak.qob == q) & (ak.pob == p)).astype(np.int8)
ak["qob12"] = (ak.qob <= 2).astype(np.int8)
# Stata's yq(1980, 3) - yq(1900 + yob, qob)
ak["age"] = (1980 * 4 + 2) - ((1900 + ak.yob) * 4 + ak.qob - 1)
ak["agec"] = (ak.age - 160) / 10
ak["agecsq"] = ak.agec**2

yobd = [f"yob{y}" for y in range(31, 40)]
pobd = [f"st{p}" for p in states]
qxy = [f"q{q}y{y}" for q in range(2, 5) for y in range(31, 40)]
qxy_noq4y39 = [v for v in qxy if v != "q4y39"]
qxp = [f"q{q}p{p}" for q in range(2, 5) for p in states]
plus = " + ".join
print(len(qxy), "quarter x year and", len(qxp), "quarter x state dummies")

# %% [markdown]
# ## Table 4.1.1 — 2SLS estimates of the economic returns to schooling
#
# Robust standard errors. Stata:
# ```stata
# reg lwklywge educ, robust
# reg lwklywge educ i.yob i.pob, robust
# ivregress 2sls lwklywge (educ = qob1), robust
# ivregress 2sls lwklywge i.yob i.pob (educ = qob1), robust
# ivregress 2sls lwklywge i.yob i.pob (educ = qob12), robust
# ivregress 2sls lwklywge i.yob i.pob (educ = i.qob), robust
# ivregress 2sls lwklywge i.yob i.pob (educ = i.qob i.qob#i.yob), robust
# ivregress 2sls lwklywge i.yob i.pob age agesq (educ = i.qob i.qob#i.yob), robust
# ```

# %%
ctl = plus(yobd + pobd)
ex4_1_1_c1 = sp.regress("lwklywge ~ educ", data=ak, robust="hc1")
c2 = sp.regress(f"lwklywge ~ educ + {ctl}", data=ak, robust="hc1")
specs = {
    "c3": ("", "qob1"),
    "c4": (ctl, "qob1"),
    "c5": (ctl, "qob12"),
    "c6": (ctl, "qob2 + qob3 + qob4"),
    "c7": (ctl, plus(["qob2", "qob3", "qob4"] + qxy)),
    "c8": (ctl + " + agec + agecsq", plus(["qob2", "qob3"] + qxy_noq4y39)),
}
cols = {"c1": ex4_1_1_c1, "c2": c2}
for c, (exog, z) in specs.items():
    rhs = (exog + " + " if exog else "") + f"(educ ~ {z})"
    cols[c] = sp.iv(f"lwklywge ~ {rhs}", data=ak, robust="hc1", small=False)
for c, m in cols.items():
    if c != "c1":
        globals()[f"ex4_1_1_{c}_b"] = m.params["educ"]
        globals()[f"ex4_1_1_{c}_se"] = m.std_errors["educ"]
print(pd.DataFrame({c: [m.params["educ"], m.std_errors["educ"]] for c, m in cols.items()},
                   index=["educ", "(se)"]).round(4))

# %% [markdown]
# OLS gives 0.071 and 0.067; the 2SLS estimates range from 0.057 to 0.12,
# and become more precise as the instrument set grows.
#
# ## Table 4.1.2 — Wald estimates of the returns to schooling using quarter-of-birth instruments
#
# Men born in the third or fourth quarter against those born in the first
# or second. The Wald estimate is the ratio of the two differences; its
# standard error comes from the delta method over a SUR system. Stata:
# ```stata
# gen byte z = qob >= 3
# ttest lwklywge, by(z)
# ttest educ, by(z)
# sureg (educ z) (lwklywge z)
# nlcom [lwklywge]_b[z] / [educ]_b[z]
# ivregress 2sls lwklywge (educ = z)
# reg lwklywge educ
# ```

# %%
ak["z"] = (ak.qob >= 3).astype(int)
for v in ["lwklywge", "educ"]:
    tt = sp.ttest(ak, v, by="z")
    g = tt.groups
    globals()[f"ex4_1_2_{v}_m0"] = g["mean"].iloc[0]
    globals()[f"ex4_1_2_{v}_m1"] = g["mean"].iloc[1]
    globals()[f"ex4_1_2_{v}_diff"] = -tt.estimate
    globals()[f"ex4_1_2_{v}_se"] = tt.se
sur = sp.sureg({"educ": ("educ", ["z"]), "lwklywge": ("lwklywge", ["z"])}, data=ak)
print(sur.summary())
# sp.nlcom does not take a SUR result, and SURResult exposes no joint
# covariance matrix. With the same regressors in both equations it is
# Sigma (x) (X'X)^-1, so the delta method is written out here.
b_educ, b_wage = sur.params_all[1], sur.params_all[3]
X = np.column_stack([np.ones(len(ak)), ak.z])
xx = np.linalg.inv(X.T @ X)[1, 1]
S = sur.sigma.loc[["educ", "lwklywge"], ["educ", "lwklywge"]].to_numpy() * xx
grad = np.array([-b_wage / b_educ**2, 1 / b_educ])
ex4_1_2_wald = b_wage / b_educ
ex4_1_2_wald_se = float(np.sqrt(grad @ S @ grad))
ex4_1_2_iv = sp.iv("lwklywge ~ (educ ~ z)", data=ak, small=False)
ex4_1_2_ols = sp.regress("lwklywge ~ educ", data=ak)
print(f"log wage difference {ex4_1_2_lwklywge_diff:.4f} ({ex4_1_2_lwklywge_se:.4f})")
print(f"education difference {ex4_1_2_educ_diff:.4f} ({ex4_1_2_educ_se:.4f})")
print(f"Wald estimate {ex4_1_2_wald:.4f} ({ex4_1_2_wald_se:.4f}); OLS {ex4_1_2_ols.params['educ']:.4f}")

# %% [markdown]
# ## Table 4.6.2 — Alternative IV estimates of the economic returns to schooling
#
# OLS, 2SLS and LIML with conventional standard errors, and the F statistic
# for the excluded instruments in the first stage. With many weak
# instruments 2SLS is pulled towards OLS; LIML is approximately unbiased.
# Stata (built-in `ivregress` in place of the community code's `ivreg2`):
# ```stata
# reg educ `ctl' `iv'
# testparm `iv'
# ivregress 2sls lwklywge `ctl' (educ = `iv')
# ivregress liml lwklywge `ctl' (educ = `iv')
# reg lwklywge educ `ctl'
# ```

# %%
age = " + agec + agecsq"
cases = {
    1: (plus(yobd), ["qob2", "qob3", "qob4"]),
    2: (plus(yobd) + age, ["qob2", "qob3"]),
    3: (plus(yobd), ["qob2", "qob3", "qob4"] + qxy),
    4: (plus(yobd) + age, ["qob2", "qob3"] + qxy_noq4y39),
    5: (plus(yobd + pobd), ["qob2", "qob3", "qob4"] + qxy + qxp),
    6: (plus(yobd + pobd) + age, ["qob2", "qob3"] + qxy_noq4y39 + qxp),
}
table = {}
for c, (ctl_c, iv_c) in cases.items():
    fs = sp.regress(f"educ ~ {ctl_c} + {plus(iv_c)}", data=ak)
    F = sp.test(fs, [f"{v} = 0" for v in iv_c])
    globals()[f"ex4_6_2_c{c}_F"] = F["statistic"]
    globals()[f"ex4_6_2_c{c}_ninst"] = len(iv_c)
    f = f"lwklywge ~ {ctl_c} + (educ ~ {plus(iv_c)})"
    tsls = sp.iv(f, data=ak, small=False)
    liml = sp.liml(f, data=ak)
    globals()[f"ex4_6_2_c{c}_2sls_b"], globals()[f"ex4_6_2_c{c}_2sls_se"] = tsls.params["educ"], tsls.std_errors["educ"]
    globals()[f"ex4_6_2_c{c}_liml_b"], globals()[f"ex4_6_2_c{c}_liml_se"] = liml.params["educ"], liml.std_errors["educ"]
    globals()[f"ex4_6_2_c{c}_kappa"] = liml.model_info.get("kappa", np.nan)
    col = {"2SLS": f"{tsls.params['educ']:.3f} ({tsls.std_errors['educ']:.3f})",
           "LIML": f"{liml.params['educ']:.3f} ({liml.std_errors['educ']:.3f})",
           "F": f"{F['statistic']:.2f}", "instruments": len(iv_c)}
    if c in (1, 2, 5, 6):
        ols = sp.regress(f"lwklywge ~ educ + {ctl_c}", data=ak)
        globals()[f"ex4_6_2_c{c}_ols_b"], globals()[f"ex4_6_2_c{c}_ols_se"] = ols.params["educ"], ols.std_errors["educ"]
        col["OLS"] = f"{ols.params['educ']:.3f} ({ols.std_errors['educ']:.4f})"
    table[c] = col
print(pd.DataFrame(table).fillna(""))

# %% [markdown]
# With the 180 instruments of columns 5–6 the first-stage F is about 2:
# 2SLS (0.093, 0.091) drifts towards OLS (0.067) while LIML (0.106, 0.110)
# stays near the just-identified estimates. Column 2, with two instruments
# and an F of 0.42, is hopeless for every estimator.
#
# ## Table 4.4.1 — Results from the JTPA experiment: OLS and IV estimates of training impacts
#
# Men, earnings in the 30 months after random assignment. Training status
# is instrumented by the random offer of training. Robust standard errors
# (with the small-sample correction for IV). The covariates are those of
# Abadie, Angrist and Imbens (2002). Stata:
# ```stata
# reg earnings training `x', robust
# reg earnings assignmt `x', robust
# reg training assignmt `x', robust
# ivregress 2sls earnings `x' (training = assignmt), robust small
# ```

# %%
jt = read_data("jtpa.raw")
jt = jt[jt.male == 1]
x = plus(["hsorged", "black", "hispanic", "married", "wkless13", "class_tr", "ojt_jsa",
          "age2225", "age2629", "age3035", "age3644", "age4554", "f2sms"])
rob = dict(data=jt, robust="hc1")
ex4_4_1_ols = sp.regress("earnings ~ training", **rob)
ex4_4_1_ols_x = sp.regress(f"earnings ~ training + {x}", **rob)
ex4_4_1_itt = sp.regress("earnings ~ assignmt", **rob)
ex4_4_1_itt_x = sp.regress(f"earnings ~ assignmt + {x}", **rob)
ex4_4_1_fs = sp.regress("training ~ assignmt", **rob)
ex4_4_1_fs_x = sp.regress(f"training ~ assignmt + {x}", **rob)
iv = sp.iv("earnings ~ (training ~ assignmt)", **rob, small=True)
iv_x = sp.iv(f"earnings ~ {x} + (training ~ assignmt)", **rob, small=True)
ex4_4_1_iv_b, ex4_4_1_iv_se = iv.params["training"], iv.std_errors["training"]
ex4_4_1_iv_x_b, ex4_4_1_iv_x_se = iv_x.params["training"], iv_x.std_errors["training"]

rows = {
    "OLS (by training status)": (ex4_4_1_ols, ex4_4_1_ols_x, "training"),
    "ITT (by assignment)": (ex4_4_1_itt, ex4_4_1_itt_x, "assignmt"),
    "First stage": (ex4_4_1_fs, ex4_4_1_fs_x, "assignmt"),
    "IV": (iv, iv_x, "training"),
}
print(pd.DataFrame({k: {"without covariates": f"{a.params[t]:,.3f} ({a.std_errors[t]:,.3f})",
                        "with covariates": f"{b.params[t]:,.3f} ({b.std_errors[t]:,.3f})"}
                    for k, (a, b, t) in rows.items()}).T)

# %% [markdown]
# Trainees earn about 3,800–4,000 dollars more, but that compares
# self-selected trainees with non-trainees. The offer of training raises
# earnings by about 1,000 dollars (ITT); since only 61% of those offered
# took up training, the effect on trainees is ITT / first stage ≈ 1,600–
# 1,800 dollars.
