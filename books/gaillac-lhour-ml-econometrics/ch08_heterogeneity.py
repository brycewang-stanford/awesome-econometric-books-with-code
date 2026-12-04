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
# # Chapter 8 — Heterogeneous effects: the R-learner illustration and the JTPA
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Chapter 8, from
# the authors' R programs
# [`ch08_heterogeneity/test_Rlearner_fig8.1.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch08_heterogeneity/test_Rlearner_fig8.1.R)
# and
# [`GRF_appli_JTPA.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch08_heterogeneity/GRF_appli_JTPA.R).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# **Figure 8.1.** 500 units, 800 standard normal controls, a treatment
# received by about 10% of them (`D = 1{U > 0.9}`), and `Y = 6 D + W1 + ε`.
# A lasso of `Y` on the controls is fitted separately among the treated
# and the untreated (`hdm::rlasso(..., post = FALSE)`): with so few treated
# units the treated fit shrinks the slope on `W1` far more, and the
# difference of the two fits is a poor estimate of the (constant) effect.
# The book draws with R's generator (`set.seed(1)`); here NumPy draws with
# seed 1, so the numbers differ from the book's figure. The draw is written
# to the data cache and Stata's `rlasso` (lassopack) is run on it;
# `sp.rlasso(..., post=False, control={"iteration": "lassopack"})` follows
# that program's loading iteration and is compared (the book's hdm
# iteration is printed too). Without post-lasso, `sp.rlasso` updates the
# loadings from the lasso residuals: Stata's `rlasso` does so with the
# option `lassopsi` (by default it uses the post-lasso residuals, which
# gives a different lasso fit, 0.42 instead of 0.17 for the slope among
# the treated).
#
# **JTPA.** The effect of training on earnings 30 months after assignment
# (Abadie, Angrist and Imbens 2002), for women and for men: OLS, and 2SLS
# with the random assignment as instrument, with the covariates of the
# book's MATLAB files (Angrist's `jtpa.raw` has the same variables). The
# book's causal and instrumental forests (R `grf`) are run here with
# `sp.causal_forest` and `sp.iv_forest` on the book's random half, without
# comparison.
#
# Original code for this chapter:
# [`ch08_heterogeneity/`](original/ch08_heterogeneity/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import gl_data
from glfit import pick, scalars

rng = np.random.default_rng(1)
n, p2 = 500, 800
W = rng.standard_normal((n, p2))
D = 1 * (rng.random(n) > .9)
Y = D * 6 + W[:, 0] + rng.standard_normal(n)
wcols = [f"w{j}" for j in range(1, p2 + 1)]
gl_data.csv("sim/ch08_rlearner", pd.DataFrame(W, columns=wcols).assign(y=Y, d=D))
print(f"{D.sum()} treated")

# %% [markdown]
# ```stata
# rlasso y w1-w800 if d == 1, robust lassopsi    // lasso coefficients e(beta)
# rlasso y w1-w800 if d == 0, robust lassopsi
# ```
# Each example: the intercept and the coefficient of `W1` of the lasso,
# then the number of controls kept.

# %%
fits = {}
for g in (1, 0):
    f = sp.rlasso(W[D == g], Y[D == g], post=False, colnames=wcols, control={"iteration": "lassopack"})
    hdm = sp.rlasso(W[D == g], Y[D == g], post=False, colnames=wcols)
    b = np.asarray(f.beta)
    fits[g] = (float(f.intercept), b[0])
    name = "treated" if g == 1 else "untreated"
    globals()[f"ex8_1_lasso_{name}"] = scalars(b0=f.intercept, w1=b[0], kept=int((b != 0).sum()))
    print(f"{name}: intercept {float(f.intercept):.4f}, W1 {b[0]:.4f}, {(b != 0).sum()} kept "
          f"(hdm iteration: {float(hdm.intercept):.4f}, {np.asarray(hdm.beta)[0]:.4f})")

grid = np.linspace(W[:, 0].min(), W[:, 0].max(), 200)
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(W[D == 0, 0], Y[D == 0], marker="^", s=12, color="tab:red", label="untreated")
ax.scatter(W[D == 1, 0], Y[D == 1], s=14, color="tab:blue", label="treated")
for g, style, col in ((1, "--", "tab:blue"), (0, "-", "tab:red")):
    fit = fits[g][0] + fits[g][1] * grid
    ax.plot(grid, fit, style, color=col)
ax.plot(grid, fits[1][0] + fits[1][1] * grid - 6, "--", color="tab:blue")
ax.legend()
plt.show()

# %% [markdown]
# ## JTPA: OLS and IV, women and men
# ```stata
# regress earnings training $x if male == 0
# ivregress 2sls earnings $x (training = assignmt) if male == 0, small
# ```

# %%
jtpa = gl_data.load("jtpa")
gl_data.csv("jtpa", jtpa)
XF = ["hsorged", "black", "hispanic", "married", "wkless13", "afdc", "class_tr", "ojt_jsa", "age2225",
      "age2629", "age3035", "age3644", "age4554", "f2sms"]
XM = [v for v in XF if v != "afdc"]
for sex, male, xs in (("female", 0, XF), ("male", 1, XM)):
    dat = jtpa[jtpa.male == male]
    ols = sp.regress("earnings ~ training + " + " + ".join(xs), data=dat)
    iv = sp.iv(f"earnings ~ (training ~ assignmt) + {' + '.join(xs)}", data=dat, small=True)
    globals()[f"ex8_2_ols_{sex}"] = pick(ols, ["training"])
    globals()[f"ex8_2_iv_{sex}"] = pick(iv, ["training"])
    print(f"{sex} ({len(dat)}): OLS {ols.params['training']:.1f} ({ols.std_errors['training']:.1f}), "
          f"IV {iv.params['training']:.1f} ({iv.std_errors['training']:.1f})")

# %% [markdown]
# ## Causal and instrumental forests (not compared)
#
# Trained on a random half of the women (NumPy's draw, not R's
# `set.seed(032010)`), predicted on the other half, with the book's minimum
# node size 10 and all covariates tried at each split.

# %%
fem = jtpa[jtpa.male == 0].reset_index(drop=True)
sel = np.random.default_rng(32010).permutation(len(fem))[: len(fem) // 2]
train, test = fem.iloc[sel], fem.drop(index=sel)
cf = sp.causal_forest(Y=train.earnings.to_numpy(float), T=train.training.to_numpy(float),
                      X=train[XF].to_numpy(float), n_estimators=2000, min_samples_leaf=10, random_state=0)
tau_cf = np.asarray(cf.effect(test[XF].to_numpy(float))).ravel()
ivf = sp.iv_forest(data=train, y="earnings", treat="training", instrument="assignmt", covariates=XF,
                   min_samples_leaf=10, mtry=len(XF), random_state=0)
print(f"causal forest: mean predicted effect {tau_cf.mean():.1f}")
print(ivf)
plt.hist(tau_cf, bins=40, alpha=.5, label="causal forest")
plt.legend()
plt.show()
