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
# # Chapter 9 — Heterogeneous treatment effects
#
# Gerber and Green, *Field Experiments* (2012), Chapter 9: the Figure 9.1
# school experiment (F test, CATE difference and variance difference by
# randomization inference) and Rosen's (2009) 2 × 2 audit experiment with a
# third, pre-treatment factor (Tables 9.4–9.5, equation 9.19), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do), which contains the authors'
# do-file for equation 9.19.
#
# | R / Stata | StatsPAI | Stata |
# |---|---|---|
# | `lm(Y ~ Z*X)`, F test of the interaction | `sp.regress`, `sp.test(fit, "ZX = 0")` | `regress`, `test` |
# | loop of `sample(Z)`, 100,000 draws | `sp.ri_test(..., stat=callable, n_perms=20_000)` on `Y − ate·Z` | `mata` over 20,000 draws |
# | `tab Response Colin_Jose, col chi` | `sp.tab(..., output="dataframe").attrs["test"]["chi2"]` | `tabulate ..., chi2` |
# | `reg Response Colin_Jose Hispanic HispXJose` | `sp.regress` | the authors' do-file |
# | permutations within rows 1–200 and 201–400 | `sp.ri_test(..., strata="Hispanic")` (rows 1–200 are the non-Hispanic names, 201–400 the Hispanic ones) | `mata` over draws within the two blocks |
#
# **Book's numbers.** The R code draws 100,000 permutations with R's
# generator; here StatsPAI and Stata draw 20,000 each with their own, so
# the p-values agree within Monte Carlo error (🎲). Under the null of a
# constant effect equal to the estimate (R's `Y0 <- Y - estate*Z`) the
# randomization is run on the adjusted outcome `Y − ate·Z`.
#
# **The F statistic of Figure 9.1.** The R code divides the residual sum of
# squares by `numiter − 4 − 1` = 99,995 (the number of permutations) instead
# of N − 4 = 196, so its "F" is 99,995/196 times the conventional one; the
# randomization p-value is unaffected (a monotone transformation). Here the
# conventional F is used.
#
# **Not covered.** The plots; the 2.5% and 97.5% quantiles of the
# three-way interaction (printed, not compared: quantiles of a Monte Carlo
# distribution); `Chapter9_RI_for_multiple_comparisons.R`, a 100 × 100
# Monte Carlo of a randomization-based correction for testing two
# interactions, drawn without a seed (StatsPAI's packaged corrections are
# `sp.romano_wolf` and `sp.adjust_pvalues`).
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter9_PlotandFtest_Figure_9_1.R`](original/GerberGreenBook_Chapter9_PlotandFtest_Figure_9_1.R),
# [`GerberGreebBook_Chapter9_Rosen.R`](original/GerberGreebBook_Chapter9_Rosen.R),
# [`GerberGreenBook_Chapter9_Equation_9_19.do`](original/GerberGreenBook_Chapter9_Equation_9_19.do),
# [`Chapter9_RI_for_multiple_comparisons.R`](original/Chapter9_RI_for_multiple_comparisons.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ffe_data import read
from ggfit import blocked_draws, scalars, write_draws

PARITY_MC = {}
R = 20_000

# %% [markdown]
# ## Figure 9.1 — does the effect depend on parents' literacy?
#
# ```r
# Z <- (school_treatment - 1)/4; X <- parent_literacy_index > median(parent_literacy_index); Y <- change
# ```

# %%
jpe = read("GerberGreenBook_Chapter9_Data_Figure_9_1")
f91 = pd.DataFrame({"Z": (jpe.school_treatment - 1) / 4,
                    "X": (jpe.parent_literacy_index > jpe.parent_literacy_index.median()).astype(float),
                    "Y": jpe.change.astype(float)})
f91["ZX"] = f91.Z * f91.X
Zv, Xv, Yv = f91.Z.to_numpy(), f91.X.to_numpy(), f91.Y.to_numpy()
ate = Yv[Zv == 1].mean() - Yv[Zv == 0].mean()
cate0 = Yv[(Xv == 0) & (Zv == 1)].mean() - Yv[(Xv == 0) & (Zv == 0)].mean()
cate1 = Yv[(Xv == 1) & (Zv == 1)].mean() - Yv[(Xv == 1) & (Zv == 0)].mean()
dvar = Yv[Zv == 1].var(ddof=1) - Yv[Zv == 0].var(ddof=1)
ex9_1_cate = scalars(ate=ate, cate0=cate0, cate1=cate1, diff=cate1 - cate0, dvar=dvar)
print(ex9_1_cate)

# %%
ex9_1_reg = sp.regress("Y ~ Z + X + ZX", f91)
ex9_1_ftest = sp.test(ex9_1_reg, "ZX = 0")
print(ex9_1_reg.summary())
print(ex9_1_ftest)

# %% [markdown]
# ### Randomization inference under a constant effect
#
# The three statistics as callables of the adjusted outcome `y = Y − ate·Z`
# and the permuted assignment `d` (under the null, the outcome under `d` is
# `y + ate·d`).

# %%
Xc = np.column_stack([np.ones(len(f91)), Xv])


def ssr(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ b
    return e @ e


def f_interaction(y, d):
    yy = y + ate * d
    s1 = ssr(yy, np.column_stack([Xc, d, d * Xv]))
    s2 = ssr(yy, np.column_stack([Xc, d]))
    return (s2 - s1) / (s1 / (len(yy) - 4))


def cate_diff(y, d):
    yy = y + ate * d
    return ((yy[(Xv == 1) & (d == 1)].mean() - yy[(Xv == 1) & (d == 0)].mean())
            - (yy[(Xv == 0) & (d == 1)].mean() - yy[(Xv == 0) & (d == 0)].mean()))


def var_diff(y, d):
    return (y + ate)[d == 1].var(ddof=1) - y[d == 0].var(ddof=1)


f91["Yadj"] = f91.Y - ate * f91.Z
ri_f = sp.ri_test(f91, "Yadj", "Z", stat=f_interaction, n_perms=R, seed=1234567)
ri_d = sp.ri_test(f91, "Yadj", "Z", stat=cate_diff, n_perms=R, seed=1234568)
ri_v = sp.ri_test(f91, "Yadj", "Z", stat=var_diff, n_perms=R, seed=1234569)
ex9_1_ri_f = ri_f["p_one_sided"]        # mean(Fdist >= Ftest)
ex9_1_ri_diff = ri_d["p_value"]         # mean(abs(diffdist) >= abs(difftest))
ex9_1_ri_dvar = ri_v["p_value"]         # mean(abs(dvardist) >= abs(dvartest))
PARITY_MC.update(ex9_1_ri_f=R, ex9_1_ri_diff=R, ex9_1_ri_dvar=R)
print("observed F", ri_f["observed"], " p:", ex9_1_ri_f, ex9_1_ri_diff, ex9_1_ri_dvar)
write_draws("ch09_fig91_draws.csv", blocked_draws(np.zeros(len(f91)), Zv.astype(int), R, seed=20129))

# %% [markdown]
# ## Rosen (2009): Colin or José, good or bad grammar, Hispanic or not
#
# ### Tables 9.4 and 9.5 (the authors' do-file)
#
# ```stata
# bys Hispanic : tab Response Colin_Jose, col chi
# bys Colin_Jose : tab Response Good_Bad_Grammar, col chi
# bys Hispanic Colin_Jose : tab Response Good_Bad_Grammar, col chi
# ```

# %%
ros = read("GerberGreebBook_Chapter9_Rosen").astype(float)


def chi2(df, row, col):
    return sp.tab(df, row, col, output="dataframe").attrs["test"]["chi2"]


print(sp.tab(ros[ros.Hispanic == 0], "Response", "Colin_Jose"))
ex9_19_tab94 = scalars(h0=chi2(ros[ros.Hispanic == 0], "Response", "Colin_Jose"),
                       h1=chi2(ros[ros.Hispanic == 1], "Response", "Colin_Jose"),
                       j0=chi2(ros[ros.Colin_Jose == 0], "Response", "Good_Bad_Grammar"),
                       j1=chi2(ros[ros.Colin_Jose == 1], "Response", "Good_Bad_Grammar"))
ex9_19_tab95 = scalars(**{f"h{h}j{j}": chi2(ros[(ros.Hispanic == h) & (ros.Colin_Jose == j)],
                                            "Response", "Good_Bad_Grammar")
                          for h in (0, 1) for j in (0, 1)})
print(ex9_19_tab94, ex9_19_tab95, sep="\n\n")

# %% [markdown]
# ### Equation 9.19: regressions with interactions

# %%
ros["HispXJose"] = ros.Hispanic * ros.Colin_Jose
ros["HispXBadGrammar"] = ros.Hispanic * ros.Good_Bad_Grammar
ros["JoseXBadGrammar"] = ros.Colin_Jose * ros.Good_Bad_Grammar
ros["HispXJoseXBadGrammar"] = ros.Hispanic * ros.Colin_Jose * ros.Good_Bad_Grammar
ex9_19_reg1 = sp.regress("Response ~ Colin_Jose + Hispanic + HispXJose", ros)
ex9_19_reg2 = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar + Hispanic + HispXJose"
                         " + HispXBadGrammar + JoseXBadGrammar", ros)
ex9_19_reg3 = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar + Hispanic + HispXJose"
                         " + HispXBadGrammar + JoseXBadGrammar + HispXJoseXBadGrammar", ros)
print(ex9_19_reg3.summary())

# %% [markdown]
# ### Rosen's randomization F tests
#
# ```r
# lm1 <- lm(Response~J+G); lm2 <- lm(Response~J*G); Ftest <- Fstat(lm1,lm2,N)
# for (i in 1:numiter) { treatvecri <- c(sample(treatvec[1:200]),sample(treatvec[201:400])) ... }
# ```
#
# The conventional F tests first (`sp.test` on the larger model), then
# their randomization p-values: the four-arm assignment `10·J + G` is
# permuted within the two blocks of 200 rows, and the outcomes under the null
# come from the smaller model's coefficients.

# %%
m_jg = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar + JoseXBadGrammar", ros)
ex9_19_rosen_f1 = sp.test(m_jg, "JoseXBadGrammar = 0")
m_jgh = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar + JoseXBadGrammar + Hispanic"
                   " + HispXJose + HispXBadGrammar + HispXJoseXBadGrammar", ros)
ex9_19_rosen_f2 = sp.test(m_jgh, ["HispXJose = 0", "HispXBadGrammar = 0", "HispXJoseXBadGrammar = 0"])
print(ex9_19_rosen_f1, ex9_19_rosen_f2, sep="\n")

# %%
J, G, H = ros.Colin_Jose.to_numpy(), ros.Good_Bad_Grammar.to_numpy(), ros.Hispanic.to_numpy()
Yr = ros.Response.to_numpy()
ros["treatvec"] = J * 10 + G
one = np.ones(len(ros))
small1 = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar", ros).params
small2 = sp.regress("Response ~ Colin_Jose + Good_Bad_Grammar + JoseXBadGrammar + Hispanic", ros).params
a1, b1 = small1["Colin_Jose"], small1["Good_Bad_Grammar"]
a2, b2, c2 = small2["Colin_Jose"], small2["Good_Bad_Grammar"], small2["JoseXBadGrammar"]
ros["Y00_1"] = Yr - a1 * J - b1 * G
ros["Y00_2"] = Yr - a2 * J - b2 * G - c2 * J * G


def nested_f(y, Xs, Xl):
    s1, s2 = ssr(y, Xs), ssr(y, Xl)
    return ((s1 - s2) / (Xl.shape[1] - Xs.shape[1])) / (s2 / (len(y) - Xl.shape[1]))


def f_jg(y00, t):
    j, g = (t > 1).astype(float), t % 10
    y = y00 + a1 * j + b1 * g
    return nested_f(y, np.column_stack([one, j, g]), np.column_stack([one, j, g, j * g]))


def f_jgh(y00, t):
    j, g = (t > 1).astype(float), t % 10
    y = y00 + a2 * j + b2 * g + c2 * j * g
    return nested_f(y, np.column_stack([one, j, g, j * g, H]),
                    np.column_stack([one, j, g, j * g, H, j * H, g * H, j * g * H]))


ri_r1 = sp.ri_test(ros, "Y00_1", "treatvec", stat=f_jg, strata="Hispanic", n_perms=R, seed=1)
ri_r2 = sp.ri_test(ros, "Y00_2", "treatvec", stat=f_jgh, strata="Hispanic", n_perms=R, seed=2)
ex9_19_rosen_ri1 = ri_r1["p_one_sided"]
ex9_19_rosen_ri2 = ri_r2["p_one_sided"]
PARITY_MC.update(ex9_19_rosen_ri1=R, ex9_19_rosen_ri2=R)
print("observed F:", ri_r1["observed"], ri_r2["observed"], " RI p:", ex9_19_rosen_ri1, ex9_19_rosen_ri2)
write_draws("ch09_rosen_draws.csv", blocked_draws(H, ros.treatvec.to_numpy().astype(int), R, seed=20130))

# %% [markdown]
# ### The randomization interval of the three-way interaction (printed)

# %%
full = m_jgh.params
y00 = (Yr - full["Colin_Jose"] * J - full["Good_Bad_Grammar"] * G - full["JoseXBadGrammar"] * J * G
       - full["HispXJose"] * J * H - full["HispXBadGrammar"] * G * H - full["HispXJoseXBadGrammar"] * J * G * H)


def threeway(y0, t):
    j, g = (t > 1).astype(float), t % 10
    y = (y0 + full["Colin_Jose"] * j + full["Good_Bad_Grammar"] * g + full["JoseXBadGrammar"] * j * g
         + full["HispXJose"] * j * H + full["HispXBadGrammar"] * g * H + full["HispXJoseXBadGrammar"] * j * g * H)
    X = np.column_stack([one, j, g, j * g, H, j * H, g * H, j * g * H])
    return np.linalg.lstsq(X, y, rcond=None)[0][7]


ri3 = sp.ri_test(ros.assign(y00=y00), "y00", "treatvec", stat=threeway, strata="Hispanic", n_perms=R, seed=3)
print("three-way interaction", full["HispXJoseXBadGrammar"], " 95% interval:",
      np.quantile(ri3["perm_distribution"], [0.025, 0.975]))
