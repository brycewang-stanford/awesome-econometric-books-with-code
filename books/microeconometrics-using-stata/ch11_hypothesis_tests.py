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
# # Chapter 11 — Hypothesis Tests and Power
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 11,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch11.do`](stata/ch11.do) runs the authors'
# `mus211tests.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Left out: the distribution-function examples (p-values and critical values
# of known distributions), the graphs, the permutation test, `stepwise`
# (`sp.stepwise` works on linear regression only), the LM test built from
# `predict, scores`, `power onemean ..., knownsd` and `ciwidth`.
#
# Original code for this chapter: [`mus211tests.do`](original/mus211tests.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, mc_csv
from musfit import lc, nl

d = read_data("mus210mepsdocvisyoung")
d = d[d.year02 == 1].copy()

# %% [markdown]
# ## 11.3 — Wald tests after a Poisson regression
#
# ```stata
# poisson docvis private chronic female income, vce(robust)
# test female
# test (female) (private + chronic = 1)
# test private chronic female income
# testnl _b[female]/_b[private] = 1
# ```

# %%
sec11_3_poisson = sp.poisson("docvis ~ private + chronic + female + income", data=d, robust="robust")
po = sec11_3_poisson
print(po.summary())
sec11_3_female = sp.test(po, "female = 0")["chi2"]
sec11_3_joint = sp.test(po, ["female = 0", "private + chronic = 1"])["chi2"]
sec11_3_overall = sp.test(po, "private chronic female income")["chi2"]
g = sp.nlcom(po, "female / private - 1")
sec11_3_testnl = float((g["estimate"] / g["se"]) ** 2)
sec11_3_eq = sp.test(po, "female = private")["chi2"]
print(sp.test(po, ["female = 0", "private + chronic = 1"]))

# %% [markdown]
# ### `lincom`, `nlcom` and a confidence interval by inverting the test

# %%
sec11_3_lincom = lc(sp.lincom(po, "private + chronic - 1"))
sec11_3_nlcom_ratio = nl(sp.nlcom(po, "female / private - 1"))
b, se = po.params["private"], po.std_errors["private"]
from musfit import Fit

# lincom private, eform: exp(b), delta-method standard error
sec11_3_lincom_eform = lc({"estimate": float(np.exp(b)), "se": float(np.exp(b) * se)})
sec11_3_lincom_private = lc(sp.lincom(po, "private"))
sec11_3_nlcom_exp = nl(sp.nlcom(po, "exp(private)"))

grid = (np.arange(1, 1001) - 500) / 250
p = np.array([sp.test(po, f"private = {float(v)!r}")["pvalue"] for v in grid])
sec11_3_ci_lo, sec11_3_ci_hi = float(grid[p > 0.05].min()), float(grid[p > 0.05].max())
print(f"95% interval by inversion: [{sec11_3_ci_lo:.3f}, {sec11_3_ci_hi:.3f}]")

# %% [markdown]
# ## 11.4 — Likelihood-ratio tests
#
# ```stata
# nbreg docvis private chronic female income
# lrtest unrestrict restrict
# lrtest nb poiss, force        // overdispersion: halve the p-value
# ```

# %%
sec11_4_nbreg = sp.nbreg("docvis ~ private + chronic + female + income", data=d)
restr = sp.nbreg("docvis ~ female + income", data=d)
poiss = sp.poisson("docvis ~ private + chronic + female + income", data=d)
lr = sp.lrtest(restr, sec11_4_nbreg)
print(lr)
sec11_4_lr = lr.chi2
sec11_4_wald = sp.test(sec11_4_nbreg, "chronic private")["chi2"]
sec11_4_lr_alpha = 2 * (sec11_4_nbreg.model_info["ll"] - poiss.model_info["ll"])
print(f"LR test of alpha = 0: {sec11_4_lr_alpha:.2f}")

# %% [markdown]
# ## 11.6 — Multiple testing
#
# The effect of private insurance in four age groups, with Bonferroni and
# Šidák p-values.

# %%
s = d.iloc[:500].copy()
s["agegroup"] = np.floor(s.age + 0.5).astype(int) - 2      # Stata round(): halves up
pvals = []
for i in range(1, 5):
    m = sp.poisson("docvis ~ private + chronic + female + income", data=s[s.agegroup == i], robust="robust")
    pvals.append(float(m.pvalues["private"]))
for i, p in enumerate(pvals, start=1):
    globals()[f"sec11_6_p{i}"] = p
    globals()[f"sec11_6_bonf{i}"] = sp.adjust_pvalues(pvals, method="bonferroni")[i - 1]
    globals()[f"sec11_6_sidak{i}"] = sp.adjust_pvalues(pvals, method="sidak")[i - 1]
print(pd.DataFrame({"p": pvals, "Bonferroni": sp.adjust_pvalues(pvals, "bonferroni"),
                    "Sidak": sp.adjust_pvalues(pvals, "sidak")}, index=range(1, 5)).round(4))

# fully interacted model: one constant and slope set per age group
for i in range(1, 5):
    for v in ["one", "private", "chronic", "female", "income"]:
        s[f"{v}_{i}"] = (s.agegroup == i) * (1.0 if v == "one" else s[v])
cols = [f"{v}_{i}" for i in range(1, 5) for v in ["one", "private", "chronic", "female", "income"]]
full = sp.poisson("docvis ~ -1 + " + " + ".join(cols), data=s, robust="robust")
sec11_6_joint = sp.test(full, [f"private_{i} = 0" for i in range(1, 5)])["chi2"]
single = [sp.test(full, f"private_{i} = 0")["pvalue"] for i in range(1, 5)]
for i, p in enumerate(sp.adjust_pvalues(single, method="sidak"), start=1):
    globals()[f"sec11_6_mtest_sidak{i}"] = p

for k, var in enumerate(["docvis", "injury", "educ"], start=1):
    m = sp.regress(f"{var} ~ private + chronic + female + income", data=s, robust="hc1")
    p = float(m.pvalues["income"])
    globals()[f"sec11_6_outcome_p{k}"] = p
    globals()[f"sec11_6_outcome_bonf{k}"] = min(1.0, 3 * p)
    globals()[f"sec11_6_outcome_sidak{k}"] = 1 - (1 - p) ** 3

# %% [markdown]
# ## 11.7 — Test size and power by simulation
#
# y = 1 + β x + (χ²(1) − 1) with N = 150; how often is β = 2 rejected at 5%?
# The draws are the ones of Chapter 5 (`mus_data.mc_csv`, 1,000
# replications), so Stata and StatsPAI see the same samples.

# %%
draws = pd.read_csv(mc_csv("ch05_chi2", 150, {"a": "chi2_1", "b": "chi2_1"}, 10103))
groups = [g for _, g in draws.groupby("rep")]
power = {}
for k, beta in enumerate([2, 2.2, 1.6, 1.8, 2.4], start=1):
    rej = [sp.test(sp.regress("y ~ a", data=g.assign(y=1 + beta * g.a + g.b - 1)), "a = 2")["pvalue"] < 0.05
           for g in groups]
    power[beta] = float(np.mean(rej))
    globals()[f"sec11_7_power{k}"] = power[beta]
print("rejection rate of H0: b = 2 when b =", power)

# %% [markdown]
# ## 11.8 — Power of a t test
#
# ```stata
# power onemean 2 2.2, n(12) sd(0.29202)
# power onemean 2, power(0.80) n(12) sd(1.029)      // minimum detectable effect
# ```

# %%
sec11_8_power = sp.power("onemean", n=12, effect_size=0.2, sigma=0.29202).power
sec11_8_mde = sp.power("onemean", n=12, effect_size=None, sigma=1.029, power_target=0.8).effect_size
print(f"power = {sec11_8_power:.4f}, minimum detectable effect = {sec11_8_mde:.4f}")
