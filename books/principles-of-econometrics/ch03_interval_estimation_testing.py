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
# # Chapter 3 — Interval Estimation and Hypothesis Testing
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 3,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch03.do`](stata/ch03.do) runs Adkins and Hill's
# `chap03.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`chap03.do`](original/chap03.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from poe_data import mc_csv, read_data
from poefit import lc

food = read_data("food")

# %% [markdown]
# ## Example 3.1 — Interval estimates for the food expenditure model
#
# ```stata
# reg food_exp income
# scalar tc975 = invttail(38, .025)
# lincom income, level(90)
# ```

# %%
ex3_1 = sp.regress("food_exp ~ income", data=food)
df_r = int(ex3_1.nobs - 2)
ex3_1_tc975 = stats.t.ppf(0.975, df_r)
b2, se2 = ex3_1.params["income"], ex3_1.std_errors["income"]
ex3_1_lb95, ex3_1_ub95 = b2 - ex3_1_tc975 * se2, b2 + ex3_1_tc975 * se2
ex3_1_lb90, ex3_1_ub90 = sp.lincom(ex3_1, "income", alpha=0.10)["ci"]
print(f"95% interval for beta2: [{ex3_1_lb95:.4f}, {ex3_1_ub95:.4f}]; "
      f"90%: [{ex3_1_lb90:.4f}, {ex3_1_ub90:.4f}]")

# %% [markdown]
# ## Examples 3.2–3.6 — t tests on the slope
#
# ```stata
# lincom income - 5.5        // and 0, 5, 15, 7.5
# di ttail(38, tstat1)       // right-tail p-value
# ```

# %%
for c in (0, 5, 5.5, 15, 7.5):
    nm = str(c).replace(".", "p")
    r = sp.lincom(ex3_1, f"income - {c}")
    globals()[f"ex3_2_h{nm}"] = lc(r)
    globals()[f"ex3_2_h{nm}_t"] = r["statistic"]
    print(f"H0: beta2 = {c:>4}: t = {r['statistic']:8.4f}")
t = lambda c: (b2 - c) / se2
ex3_3_p = stats.t.sf(t(5.5), df_r)
ex3_4_p = stats.t.cdf(t(15), df_r)
ex3_5_p = 2 * stats.t.sf(abs(t(7.5)), df_r)
ex3_6_p = 2 * stats.t.sf(abs(t(0)), df_r)
ex3_6_cons = lc(sp.lincom(ex3_1, "Intercept"))
print(f"p-values: right tail (5.5) {ex3_3_p:.4f}, left tail (15) {ex3_4_p:.4f}, "
      f"two tails (7.5) {ex3_5_p:.4f}")

# %% [markdown]
# ## Examples 3.7–3.9 — Expected food expenditure at income $2,000
#
# ```stata
# lincom _cons + income*20
# lincom _cons + income*20 - 250
# ```

# %%
ex3_8 = lc(sp.lincom(ex3_1, "Intercept + 20*income"))
r = sp.lincom(ex3_1, "Intercept + 20*income - 250")
ex3_9, ex3_9_t, ex3_9_p = lc(r), r["statistic"], stats.t.sf(r["statistic"], df_r)
print(f"H0: E(food_exp | income = 20) <= 250: t = {ex3_9_t:.4f}, p = {ex3_9_p:.4f}")

# %% [markdown]
# ## Appendix 3C — Monte Carlo: coverage and rejection rates
#
# The samples of Chapter 2's experiments (1,000 replications drawn once by
# `poe_data.mc_csv`). In each, the 95% interval for beta2 and the 5%
# right-tail test of H0: beta2 = 10, which is true: the interval should
# cover 10 about 95% of the time and the test reject about 5% of the time.

# %%
tc975, tc95 = stats.t.ppf(0.975, 38), stats.t.ppf(0.95, 38)
for k, design in enumerate(("fixed_x", "random_x"), start=1):
    mc = pd.read_csv(mc_csv(f"ch02_{design}", x="random" if design == "random_x" else "fixed"))
    mc["x"] = np.where(mc.i > 20, 20.0, 10.0) if design == "fixed_x" else 15 + 1.6 * mc.z
    mc["y"] = 100 + 10 * mc.x + 50 * mc.u
    one = sp.regress("y ~ x", data=mc[mc.rep == 1])
    globals()[f"ex3c_{k}_{design}_t"] = (one.params["x"] - 10) / one.std_errors["x"]
    fits = [sp.regress("y ~ x", data=d) for _, d in mc.groupby("rep")]
    b = np.array([f.params["x"] for f in fits])
    s = np.array([f.std_errors["x"] for f in fits])
    globals()[f"ex3c_{k}_{design}_cover"] = float(np.mean((b - tc975 * s <= 10) & (10 <= b + tc975 * s)))
    globals()[f"ex3c_{k}_{design}_reject"] = float(np.mean((b - 10) / s >= tc95))
    print(f"{design}: coverage {globals()[f'ex3c_{k}_{design}_cover']:.3f}, "
          f"rejection rate {globals()[f'ex3c_{k}_{design}_reject']:.3f}")
