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
# # Chapter 15 — Discrete Response Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch15.do`](stata/ch15.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch15.txt`](original/ch15.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


from scipy.stats import norm
from wcsfit import Fit

mroz = read_data("mroz")
xl = ["nwifeinc", "educ", "exper", "expersq", "age", "kidslt6", "kidsge6"]
F = "inlf ~ " + " + ".join(xl)

# %% [markdown]
# ## Examples 15.1–15.2 — Labor force participation: LPM, logit and probit
#
# ```stata
# reg inlf nwifeinc educ exper expersq age kidslt6 kidsge6 [, robust]
# logit ... ; estat classification
# probit ... ; estat classification
# ```

# %%
ex15_1 = sp.regress(F, data=mroz)
ex15_1_robust = sp.regress(F, data=mroz, robust="hc1")
lpm = np.asarray(ex15_1.predict(mroz))
ex15_2_lpm_correct = float(np.mean((lpm >= 0.5) == (mroz.inlf == 1)))
ex15_2_logit = sp.logit(F, data=mroz)
ex15_2_logit_ll = ex15_2_logit.diagnostics.get("Log-Likelihood", ex15_2_logit.model_info.get("ll"))
cl = sp.estat(ex15_2_logit, "classification", print_results=False)
ex15_2_logit_correct = cl["correctly_classified"]
ex15_2_logit_sens, ex15_2_logit_spec = cl["sensitivity"], cl["specificity"]
ex15_2_probit = sp.probit(F, data=mroz)
ex15_2_probit_ll = ex15_2_probit.diagnostics.get("Log-Likelihood", ex15_2_probit.model_info.get("ll"))
ex15_2_probit_correct = sp.estat(ex15_2_probit, "classification", print_results=False)["correctly_classified"]
print(pd.DataFrame({"LPM": ex15_1.params.rename({"Intercept": "_cons"}), "logit": ex15_2_logit.params,
                    "probit": ex15_2_probit.params}).round(4))
print(f"correctly predicted: LPM {ex15_2_lpm_correct:.3f}, logit {ex15_2_logit_correct:.3f}, "
      f"probit {ex15_2_probit_correct:.3f}")

# %% [markdown]
# ## Example 15.3 — Testing exogeneity of education in the probit

# %%
d = mroz.copy()
d["u"] = np.asarray(sp.regress("educ ~ nwifeinc + exper + expersq + age + kidslt6 + kidsge6 + "
                               "motheduc + fatheduc + huseduc", data=d).residuals())
ex15_3 = sp.probit(F + " + u", data=d)
print(ex15_3.summary())

# %% [markdown]
# ## Example 15.4 — Schooling, work or home (multinomial logit)
#
# ```stata
# mlogit status educ exper expersq black if year == 87, baseoutcome(1)
# test [2]: exper expersq
# ```

# %%
k = read_data("keane")
k = k[k.year == 87].dropna(subset=["status", "educ", "exper", "expersq", "black"])
ml = sp.mlogit("status ~ educ + exper + expersq + black", data=k, base=0)
print(ml.summary())
terms = ["educ", "exper", "expersq", "black", "_cons"]
src = [f"[{o}.0]{t}" for o in (2, 3) for t in terms]
names = [f"{o}_{t}" if t != "_cons" else f"{o}__cons" for o in (2, 3) for t in terms]
ex15_4 = Fit(pd.Series(ml.params[src].to_numpy(), index=names),
             pd.Series(ml.std_errors[src].to_numpy(), index=names), nobs=len(k))
ex15_4_ll = ml.diagnostics.get("Log-Likelihood", ml.model_info.get("ll"))
X = np.column_stack([np.ones(len(k))] + [k[v] for v in terms[:-1]]).astype(float)
eta = np.column_stack([np.zeros(len(k))] + [X @ np.r_[ml.params[f"[{o}.0]_cons"],
                      [ml.params[f"[{o}.0]{t}"] for t in terms[:-1]]] for o in (2, 3)])
P = np.exp(eta - eta.max(axis=1, keepdims=True))
P /= P.sum(axis=1, keepdims=True)
pred = P.argmax(axis=1) + 1
ex15_4_correct = float(np.mean(pred == k.status.to_numpy()))
ex15_4_test = sp.test(ml, "[2.0]exper = 0, [2.0]expersq = 0")["chi2"]
print(f"share correctly predicted: {ex15_4_correct:.4f}")

# %% [markdown]
# ## Example 15.5 — Asset allocation in pension plans (ordered probit)

# %%
pen = read_data("pension")
xp = ["choice", "age", "educ", "female", "black", "married", "finc25", "finc35", "finc50", "finc75",
      "finc100", "finc101", "wealth89", "prftshr"]
fp = "pctstck ~ " + " + ".join(xp)
ex15_5_ols = sp.regress(fp, data=pen)
op = sp.oprobit(fp, data=pen)
print(op.summary())
src = xp + ["/cut1", "/cut2"]
names = [f"pctstck_{t}" for t in xp] + ["/_cut1", "/_cut2"]
ex15_5_oprobit = Fit(pd.Series(op.params[src].to_numpy(), index=names),
                     pd.Series(op.std_errors[src].to_numpy(), index=names), nobs=int(op.nobs))
e = pen.dropna(subset=["pctstck"] + xp)
xb = sum(op.params[v] * e[v] for v in xp)
c1 = norm.cdf(op.params["/cut1"] - xb)
c2 = norm.cdf(op.params["/cut2"] - xb) - c1
probs = np.column_stack([c1, c2, 1 - c1 - c2])
pclass = np.array([0.0, 50.0, 100.0])[probs.argmax(axis=1)]
ex15_5_correct = float(np.mean(pclass == e.pctstck.to_numpy()))
print(f"share correctly classified: {ex15_5_correct:.4f}")
