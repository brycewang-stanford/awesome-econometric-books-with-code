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
# # Chapter 10 — Introduction to Nonlinear Regression
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 10,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch10.do`](stata/ch10.do) runs the authors'
# `mus210nonlinintro.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Whether young adults visited a doctor (MEPS 2002).
#
# Left out: the graphs. The book's `mlexp` probit (a likelihood written by
# the user) is `sp.mle`.
#
# Original code for this chapter:
# [`mus210nonlinintro.do`](original/mus210nonlinintro.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, mg, summ

d = read_data("mus210mepsdocvisyoung")
d = d[d.year02 == 1].copy()
d["visit"] = (d.docvis > 0).astype(float)
X = "private + chronic + female + income"
xs = ["private", "chronic", "female", "income"]
sec10_3_summ = summ(d, ["visit"] + xs)

# %% [markdown]
# ## 10.3 — Probit
#
# ```stata
# probit visit private chronic female income, vce(robust)
# predict phatprobit, pr
# ```

# %%
sec10_3_probit_rob = sp.probit(f"visit ~ {X}", data=d, robust="robust")
sec10_3_probit = sp.probit(f"visit ~ {X}", data=d)
print(sec10_3_probit_rob.summary())
d["phatprobit"] = np.asarray(sec10_3_probit_rob.predict(d))
sec10_3_phat = summ(d, ["phatprobit"])

# %% [markdown]
# ## 10.4 — Average marginal effects
#
# A regressor wrapped in `C()` gets the finite difference (Stata's `i.`
# notation), a plain 0/1 column the derivative.
# ```stata
# margins, dydx(*)
# probit visit i.private i.chronic i.female income
# probit visit i.private##c.income i.chronic i.female
# ```

# %%
sec10_4_ame = mg(sp.margins(sec10_3_probit_rob, d, variables=xs))
fv = sp.probit("visit ~ C(private) + C(chronic) + C(female) + income", data=d, robust="robust")
sec10_4_ame_fv = mg(sp.margins(fv, d, variables=xs))
inter = sp.probit("visit ~ C(private) + C(chronic) + C(female) + income + C(private):income",
                  data=d, robust="robust")
sec10_4_probit_int = inter
print(inter.summary())
sec10_4_ame_int = mg(sp.margins(inter, d, variables=xs))
print(sp.margins(inter, d, variables=xs))

sec10_4_lpm = sp.regress(f"visit ~ {X}", data=d, robust="hc1")
d["phatols"] = np.asarray(sec10_4_lpm.predict(d))
sec10_4_phatols = summ(d, ["phatols"])

# %% [markdown]
# ## 10.5 — Logit
#
# ```stata
# logit visit private chronic female income, vce(robust)
# margins, dydx(*)
# ```

# %%
sec10_5_logit = sp.logit(f"visit ~ {X}", data=d, robust="robust")
print(sec10_5_logit.summary())
sec10_5_ame = mg(sp.margins(sec10_5_logit, d, variables=xs))
d["phatlogit"] = np.asarray(sec10_5_logit.predict(d))
sec10_5_phat = summ(d, ["phatlogit"])
sec10_5_corr = d[["phatprobit", "phatlogit"]].corr().iloc[0, 1]

# %% [markdown]
# ## 10.6 — Maximum likelihood by hand, nonlinear least squares and GLM
#
# ```stata
# gen int q = 2*visit - 1
# mlexp (ln(normal(q*{xb: private chronic female income _cons}))), vce(robust)
# nl (visit = normal({xb: private chronic female income}+{b0})), vce(robust)
# glm visit private chronic female income, family(binomial) link(probit) vce(robust)
# ```

# %%
from scipy.stats import norm

q = 2 * d.visit.to_numpy() - 1
Xm = np.column_stack([d[v].to_numpy(float) for v in xs] + [np.ones(len(d))])
sec10_6_mlexp = sp.mle(lambda b, data: norm.logcdf(q * (Xm @ b)), start=dict.fromkeys(xs + ["_cons"], 0.0),
                       data=d, vce="robust")
print(sec10_6_mlexp.summary())

nlfit = sp.nls(lambda b, data: norm.cdf(data.private * b["private"] + data.chronic * b["chronic"]
                                       + data.female * b["female"] + data.income * b["income"] + b["b0"]),
               d, y="visit", start=dict(private=0.0, chronic=0.0, female=0.0, income=0.0, b0=0.0),
               vce="robust")
print(nlfit.summary())
names = ["xb_private", "xb_chronic", "xb_female", "xb_income", "b0__cons"]
sec10_6_nl = Fit(pd.Series(nlfit.params.to_numpy(), index=names),
                 pd.Series(nlfit.std_errors.to_numpy(), index=names), nobs=len(d))
sec10_6_glm = sp.glm(f"visit ~ {X}", data=d, family="binomial", link="probit", robust="robust")
print(sec10_6_glm.summary())
