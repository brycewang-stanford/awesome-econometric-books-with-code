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
# # Chapter 26 — Multiple Choice
#
# Hansen, *Econometrics*, Chapter 26: choice of travel mode (Koppelman and
# Wen 1998) between Toronto and Montreal — conditional logit, nested logit
# and multinomial probit, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch26.do`](stata/ch26.do) runs the author's `chapter26.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Left out: the marginal effects after the multinomial probits (`sp.margins`
# does not take an `sp.mprobit` result, and Stata simulates them) and the
# mixed logit (simulated likelihood: the two programs use different draws).
#
# Original code for this chapter: [`chapter26.do`](original/chapter26.do) and
# the figure programs [`figure26_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data
from hfit import Fit

k = read_data("Koppelman")
ALT = {1: "train", 2: "air", 3: "bus", 4: "car"}
k["alt"] = k.alternative.map(ALT)
for a, n in [(2, "air"), (3, "bus"), (4, "car")]:
    k[f"{n}_income"] = k.income * (k.alternative == a)
    k[f"{n}_urban"] = k.urban * (k.alternative == a)


def pick(r, src, names):
    return Fit(pd.Series(r.params[src].to_numpy(), index=names),
               pd.Series(r.std_errors[src].to_numpy(), index=names))


order = ["cost", "intime"] + [f"{n}:{v}" for n in ["air", "bus", "car"] for v in ["income", "urban", "_cons"]]

# %% [markdown]
# ## Conditional logit
#
# ```stata
# cmset case alternative
# cmclogit choice cost intime, basealternative(train) casevars(income urban)
# ```
#
# `sp.clogit(alt=, case_vars=, base=)` adds the alternative constants and
# their interactions with the case variables, as `cmclogit` does.

# %%
cl = sp.clogit("choice ~ cost + intime", data=k, group="case", alt="alternative", case_vars=["income", "urban"],
               base=1)
print(cl.summary())
x = ["cost", "intime"] + [f"{a}:{v}" for a in ["2.0", "3.0", "4.0"] for v in ["income", "urban", "Intercept"]]
sec26_9_cmclogit = pick(cl, x, order)
sec26_9_cmclogit_ll = cl.model_info.get("log_likelihood", cl.model_info.get("ll"))

# %% [markdown]
# The effect of each alternative's cost and travel time on the probability
# of choosing the train, averaged over the travellers:
#
# ```stata
# margins, dydx(cost) outcome(train) alternative(train)
# margins, dydx(cost) outcome(train) alternative(air)     // ... car, and intime
# ```

# %%
me = sp.margins(cl, data=k, variables=["cost", "intime"])
me = me[(me.outcome == 1) & me.alternative.isin([1, 2, 4])]
names = [f"{v}_{ALT[int(a)]}" for v, a in zip(me.variable, me.alternative)]
sec26_9_cmclogit_margins = Fit(pd.Series(me["dy/dx"].to_numpy(), index=names), pd.Series(me.se.to_numpy(), index=names))
print(sec26_9_cmclogit_margins)

# %% [markdown]
# ## Nested logit
#
# ```stata
# constraint 1 [/type]TrainBus_tau=1
# nlogit choice cost intime air_income ... || type: || alternative:, case(case) base(train) constraints(1)
# ```

# %%
z = ["cost", "intime", "air_income", "air_urban", "bus_income", "bus_urban", "car_income", "car_urban"]
nl = sp.nlogit(k, "choice", x=z, chid="case", alt="alt", base="train",
               nests={"CarAir": ["car", "air"], "TrainBus": ["train", "bus"]}, fixed_lambda={"TrainBus": 1})
print(nl.summary())
src = z + ["_cons:air", "_cons:bus", "_cons:car", "lambda:CarAir"]
sec26_9_nlogit = pick(nl, src, src)
sec26_9_nlogit_ll = nl.model_info["ll"]

# %% [markdown]
# ## Multinomial probit
#
# ```stata
# cmmprobit choice cost intime, basealternative(train) casevars(income urban) ///
#     correlation(independent) stddev(homoskedastic) intpoints(3000)
# cmmprobit ..., basealternative(train) scalealternative(air) intpoints(3000)
# ```
# StatsPAI integrates the probabilities by quadrature, Stata by simulation
# with 3,000 points. The unstructured model is compared on the regression
# coefficients; Stata parameterizes its covariance differently.

# %%
kw = dict(x=["cost", "intime"], case_vars=["income", "urban"], chid="case", alt="alt", base="train")
ind = sp.mprobit(k, "choice", correlation="independent", stddev="homoskedastic", **kw)
print(ind.summary())
src = order
sec26_9_probit_ind = pick(ind, src, order)
sec26_9_probit_ind_ll = ind.model_info["ll"]
unr = sp.mprobit(k, "choice", scale="air", **kw)
print(unr.summary())
sec26_9_probit_unr = pick(unr, src, order)
sec26_9_probit_unr_ll = unr.model_info["ll"]

# %%
PARITY_NOTES = {
    "sec26_9_nlogit": "Stata's nlogit run with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12); at its default rule "
                      "the estimates stop up to 4e-4 (relative) short",
    "sec26_9_probit_ind": "Stata simulates the probabilities (the book's intpoints(3000)), StatsPAI uses "
                          "quadrature; differences 1e-4",
    "sec26_9_probit_unr": "simulation (Stata) against quadrature (StatsPAI); differences up to 3e-3, log "
                          "likelihood -2017.437 vs -2017.433",
}
