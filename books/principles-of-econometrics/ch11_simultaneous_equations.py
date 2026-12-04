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
# # Chapter 11 — Simultaneous Equations Models
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 11,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch11.do`](stata/ch11.do) runs Adkins and Hill's
# `chap11.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.liml(..., fuller=1)` is `ivreg2 ..., fuller(1)`. StatsPAI has no
# `reg3`; `reg3 ..., 2sls` is two-stage least squares equation by equation
# with every exogenous variable of the system as an instrument, so it is
# `sp.iv` for each equation; `reg3, 2sls` divides the residual sum of squares
# by N − K, so `small=True`.
#
# Original code for this chapter: [`chap11.do`](original/chap11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import mc_iv_csv, read_data
from poefit import Fit

# %% [markdown]
# ## Example 11.1 — Supply and demand for truffles
#
# ```stata
# reg q ps di pf
# reg p ps di pf
# ivregress 2sls q (p=pf) ps di, small        // demand
# ivregress 2sls q (p=ps di) pf, small        // supply
# reg3 (q p ps di) (q p pf), endog(q p) 2sls
# ```

# %%
tr = read_data("truffles")
ex11_1_rf_q = sp.regress("q ~ ps + di + pf", data=tr)
ex11_1_rf_p = sp.regress("p ~ ps + di + pf", data=tr)
tr["phat"] = np.asarray(ex11_1_rf_p.predict()).astype("float32").astype(float)
ex11_1_2sls_hand = sp.regress("q ~ phat + ps + di", data=tr)
ex11_1_demand = sp.iv("q ~ ps + di + (p ~ pf)", data=tr, small=False)
ex11_1_demand_small = sp.iv("q ~ ps + di + (p ~ pf)", data=tr, small=True)
ex11_1_demand_f = sp.estat(ex11_1_demand_small, "firststage", print_results=False)["statistic"]
ex11_1_supply = sp.iv("q ~ pf + (p ~ ps + di)", data=tr, small=True)
ex11_1_supply_f = sp.estat(ex11_1_supply, "firststage", print_results=False)["statistic"]
print(sp.regtable(ex11_1_demand_small, ex11_1_supply, model_labels=["Demand", "Supply"]))
d_eq = sp.iv("q ~ ps + di + (p ~ pf)", data=tr, small=True)
s_eq = sp.iv("q ~ pf + (p ~ ps + di)", data=tr, small=True)
order = [(d_eq, ["p", "ps", "di", "Intercept"]), (s_eq, ["p", "pf", "Intercept"])]
names = [f"eq{k}_{n}" for k, (_, ns) in enumerate(order, start=1) for n in ns]
ex11_1_reg3 = Fit(pd.Series([m.params[n] for m, ns in order for n in ns], index=names),
                  pd.Series([m.std_errors[n] for m, ns in order for n in ns], index=names), nobs=len(tr))

# %% [markdown]
# ## Example 11.2 — The Fulton fish market
#
# Weather at sea (`stormy`) shifts supply and identifies the demand curve.

# %%
fish = read_data("fultonfish")
ex11_2_rf_q = sp.regress("lquan ~ mon + tue + wed + thu + stormy", data=fish)
ex11_2_rf_p = sp.regress("lprice ~ mon + tue + wed + thu + stormy", data=fish)
ex11_2_f = sp.test(ex11_2_rf_p, "mon tue wed thu")["statistic"]
ex11_2_iv = sp.iv("lquan ~ mon + tue + wed + thu + (lprice ~ stormy)", data=fish, small=True)
ex11_2_fs_f = sp.estat(ex11_2_iv, "firststage", print_results=False)["statistic"]
print(ex11_2_iv.summary())

# %% [markdown]
# ## Example 11.4 — LIML estimates of married women's labor supply
#
# ```stata
# ivregress liml hours (mtr educ = mothereduc fathereduc exper) kidsl6 nwifeinc
# ivregress liml hours (mtr = exper exper2) educ kidsl6 nwifeinc, small
# ...
# ```

# %%
mroz = read_data("mroz")
mroz = mroz[mroz.lfp == 1].copy()
mroz["nwifeinc"] = (mroz.faminc - mroz.wage * mroz.hours) / 1000
mroz["exper2"] = mroz.exper ** 2
spec0 = "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc + exper)"
specs = ["educ + kidsl6 + nwifeinc + (mtr ~ exper)",
         "educ + kidsl6 + nwifeinc + (mtr ~ exper + exper2)",
         "educ + kidsl6 + nwifeinc + (mtr ~ exper + exper2 + largecity)",
         "educ + kidsl6 + nwifeinc + (mtr ~ exper + exper2 + largecity + unemployment)",
         "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc)",
         "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc + exper)",
         "kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc + exper + exper2)"]
m0 = sp.liml(f"hours ~ {spec0}", data=mroz)
ex11_4_liml0, ex11_4_liml0_kappa = m0, m0.model_info.get("kappa")
for k, s in enumerate(specs, start=1):
    m = sp.liml(f"hours ~ {s}", data=mroz)
    globals()[f"ex11_4_liml{k}"], globals()[f"ex11_4_liml{k}_kappa"] = m, m.model_info.get("kappa")
print("kappa:", [round(globals()[f"ex11_4_liml{k}_kappa"], 6) for k in range(1, 8)])
kv = ex11_4_liml2_kappa
mroz["vhat"] = np.asarray(sp.regress("mtr ~ exper + exper2 + educ + kidsl6 + nwifeinc", data=mroz)
                          .residuals()).astype("float32").astype(float)
mroz["emtr"] = (mroz.mtr - kv * mroz.vhat).astype("float32").astype(float)
ex11_4_kclass = sp.iv("hours ~ educ + kidsl6 + nwifeinc + (mtr ~ emtr)", data=mroz, small=True)

# %% [markdown]
# ## Example 11.5 — Fuller's modified LIML (alpha = 1)
#
# ```stata
# ivreg2 hours (mtr educ = mothereduc fathereduc exper) kidsl6 nwifeinc, fuller(1) small
# ```

# %%
fspecs = [spec0] + specs[:4] + specs[4:5] + specs[6:7]
for k, s in enumerate(fspecs, start=1):
    m = sp.liml(f"hours ~ {s}", data=mroz, fuller=1)
    globals()[f"ex11_5_fuller{k}"], globals()[f"ex11_5_fuller{k}_kclass"] = m, m.model_info.get("kappa")
print(sp.regtable(ex11_4_liml0, ex11_5_fuller1, model_labels=["LIML", "Fuller(1)"]))

# %% [markdown]
# ## Appendix 11 — Monte Carlo: 2SLS, LIML and Fuller
#
# The draws of Chapter 10's experiment with stronger instruments (π = 0.5)
# and corr(e, v) = 0.8: x = 0.5 (z1 + z2 + z3) + v, y = x + e, N = 100.

# %%
from scipy import stats
mc = pd.read_csv(mc_iv_csv())
mc["e"] = mc.a
mc["v"] = 0.8 * mc.a + np.sqrt(1 - 0.8 ** 2) * mc.b
mc["x"] = 0.5 * (mc.z1 + mc.z2 + mc.z3) + mc.v
mc["y"] = mc.x + mc.e
tc = stats.t.ppf(0.975, 98)
rows = []
for _, d in mc.groupby("rep"):
    fits = {"2sls": sp.iv("y ~ (x ~ z1 + z2 + z3)", data=d, small=True),
            "liml": sp.liml("y ~ (x ~ z1 + z2 + z3)", data=d),
            "full1": sp.liml("y ~ (x ~ z1 + z2 + z3)", data=d, fuller=1),
            "full4": sp.liml("y ~ (x ~ z1 + z2 + z3)", data=d, fuller=4)}
    row = {}
    for k, m in fits.items():
        b, s = m.params["x"], m.std_errors["x"]
        row.update({f"b{k}": b, f"se{k}": s, f"r{k}": float(abs((b - 1) / s) > tc), f"mse{k}": (b - 1) ** 2})
    rows.append(row)
sim = pd.DataFrame(rows)
for v in sim:
    globals()[f"ex11a_1_{v}"] = Fit(pd.Series({"mean": sim[v].mean()}), pd.Series({"mean": sim[v].std(ddof=1)}))
print(sim.mean().round(4))

PARITY_NOTES = {
    "ex11_4_liml0": "the only LIML without small: Stata's large-sample standard errors use N, "
                    "sp.liml always N - K (the ratio is sqrt(428/423)); sp.liml has no small= option",
}
