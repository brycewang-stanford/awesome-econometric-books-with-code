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
# # Chapter 16 — Qualitative and Limited Dependent Variable Models
#
# Hill, Griffiths and Lim, *Principles of Econometrics* (5th ed.), Chapter 16,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch16.do`](stata/ch16.do) runs Adkins and Hill's
# `chap16.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# The alternative-specific conditional logit (`asclogit`) is `sp.clogit`
# with a dummy for each non-base alternative. `sp.mlogit(base=k)` takes the
# position of the base outcome among the sorted outcomes (Stata's
# `baseoutcome()` takes its value).
#
# Original code for this chapter: [`chap16.do`](original/chap16.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from poe_data import mc_tobit_csv, read_data
from poefit import Fit, lc, mg, nl


def sub(fit, keys, names=None) -> Fit:
    """A subset of a fit's coefficients, in the order of the Stata export."""
    b, s = fit.params[keys], fit.std_errors[keys]
    if names:
        b, s = b.set_axis(names), s.set_axis(names)
    return Fit(b, s, nobs=int(fit.nobs) if getattr(fit, "nobs", None) else None)


# %% [markdown]
# ## Examples 16.2–16.5 — Driving to work: LPM and probit
#
# ```stata
# regress auto dtime, vce(robust)
# probit auto dtime
# nlcom normalden(_b[_cons]+_b[dtime]*2)*_b[dtime]
# margins, dydx(dtime) atmeans
# margins, dydx(dtime)
# ```

# %%
tr = read_data("transport")
ex16_2 = sp.regress("auto ~ dtime", data=tr, robust="hc1")
ex16_2_p1 = lc(sp.lincom(ex16_2, "_cons + dtime"))
ex16_3 = sp.probit("y ~ x", data=pd.DataFrame({"y": [1.0, 1.0, 0.0], "x": [1.5, 0.6, 0.7]}))
ex16_4 = sp.probit("auto ~ dtime", data=tr)
ex16_4_ll = ex16_4.diagnostics.get("Log-Likelihood", np.nan)
ex16_4_p0 = nl(sp.nlcom(ex16_4, "normal(_cons)"))
ex16_4_me2 = nl(sp.nlcom(ex16_4, "normalden(_cons + dtime*2)*dtime"))
ex16_4_p3 = nl(sp.nlcom(ex16_4, "normal(_cons + dtime*3)"))
xbar = float(tr.dtime.mean())
ex16_5_me_xbar = nl(sp.nlcom(ex16_4, f"normalden(_cons + dtime*{xbar!r})*dtime"))
ex16_5_mem = mg(sp.margins(ex16_4, tr, variables=["dtime"], method="mem"))
ex16_5_ame = mg(sp.margins(ex16_4, tr, variables=["dtime"]))
ex16_5_p3 = mg(sp.margins_at(ex16_4, tr, at={"dtime": [3]}))
ex16_5_me2 = mg(sp.margins(ex16_4, tr, variables=["dtime"], at={"dtime": 2}))
print(ex16_4.summary())

# %% [markdown]
# ## Examples 16.6–16.8 — Coke or Pepsi: LPM, probit and logit; Wald and LR tests

# %%
coke = read_data("coke")
fc = "coke ~ pratio + disp_coke + disp_pepsi"
at = {"pratio": [1.1], "disp_coke": [0], "disp_pepsi": [0]}
at1 = {"pratio": 1.1, "disp_coke": 0, "disp_pepsi": 0}
ex16_6_lpm = sp.regress(fc, data=coke, robust="hc1")
ex16_6_lpm_p = mg(sp.margins_at(ex16_6_lpm, coke, at=at))
for name, est in (("probit", sp.probit), ("logit", sp.logit)):
    m = est(fc, data=coke)
    globals()[f"ex16_6_{name}"] = m
    globals()[f"ex16_6_{name}_ll"] = m.diagnostics.get("Log-Likelihood", np.nan)
    globals()[f"ex16_6_{name}_correct"] = 100 * sp.estat(m, "classification", print_results=False)["correctly_classified"]
    globals()[f"ex16_6_{name}_ame"] = mg(sp.margins(m, coke, variables=["pratio"]))
    globals()[f"ex16_6_{name}_me"] = mg(sp.margins(m, coke, variables=["pratio"], at=at1))
    globals()[f"ex16_6_{name}_p"] = mg(sp.margins_at(m, coke, at=at))
print(sp.regtable(ex16_6_lpm, ex16_6_probit, ex16_6_logit, model_labels=["LPM", "probit", "logit"]))

pr = ex16_6_probit
ex16_7_chi2a = sp.test(pr, "disp_coke")["statistic"]
ex16_7_chi2b = sp.test(pr, "disp_coke + disp_pepsi = 0")["statistic"]
ex16_7_lincom = lc(sp.lincom(pr, "disp_coke + disp_pepsi"))
ex16_7_chi2c = sp.test(pr, "disp_coke disp_pepsi")["statistic"]
ex16_7_chi2d = sp.test(pr, "pratio disp_coke disp_pepsi")["statistic"]
coke["disp"] = coke.disp_pepsi - coke.disp_coke
llu = ex16_6_probit_ll
for k, spec in enumerate(["pratio + disp_pepsi", "pratio + disp", "pratio", "1"], start=1):
    r = sp.probit(f"coke ~ {spec}", data=coke)
    globals()[f"ex16_8_lr{k}"] = 2 * (llu - r.diagnostics["Log-Likelihood"])
print("LR statistics:", [round(globals()[f"ex16_8_lr{k}"], 4) for k in range(1, 5)])

# %% [markdown]
# ## Example 16.9 — An endogenous regressor in a binary choice model
#
# ```stata
# ivregress 2sls lfp (educ=mothereduc) exper exper2 kidsl6 age, vce(robust) small
# ivprobit lfp (educ=mothereduc) exper exper2 kidsl6 age
# ```

# %%
mroz = read_data("mroz")
mroz["exper2"] = mroz.exper ** 2
x9 = "exper + exper2 + kidsl6 + age"
ex16_9_lpm = sp.regress(f"lfp ~ educ + {x9}", data=mroz, robust="hc1")
ex16_9_first = sp.regress(f"educ ~ {x9} + mothereduc", data=mroz)
mroz["vhat"] = np.asarray(ex16_9_first.residuals()).astype("float32").astype(float)
ex16_9_iv = sp.iv(f"lfp ~ {x9} + (educ ~ mothereduc)", data=mroz, small=True, robust="hc1")
ex16_9_cf = sp.regress(f"lfp ~ educ + {x9} + vhat", data=mroz, robust="hc1")
ivp = sp.ivprobit(mroz, y="lfp", x=["exper", "exper2", "kidsl6", "age"], endog="educ", instruments="mothereduc")
ex16_9_ivprobit = sub(ivp, [f"lfp:{v}" for v in ("educ", "exper", "exper2", "kidsl6", "age", "_cons")],
                      ["educ", "exper", "exper2", "kidsl6", "age", "_cons"])
print(ivp.summary())

# %% [markdown]
# ## Example 16.12 — Multinomial logit: no college, a two-year or a four-year college
#
# ```stata
# mlogit psechoice grades, baseoutcome(1)
# margins, at(grades=6.64)
# margins, dydx(grades) at(grades=6.64)
# ```
# `grades` runs from 1 (best) to 13 (worst); 6.64 is the median and 2.635
# the 5th percentile.

# %%
nels = read_data("nels_small")
ml = sp.mlogit("psechoice ~ grades", data=nels, base=0)
ex16_12_cc = sub(ml, ["[2.0]grades", "[2.0]_cons"], ["grades", "_cons"])
ex16_12_coll = sub(ml, ["[3.0]grades", "[3.0]_cons"], ["grades", "_cons"])
for g in (6.64, 2.635):
    nm = str(g).replace(".", "p")
    globals()[f"ex16_12_p_{nm}"] = mg(sp.margins_at(ml, nels, at={"grades": [g]}))
    globals()[f"ex16_12_me_{nm}"] = mg(sp.margins(ml, nels, variables=["grades"], at={"grades": g}))
ex16_12_ame = mg(sp.margins(ml, nels, variables=["grades"]))
print(ml.summary())

# %% [markdown]
# ## Example 16.13 — Conditional logit: soft drink choice
#
# 1,822 purchases of Pepsi, 7-Up or Coke, one row per brand. Coke is the base.
#
# ```stata
# asclogit choice price, case(id) alternatives(alt) basealternative(Coke)
# estat mfx
# estat mfx, at(Coke:price=1.10 Pepsi:price=1 SevenUp:price=1.25)
# ```
# The predicted probabilities and the price effects
# $\partial P_j / \partial price_k = \beta P_j (1[j=k] - P_k)$ are written out
# for `sp.nlcom`.

# %%
cola = read_data("cola").sort_values("id", kind="stable")
cola["alt"] = cola.groupby("id").cumcount() + 1          # 1 Pepsi, 2 SevenUp, 3 Coke
cola["pepsi"] = (cola.alt == 1).astype(float)
cola["sevenup"] = (cola.alt == 2).astype(float)
ex16_13 = sp.clogit("choice ~ price + pepsi + sevenup", data=cola, group="id")
ex16_13_ll = ex16_13.model_info["log_likelihood"]
print(ex16_13.summary())

brands, dummy = ["pepsi", "sevenup", "coke"], {"pepsi": " + pepsi", "sevenup": " + sevenup", "coke": ""}


def choice_effects(prices, tag):
    """Probabilities and price effects at the given prices, as ``estat mfx``."""
    v = {j: f"exp(price*{float(prices[j])!r}{dummy[j]})" for j in brands}
    total = " + ".join(v.values())
    prob = {j: f"({v[j]})/({total})" for j in brands}
    for j in brands:
        globals()[f"ex16_13_{tag}pr_{j}"] = float(sp.nlcom(ex16_13, prob[j])["estimate"])
        globals()[f"ex16_13_{tag}mfx_{j}"] = nl(*(
            sp.nlcom(ex16_13, f"price*({prob[j]})*({int(j == k)} - {prob[k]})") for k in brands))
    print(pd.Series({j: globals()[f"ex16_13_{tag}pr_{j}"] for j in brands}, name="Pr").round(4))


mean_price = cola.groupby("alt").price.mean()
choice_effects({"pepsi": mean_price[1], "sevenup": mean_price[2], "coke": mean_price[3]}, "mean_")
choice_effects({"pepsi": 1.00, "sevenup": 1.25, "coke": 1.10}, "at_")

# %% [markdown]
# ## Example 16.14 — Ordered probit

# %%
op = sp.oprobit("psechoice ~ grades", data=nels)
ex16_14 = sub(op, ["grades", "/cut1", "/cut2"])
for g in (6.64, 2.635):
    globals()[f"ex16_14_me_{str(g).replace('.', 'p')}"] = mg(sp.margins(op, nels, variables=["grades"], at={"grades": g}))

# %% [markdown]
# ## Example 16.15 — Poisson regression of doctor visits
#
# ```stata
# poisson docvis age female public
# nlcom exp(_b[_cons] + _b[age]*30 + _b[female] + _b[public])*_b[age]
# margins, dydx(age) at(age=(30 50 70) female=1 public=1)
# ```

# %%
rwm = read_data("rwm88_small")
ps = sp.poisson("docvis ~ age + female + public", data=rwm)
ex16_15 = ps
for a in (30, 50, 70):
    globals()[f"ex16_15_me_age{a}"] = nl(sp.nlcom(ps, f"exp(_cons + age*{a} + female + public)*age"))
    globals()[f"ex16_15_public{a}"] = nl(sp.nlcom(ps, f"exp(_cons + age*{a} + female + public) - exp(_cons + age*{a} + female)"))
ex16_15_margins_age = mg(pd.concat([sp.margins(ps, rwm, variables=["age"], at={"age": a, "female": 1, "public": 1})
                                    for a in (30, 50, 70)]))
b = ps.params
cons = next(k for k in ("Intercept", "_cons", "const") if k in b.index)
hat = np.exp(b[cons] + b["age"] * rwm.age + b["female"] * rwm.female + b["public"] * rwm.public)
dochat = np.floor(hat.astype("float32").astype(float) + 0.5)
ex16_15_corr = float(np.corrcoef(dochat, rwm.docvis)[0, 1])
print(ps.summary())

# %% [markdown]
# ## Example 16.16 — Tobit: married women's hours of work
#
# ```stata
# tobit hours educ exper age kidsl6, ll
# margins, dydx(educ) atmeans at(kidsl6=1) predict(ystar(0,.))
# margins, dydx(educ) atmeans at(kidsl6=1) predict(e(0,.))
# ```

# %%
fh = "hours ~ educ + exper + age + kidsl6"
ex16_16_ols = sp.regress(fh, data=mroz)
ex16_16_ols_pos = sp.regress(fh, data=mroz[mroz.hours > 0])
tb = sp.tobit(mroz, formula=fh, ll=0)
ex16_16_tobit = sub(tb, ["educ", "exper", "age", "kidsl6", "const"], ["educ", "exper", "age", "kidsl6", "_cons"])
ex16_16_sigma = float(tb.params["sigma"])
ex16_16_me_ystar = mg(sp.margins(tb, mroz, variables=["educ"], method="mem", at={"kidsl6": 1}, predict="ystar(0,.)"))
ex16_16_me_e = mg(sp.margins(tb, mroz, variables=["educ"], method="mem", at={"kidsl6": 1}, predict="e(0,.)"))
print(tb.summary())

# %% [markdown]
# ## Example 16.17 — Heckit: wages with sample selection
#
# ```stata
# probit lfp age educ kids mtr
# regress lwage educ exper imr
# heckman lwage educ exper, select(lfp=age educ kids mtr) twostep
# heckman lwage educ exper, select(lfp=age educ kids mtr)
# ```

# %%
mroz["lwage"] = np.log(mroz.wage.where(mroz.wage > 0))
mroz["kids"] = ((mroz.kidsl6 + mroz.kids618) > 0).astype(float)
ex16_17_ols = sp.regress("lwage ~ educ + exper", data=mroz[mroz.hours > 0])
ex16_17_probit = sp.probit("lfp ~ age + educ + kids + mtr", data=mroz)
w = np.asarray(ex16_17_probit.predict(mroz, what="link")).astype("float32").astype(float)
from scipy import stats
mroz["imr"] = (stats.norm.pdf(w) / stats.norm.cdf(w)).astype("float32").astype(float)
ex16_17_imr = sp.regress("lwage ~ educ + exper + imr", data=mroz)
for tag, method in (("heckit", "twostep"), ("ml", "ml")):
    h = sp.heckman(mroz, y="lwage", x=["educ", "exper"], select="lfp", z=["age", "educ", "kids", "mtr"], method=method)
    globals()[f"ex16_17_{tag}"] = sub(h, ["educ", "exper", "const"], ["educ", "exper", "_cons"])
    zs = ["age", "educ", "kids", "mtr", "const"]
    if method == "twostep":           # the probit of the first step, as a table
        se_tab = h.model_info["selection_equation"].set_index("variable")
        sb, ss = se_tab.coefficient[zs], se_tab.se[zs]
    else:                             # estimated jointly: select:... parameters
        sb, ss = h.params[[f"select:{z}" for z in zs]], h.std_errors[[f"select:{z}" for z in zs]]
    names = ["age", "educ", "kids", "mtr", "_cons"]
    globals()[f"ex16_17_{tag}_sel"] = Fit(pd.Series(sb.to_numpy(), index=names), pd.Series(ss.to_numpy(), index=names))
    if tag == "heckit":
        ex16_17_heckit_lambda = float(h.model_info["lambda_coef"])
    else:
        ex16_17_ml_ll = h.model_info.get("log_likelihood", np.nan)
print(sp.regtable(ex16_17_ols, ex16_17_imr))

# %% [markdown]
# ## Appendix 16D — Monte Carlo of the Tobit model
#
# y* = −9 + x + 4e with x ~ U(0, 20), e ~ N(0, 1), and y = max(y*, 0);
# N = 200, 1,000 replications drawn once (`poe_data.mc_tobit_csv`). OLS on
# the latent y*, OLS on y > 0, OLS on all y, and Tobit.

# %%
mc = pd.read_csv(mc_tobit_csv())
mc["x"] = 20 * mc.a
mc["ystar"] = -9 + mc.x + 4 * mc.u
mc["y"] = np.where(mc.ystar > 0, mc.ystar, 0.0)
rows = []
for _, d in mc.groupby("rep"):
    l, p, u = (sp.regress("ystar ~ x", data=d), sp.regress("y ~ x", data=d[d.y > 0]), sp.regress("y ~ x", data=d))
    t = sp.tobit(d, formula="y ~ x", ll=0)
    rows.append({"b1": l.params["Intercept"], "b2": l.params["x"], "b1p": p.params["Intercept"], "b2p": p.params["x"],
                 "b1u": u.params["Intercept"], "b2u": u.params["x"], "b1t": t.params["const"], "b2t": t.params["x"],
                 "se2t": t.std_errors["x"]})
sim = pd.DataFrame(rows)
for v in sim:
    globals()[f"ex16d_1_{v}"] = Fit(pd.Series({"mean": sim[v].mean()}), pd.Series({"mean": sim[v].std(ddof=1)}))
print(sim.mean().round(4))
