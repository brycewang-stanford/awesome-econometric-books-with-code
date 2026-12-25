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
# # Chapter 18 — Multinomial Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 18,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch18.do`](stata/ch18.do) runs the authors'
# `mus218multinomial.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the
# two. Choice of fishing mode, then ordered and bivariate health outcomes.
#
# Left out: `cmmprobit` and `cmmixlogit` (simulated likelihoods: the two
# programs draw differently), `hetoprobit` and `nlsur` (no StatsPAI
# counterpart).
#
# Original code for this chapter:
# [`mus218multinomial.do`](original/mus218multinomial.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, mg, summ

fish = read_data("mus218hk")
sec18_3_summ = summ(fish, ["income", "price", "crate", "dbeach", "dpier", "dprivate", "dcharter"])
ALT = ["beach", "pier", "private", "charter"]

# %% [markdown]
# ## 18.4 — Multinomial logit (base: beach)
#
# `sp.mlogit(base=0)` takes the position of the base outcome.
# ```stata
# mlogit mode income, baseoutcome(1) vce(robust)
# test income
# margins, dydx(*) predict(outcome(3))
# ```

# %%
mnl = sp.mlogit("mode ~ income", data=fish, base=0, robust="robust")
print(mnl.summary())
names = ["Pier_income", "Pier__cons", "Private_income", "Private__cons", "Charter_income", "Charter__cons"]
src = ["[2.0]income", "[2.0]_cons", "[3.0]income", "[3.0]_cons", "[4.0]income", "[4.0]_cons"]


def pick(res, src, names):
    return Fit(pd.Series(res.params[src].to_numpy(), index=names),
               pd.Series(res.std_errors[src].to_numpy(), index=names), nobs=int(res.nobs))


sec18_4_mnl = pick(mnl, src, names)
sec18_4_test = sp.test(mnl, "[2.0]income = 0, [3.0]income = 0, [4.0]income = 0")["chi2"]
rr = sp.mlogit("mode ~ income", data=fish, base=0, robust="robust", rrr=True)
sec18_4_rrr = pick(rr, src, names)
X = np.column_stack([np.ones(len(fish)), fish.income])
B = np.array([[0, 0]] + [[mnl.params[f"[{m}.0]_cons"], mnl.params[f"[{m}.0]income"]] for m in (2, 3, 4)])
P = np.exp(X @ B.T)
P /= P.sum(axis=1, keepdims=True)
sec18_4_pred = summ(pd.DataFrame(P, columns=[f"pmlogit{j}" for j in range(1, 5)]),
                    [f"pmlogit{j}" for j in range(1, 5)])
sec18_4_margins3 = mg(sp.margins_at(mnl, fish, at={}, category=3))
sec18_4_ame3 = mg(sp.margins(mnl, fish, variables=["income"], category=3))
sec18_4_mem3 = mg(sp.margins(mnl, fish, variables=["income"], category=3, method="mem"))

# %% [markdown]
# ## 18.5 — Conditional logit with price and catch rate
#
# `cmclogit` with case-specific income is `clogit` on the long data with an
# alternative constant and income × alternative for every non-base
# alternative; its robust standard errors cluster on the case.

# %%
long = []
for a in ALT:
    t = pd.DataFrame({"id": np.arange(1, len(fish) + 1), "fishmode": a,
                      "d": fish[f"d{a}"], "p": fish[f"p{a}"], "q": fish[f"q{a}"], "income": fish.income})
    long.append(t)
long = pd.concat(long).sort_values(["id", "fishmode"]).reset_index(drop=True)
for a in ["charter", "pier", "private"]:
    long[f"{a}__cons"] = (long.fishmode == a).astype(float)
    long[f"{a}_income"] = long[f"{a}__cons"] * long.income
inc_terms = [f"{a}_{v}" for a in ["charter", "pier", "private"] for v in ["income", "_cons"]]
inc_cols = [f"{a}_{v}" if v != "_cons" else f"{a}__cons" for a in ["charter", "pier", "private"]
            for v in ["income", "_cons"]]
cl = sp.clogit("d ~ p + q + " + " + ".join(inc_cols), data=long, group="id", cluster="id")
print(cl.summary())
sec18_5_cl = pick(cl, ["p", "q"] + inc_cols, ["fishmode_p", "fishmode_q"] + inc_terms)
xb = sum(cl.params[v] * long[v] for v in ["p", "q"] + inc_cols)
long["pasclogit"] = np.exp(xb) / np.exp(xb).groupby(long.id).transform("sum")
sec18_5_pred = summ(long, ["pasclogit"])
cl0 = sp.clogit("d ~ " + " + ".join(inc_cols), data=long, group="id", cluster="id")
sec18_5_cl_income = pick(cl0, inc_cols, inc_terms)

# %% [markdown]
# ### Marginal effects of price
#
# ```stata
# margins, dydx(p)
# margins, dydx(p) alternative(private)
# ```
# `sp.clogit(alt=, case_vars=, base=)` is `cmclogit` itself, and
# `sp.margins` after it gives the average dy/dx of each alternative's
# probability with respect to each alternative's price.

# %%
cm = sp.clogit("d ~ p + q", data=long, group="id", alt="fishmode", case_vars=["income"], base="beach",
               cluster="id")
ame = sp.margins(cm, long, variables=["p"])
print(ame)
sec18_5_ame_p = mg(ame)
sec18_5_ame_p_private = mg(ame[ame.alternative == "private"])

# %% [markdown]
# ## 18.6 — Nested logit: shore (pier, beach) against boat (private, charter)
#
# ```stata
# nlogit d p q || type:, base(shore) || fishmode: income, case(id) vce(robust)
# ```

# %%
for a in ["charter", "pier", "private"]:
    long[f"inc_{a}"] = long[f"{a}_income"]
nl = sp.nlogit(long, "d", x=["p", "q", "inc_charter", "inc_pier", "inc_private"], chid="id", alt="fishmode",
               nests={"shore": ["pier", "beach"], "boat": ["private", "charter"]}, base="beach",
               vce="robust")
print(nl.summary())
sec18_6_ll = nl.model_info["ll"]
src_nl = ["p", "q", "inc_charter", "_cons:charter", "inc_pier", "_cons:pier", "inc_private", "_cons:private",
          "lambda:shore", "lambda:boat"]
names_nl = ["fishmode_p", "fishmode_q", "charter_income", "charter__cons", "pier_income", "pier__cons",
            "private_income", "private__cons", "/type_shore_tau", "/type_boat_tau"]
sec18_6_nl = pick(nl, src_nl, names_nl)
sec18_6_nl.nobs = int(nl.model_info["n_rows"])     # nlogit's N counts the rows (4,728), not the 1,182 choices

# %% [markdown]
# ## 18.7 — Multinomial probit with independent errors
#
# `sp.mprobit` has no robust variance, so both programs use the default
# (observed information) here.

# %%
mp = sp.mprobit(long, "d", case_vars="income", chid="id", alt="fishmode", base="beach",
                correlation="independent", stddev="homoskedastic")
print(mp.summary())
src_mp = ["pier:income", "pier:_cons", "private:income", "private:_cons", "charter:income", "charter:_cons"]
sec18_7_mprobit = Fit(pd.Series(mp.params[src_mp].to_numpy(), index=names),
                      pd.Series(mp.std_errors[src_mp].to_numpy(), index=names), nobs=len(fish))

# %% [markdown]
# ## 18.9 — Ordered logit and probit: health status

# %%
rhie = read_data("mus218rhie")
r = rhie[rhie.year == 2].copy()
r["hlthpf"] = r.hlthp + r.hlthf
r["hlthe"] = 1 - r.hlthpf - r.hlthg
r["hlthstat"] = np.select([r.hlthpf == 1, r.hlthg == 1, r.hlthe == 1], [1.0, 2.0, 3.0], np.nan)
sec18_9_summ = summ(r, ["hlthstat", "age", "linc", "ndisease"])
xo = ["age", "linc", "ndisease"]
names_o = ["hlthstat_age", "hlthstat_linc", "hlthstat_ndisease", "/_cut1", "/_cut2"]
src_o = ["age", "linc", "ndisease", "/cut1", "/cut2"]
ol = sp.ologit("hlthstat ~ age + linc + ndisease", data=r, robust="robust")
print(ol.summary())
sec18_9_ologit = pick(ol, src_o, names_o)
xb = sum(ol.params[v] * r[v] for v in xo)
from scipy.special import expit

p1 = expit(ol.params["/cut1"] - xb)
p2 = expit(ol.params["/cut2"] - xb) - p1
sec18_9_pred = summ(pd.DataFrame({"p1ologit": p1, "p2ologit": p2, "p3ologit": 1 - p1 - p2}),
                    ["p1ologit", "p2ologit", "p3ologit"])
sec18_9_mem3 = mg(sp.margins(ol, r, variables=xo, category=3, method="mem"))
sec18_9_oprobit = pick(sp.oprobit("hlthstat ~ age + linc + ndisease", data=r, robust="robust"), src_o, names_o)

# %% [markdown]
# ## 18.10 — Bivariate probit: excellent health and a dental visit

# %%
sec18_10_corr = r[["hlthe", "dmdu"]].corr().iloc[0, 1]
bi = sp.biprobit(r, "hlthe", "dmdu", xo, robust="robust")
print(bi.summary())


def bi_fit(m, x1, x2):
    names = [f"hlthe_{v}" for v in x1 + ["_cons"]] + [f"dmdu_{v}" for v in x2 + ["_cons"]] + ["/athrho"]
    src = [f"eq1:{v}" for v in x1 + ["Intercept"]] + [f"eq2:{v}" for v in x2 + ["Intercept"]]
    rho = float(m.model_info["rho"])
    se_rho = float(m.std_errors["rho"])
    b = np.r_[m.params[src].to_numpy(), np.arctanh(rho)]
    s = np.r_[m.std_errors[src].to_numpy(), se_rho / (1 - rho ** 2)]
    return Fit(pd.Series(b, index=names), pd.Series(s, index=names), nobs=len(r))


sec18_10_biprobit = bi_fit(bi, xo, xo)
sec18_10_rho = float(bi.model_info["rho"])
from scipy.stats import multivariate_normal, norm

xb1 = bi.params["eq1:Intercept"] + sum(bi.params[f"eq1:{v}"] * r[v] for v in xo)
xb2 = bi.params["eq2:Intercept"] + sum(bi.params[f"eq2:{v}"] * r[v] for v in xo)
p11 = np.array(multivariate_normal(mean=[0, 0], cov=[[1, sec18_10_rho], [sec18_10_rho, 1]])
               .cdf(np.column_stack([xb1, xb2]), rng=np.random.default_rng(0)))
pred = pd.DataFrame({"biprob1": norm.cdf(xb1), "biprob2": norm.cdf(xb2), "biprob11": p11,
                     "biprob10": norm.cdf(xb1) - p11})
sec18_10_pred = summ(pred, list(pred.columns))
su = sp.biprobit(r, "hlthe", "dmdu", ["age", "linc"], x2=xo, robust="robust")
sec18_10_sur = bi_fit(su, ["age", "linc"], xo)

# %%
PARITY_NOTES = {
    "sec18_6_nl": "the likelihood is very flat in the nest parameters (standard errors 88 and 123). Stata's nlogit is "
                  "continued from its own estimates with tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12); at its "
                  "default rule tau of boat is 32.5876 instead of 32.6165. The coefficients then agree to 3e-7; Stata's "
                  "robust standard errors rest on numerical second derivatives and are up to 2e-3 larger. An "
                  "independent calculation with complex-step scores gives StatsPAI's to 1e-6",
}
