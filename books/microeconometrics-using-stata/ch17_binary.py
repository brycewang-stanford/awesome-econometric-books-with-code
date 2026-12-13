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
# # Chapter 17 — Binary Outcome Models
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 17,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch17.do`](stata/ch17.do) runs the authors'
# `mus217binary.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
# Private supplementary health insurance in the Health and Retirement Study.
#
# The Hosmer–Lemeshow test is `sp.logit_gof(groups=)` and `hetprobit` is
# `sp.hetprobit`. Left out: `eprobit` and `locreg` (no StatsPAI
# counterpart), `prvalue` / `prchange` (spost), and graphs.
#
# Original code for this chapter:
# [`mus217binary.do`](original/mus217binary.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data
from musfit import Fit, mg, summ

hrs = read_data("mus217hrs")
xl = ["age", "hstatusg", "hhincome", "educyear", "married", "hisp"]
xv = ["retire"] + xl
f = "ins ~ " + " + ".join(xv)
sec17_3_summ = summ(hrs, ["ins", "retire"] + xl)

# %% [markdown]
# ## 17.4 — Logit, probit and linear probability models

# %%
sec17_4_logit_rob = sp.logit(f, data=hrs, robust="robust")
sec17_4_logit = sp.logit(f, data=hrs)
sec17_4_probit = sp.probit(f, data=hrs)
sec17_4_probit_rob = sp.probit(f, data=hrs, robust="robust")
sec17_4_ols = sp.regress(f, data=hrs)
sec17_4_ols_rob = sp.regress(f, data=hrs, robust="hc1")
print(pd.DataFrame({"logit": sec17_4_logit.params, "probit": sec17_4_probit.params,
                    "LPM": sec17_4_ols.params.rename({"Intercept": "_cons"})}).round(4))

# %% [markdown]
# ## Specification tests
#
# ```stata
# testparm $intlist          // age interacted with every regressor
# lrtest B
# estat classification
# ```

# %%
h = hrs.copy()
for v in ["age", "hstatusg", "hhincome", "educyear", "married", "hisp"]:
    h[f"age_{v}"] = h.age * h[v]
inter = [f"age_{v}" for v in ["age", "hstatusg", "hhincome", "educyear", "married", "hisp"]]
fi = f + " + " + " + ".join(inter)
mi = sp.logit(fi, data=h, robust="robust")
sec17_4_testparm = sp.test(mi, " ".join(inter))["chi2"]
sec17_4_lrtest = sp.lrtest(sp.logit(f, data=h), sp.logit(fi, data=h)).chi2
sec17_4_glm = sp.glm(f, data=hrs, family="binomial", robust="robust")
cl = sp.estat(sec17_4_logit, "classification", print_results=False)
sec17_4_sens, sec17_4_spec = 100 * cl["sensitivity"], 100 * cl["specificity"]
sec17_4_correct = 100 * cl["correctly_classified"]

# %% [markdown]
# ## 17.5 — Fitted probabilities against income, and the ROC area

# %%
l1 = sp.logit("ins ~ hhincome", data=hrs)
d = hrs.copy()
d["plogit"] = np.asarray(l1.predict(d))
d["pprobit"] = np.asarray(sp.probit("ins ~ hhincome", data=hrs).predict(d))
d["pols"] = np.asarray(sp.regress("ins ~ hhincome", data=hrs).predict(d))
sec17_5_pred = summ(d, ["ins", "plogit", "pprobit", "pols"])
roc = sp.roc_curve(d.ins, d.plogit)
print(roc.summary() if hasattr(roc, "summary") else roc)
sec17_5_auc = roc.auc

# Hosmer-Lemeshow tests with 4 and 10 groups after the logit (`estat gof, group()`)
sec17_5_gof4 = sp.logit_gof(sec17_4_logit, groups=4)
sec17_5_gof10 = sp.logit_gof(sec17_4_logit, groups=10)
print(sec17_5_gof4["statistic"], sec17_5_gof10["statistic"])

# %% [markdown]
# ## 17.6 — Marginal effects
#
# ```stata
# margins, at(age=65 retire=0 hstatusg=1 hhincome=50 educyear=17 married=1 hisp=0)
# logit ins i.retire age i.hstatusg hhincome educyear i.married i.hisp, vce(robust)
# margins, dydx(*)            // average marginal effects
# margins, dydx(*) atmeans
# margins, dydx(*) at(retire=1 age=75 ...)
# ```

# %%
at = dict(age=65, retire=0, hstatusg=1, hhincome=50, educyear=17, married=1, hisp=0)
sec17_6_at = mg(sp.margins_at(sec17_4_logit_rob, hrs, at=at))
fv = sp.logit("ins ~ C(retire) + age + C(hstatusg) + hhincome + educyear + C(married) + C(hisp)",
              data=hrs, robust="robust")
order = ["retire", "age", "hstatusg", "hhincome", "educyear", "married", "hisp"]
sec17_6_ame = mg(sp.margins(fv, hrs, variables=order))
sec17_6_mem = mg(sp.margins(fv, hrs, variables=order, method="mem"))
mer = dict(retire=1, age=75, hstatusg=1, hhincome=35, educyear=12, married=1, hisp=1)
sec17_6_mer = mg(sp.margins(fv, hrs, variables=order, at=mer))
print(sp.margins(fv, hrs, variables=order))

# %% [markdown]
# ## 17.7 — A RESET-type check

# %%
b = sec17_4_logit.params
xb = b.iloc[0] + sum(b[v] * hrs[v] for v in xv)
m2 = sp.logit(f + " + xbhatsq", data=hrs.assign(xbhatsq=xb ** 2), robust="robust")
sec17_7_xbhatsq = sp.test(m2, "xbhatsq = 0")["chi2"]

# %% [markdown]
# ## 17.8 — Heteroskedastic probit
#
# ```stata
# hetprobit ins retire $xlist, het(age chronic) vce(robust)
# ```
# The likelihood is flat (Wald χ² 0.96). Stata's default tolerances stop
# about 1e-3 short of the maximum, so the do-file tightens them.

# %%
hp = sp.hetprobit(hrs, formula=f, het=["age", "chronic"], vce="robust")
main = [t for t in hp.params.index if not t.startswith("lnsigma:")]
sec17_8_hetprobit = Fit(hp.params[main], hp.std_errors[main], nobs=int(hp.nobs))
het = [t for t in hp.params.index if t.startswith("lnsigma:")]
sec17_8_hetprobit_lnsigma = Fit(hp.params[het].rename(lambda t: t.split(":")[1]),
                                hp.std_errors[het].rename(lambda t: t.split(":")[1]))

# %% [markdown]
# ## 17.9 — Endogenous log household income
#
# ```stata
# ivprobit ins $xlist2 (linc = retire sretire), vce(robust)
# ivprobit ins $xlist2 (linc = retire sretire), twostep
# ivregress 2sls ins $xlist2 (linc = retire sretire), vce(robust)
# gmm (ins - normal({xb:linc $xlist2 _cons})), instruments($xlist2 $ivlist2)
# ```

# %%
h = hrs.assign(linc=np.log(hrs.hhincome.where(hrs.hhincome > 0)))      # ln(0) is missing
x2 = ["female", "age", "age2", "educyear", "married", "hisp", "white", "chronic", "adl", "hstatusg"]
X2 = " + ".join(x2)
sec17_9_probit = sp.probit(f"ins ~ linc + {X2}", data=h, robust="robust")
order = ["linc"] + x2 + ["_cons"]


def iv_block(r, prefix="ins:"):
    names = order[:-1] + ["Intercept"]
    if prefix + "linc" in r.params.index:
        names = [prefix + v for v in names]
    return Fit(pd.Series(r.params[names].to_numpy(), index=order),
               pd.Series(r.std_errors[names].to_numpy(), index=order), nobs=int(r.nobs))


ivp = sp.ivprobit(h, "ins", x=x2, endog="linc", instruments=["retire", "sretire"], vce="robust")
print(ivp.summary())
sec17_9_ivprobit = iv_block(ivp)
sec17_9_ivprobit_2s = iv_block(sp.ivprobit(h, "ins", x=x2, endog="linc",
                                          instruments=["retire", "sretire"], method="twostep"))
lpm = sp.iv(f"ins ~ {X2} + (linc ~ retire + sretire)", data=h, robust="hc1", small=False)
sec17_9_lpm_iv = lpm
sec17_9_overid = lpm.diagnostics.get("Robust score chi2 (overid)",
                                     sp.estat(lpm, "overid", print_results=False)["statistic"])

g = h.dropna(subset=["ins", "linc", "retire", "sretire"] + x2)
Xg = np.column_stack([g[["linc"] + x2].to_numpy(float), np.ones(len(g))])
Zg = np.column_stack([g[x2 + ["retire", "sretire"]].to_numpy(float), np.ones(len(g))])
y = g.ins.to_numpy(float)
from scipy.stats import norm

p0 = sec17_9_probit.params
b0 = p0[["linc"] + x2 + [p0.index[0]]].to_numpy()
gm = sp.gmm(lambda th, _d: Zg * (y - norm.cdf(Xg @ th))[:, None], b0, method="twostep", small=False,
            W=np.linalg.inv(Zg.T @ Zg / len(g)), param_names=["linc"] + x2 + ["_cons"],
            jacobian=lambda th, _d: -(Zg * norm.pdf(Xg @ th)[:, None]).T @ Xg / len(g))
print(gm.summary())
sec17_9_gmm = Fit(pd.Series(gm.params.to_numpy(), index=[f"xb_{v}" for v in order]),
                  pd.Series(gm.std_errors.to_numpy(), index=[f"xb_{v}" for v in order]), nobs=len(g))
sec17_9_gmm_J = gm.diagnostics["J_stat"]

# %% [markdown]
# ## 17.10 — Grouped data: proportions by age
#
# `collapse` takes means, so r = n × (share insured).

# %%
w = hrs.copy()
w["num_in_cell"] = w.groupby("age").ins.transform("count")
w["num_ins_in_cell"] = w.num_in_cell * w.ins
grp = w.groupby("age", as_index=False).agg(n=("num_in_cell", "mean"), r=("num_ins_in_cell", "mean"),
                                           av_ins=("ins", "mean"), av_educyear=("educyear", "mean"),
                                           av_hstatusg=("hstatusg", "mean"))
grp = grp[grp.n >= 5].copy()
sec17_10_summ = summ(grp, ["n", "r", "av_ins", "av_educyear", "av_hstatusg"])
grp["share"] = grp.r / grp.n
sec17_10_glm = sp.glm("share ~ av_educyear + av_hstatusg", data=grp, family="binomial", weights="n")
from scipy.special import expit

nlg = sp.nls(lambda c, d: expit(c["e"] * d.av_educyear + c["h"] * d.av_hstatusg + c["b0"]), grp,
             y="av_ins", start=dict(e=0.0, h=0.0, b0=0.0), vce="robust")
names = ["xb_av_educyear", "xb_av_hstatusg", "b0__cons"]
sec17_10_nl = Fit(pd.Series(nlg.params.to_numpy(), index=names),
                  pd.Series(nlg.std_errors.to_numpy(), index=names), nobs=len(grp))
sec17_10_fracreg = sp.fracreg(grp, y="av_ins", x=["av_educyear", "av_hstatusg"], link="logit", robust="robust")
sec17_10_ols = sp.regress("av_ins ~ av_educyear + av_hstatusg", data=grp, robust="hc1")
