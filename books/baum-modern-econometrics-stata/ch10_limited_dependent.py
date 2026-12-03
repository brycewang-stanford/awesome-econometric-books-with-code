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
# # Chapter 10 — Models of discrete and limited dependent variables
#
# Baum, *An Introduction to Modern Econometrics Using Stata*, 2nd edition,
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The author's do-file is [`original/ch10.do`](original/ch10.do); the Stata
# reference run is [`stata/ch10.do`](stata/ch10.do). Results are numbered
# `ex10_1`, `ex10_2`, ... in the order of the do-file.
#
# `sp.margins` gives delta-method standard errors. Where the book asks for
# `margins, ..., vce(unconditional)`, the unconditional standard errors are
# computed with `bm_margins.unconditional` from the model's log likelihood;
# the do-file also exports the delta-method versions (`_delta`).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from scipy.special import gammaln
from bm_data import fetch, read, webuse
from bm_margins import unconditional
from bmfit import Fit, avg_elasticity, cons, f32, mg, ordered, scalars, summ, test_dict, vec


def mrows(table, names):
    """The rows of an ``sp.margins`` table in Stata's order of the variables."""
    return mg(table.set_index("variable").loc[names].reset_index())


def detail_fit(res, rename=None, drop=()):
    """A CausalResult's coefficient table (``detail``) as a model to compare."""
    t = res.detail.set_index("variable").drop(list(drop), errors="ignore")
    if rename:
        t = t.rename(index=rename)
    return Fit(t["coefficient"], t["se"], int(res.model_info.get("n_total", res.n_obs)))


# %% [markdown]
# ## Binary choice: probit

# %%
ww = read("womenwk")
w = ww[ww["children"] != 5].copy()
print(w["work"].value_counts().sort_index())
ex10_1 = summ(w, ["work", "age", "married", "children", "education"])

# Stata: probit work age i.married i.children education
pr = sp.probit("work ~ age + C(married) + C(children) + education", data=w)
ex10_2 = ordered(pr, "age", "C(married)", "C(children)", "education")
ex10_2_ll = scalars(ll=pr.model_info["ll"] if "ll" in pr.model_info else pr.llf)
print(pr.summary())
# Stata: margins children
ex10_3 = mg(sp.margins_at(pr, w, at={"children": [0, 1, 2, 3, 4]}))
# Stata: margins, dydx(*)
ORDER = ["age", "1.married", "1.children", "2.children", "3.children", "4.children", "education"]
ex10_4 = mrows(sp.margins(pr, w), ORDER)
print(ex10_4.params)

# %%
# Stata: probit work i.married c.age##i.children education; testparm c.age#i.children
pr5 = sp.probit("work ~ C(married) + age * C(children) + education", data=w)
ex10_5 = ordered(pr5, "C(married)", "age", "C(children)[T.", "age:C(children)", "education")
r = pr5.test([t for t in pr5.params.index if t.startswith("age:")])
ex10_5_test = scalars(stat=r["chi2"], df=4, p=stats.chi2.sf(r["chi2"], 4))
# Stata: margins children, at(age=(20 25 30 35 40))
m6 = sp.margins_at(pr5, w, at={"age": [20, 25, 30, 35, 40], "children": [0, 1, 2, 3, 4]})
ex10_6 = mg(m6)
fig, ax = plt.subplots(figsize=(6, 4))
for (c, d), ls in zip(m6.groupby("children"), ["-", "--", ":", "-.", (0, (5, 1))]):
    ax.errorbar(d["age"], d["margin"], yerr=1.96 * d["se"], ls=ls, capsize=2, label=f"{c} children")
ax.set_xlabel("age"); ax.set_ylabel("Pr(work)"); ax.legend(fontsize=8)
ax.set_title("Predictive margins of children with 95% CIs")
plt.show()

# %% [markdown]
# ## Grouped binomial data: the 2024 election
#
# `glm Harris ..., family(binomial Total)` is the R-style
# `cbind(successes, failures)` outcome. With frequency weights as well,
# `sp.glm` refuses the `cbind` form, so the weighted fit uses the vote share
# with the weight `Total × EV`.

# %%
el = read("election2024")
ex10_7 = summ(el, ["Harris", "Trump", "Other", "Total", "Margin_Change", "Turnout_Change", "EV"])
H_MA, T_MA = 2126518 / 3473668, 1251303 / 3473668
ex10_8 = scalars(H_MA=H_MA, T_MA=T_MA, lH=np.log(H_MA / (1 - H_MA)), lT=np.log(T_MA / (1 - T_MA)))
print(ex10_8.params)

# %%
el["Fail"] = el["Total"] - el["Harris"]
# Stata: glm Harris Turnout_Change Margin_Change, family(binomial Total) link(logit) eform
ex10_9 = sp.glm("cbind(Harris, Fail) ~ Turnout_Change + Margin_Change", data=el, family="binomial")
print(np.exp(ex10_9.params))
# Stata: glm Harris Turnout_Change Margin_Change [fw=EV], family(binomial Total) link(logit) eform
el["share"] = el["Harris"] / el["Total"]
el["w_EV"] = el["Total"] * el["EV"]
g10 = sp.glm("share ~ Turnout_Change + Margin_Change", data=el, family="binomial", weights="w_EV")
# [fw=EV]: the number of observations is the sum of the weights
ex10_10 = Fit(g10.params, g10.std_errors, int(el["EV"].sum()))
print(np.exp(g10.params))

# %% [markdown]
# ## Logit

# %%
# Stata: logit work age i.married i.children education; margins, dydx(*)
lg = sp.logit("work ~ age + C(married) + C(children) + education", data=w)
ex10_11 = ordered(lg, "age", "C(married)", "C(children)", "education")
ex10_12 = mrows(sp.margins(lg, w), ORDER)
# Stata: logit, or
print(np.exp(lg.params))
# Stata: margins, dydx(children)
mc = sp.margins(lg, w, variables=["children"])
ex10_13 = mg(mc)
fig, ax = plt.subplots(figsize=(5, 3))
ax.errorbar(range(1, 5), mc["dy/dx"], yerr=1.96 * mc["se"], fmt="o", capsize=3)
ax.set_xticks(range(1, 5)); ax.set_xlabel("children"); ax.set_ylabel("Effect on Pr(work)")
ax.axhline(0, color="grey", lw=0.8)
plt.show()

# %% [markdown]
# ## Fractional response: 401(k) participation rates
#
# `sp.fracreg` takes a list of regressors, not a formula, so the square of
# `ltotemp` is its own column and `sole` is a number. For `margins`, the
# same quasi-likelihood model is fitted with `sp.glm(family="binomial",
# link="probit")` and a formula, so that the effects of `ltotemp` go
# through its square and `sole` is a factor; with `robust="robust"` its
# standard errors are `fracreg`'s.

# %%
k = webuse("401k")
ex10_14 = summ(k, ["prate", "mrate", "totemp", "age", "sole", "ltotemp"])
k["ltotemp2"] = k["ltotemp"] ** 2
# Stata: fracreg probit prate mrate c.ltotemp##c.ltotemp c.age i.sole, vce(robust)
ex10_15 = sp.fracreg(k, y="prate", x=["mrate", "ltotemp", "ltotemp2", "age", "sole"], link="probit")
print(ex10_15.summary())
fq = sp.glm("prate ~ mrate + ltotemp + I(ltotemp**2) + age + C(sole)", data=k, family="binomial",
            link="probit", robust="robust")
# Stata: margins, dydx(mrate age sole)
ex10_16 = mrows(sp.margins(fq, k, variables=["mrate", "age", "sole"]), ["mrate", "age", "1.sole"])
# Stata: margins, dyex(ltotemp)
ex10_17 = Fit(*[pd.Series([v], index=["m1"]) for v in avg_elasticity(fq, k, "ltotemp", kind="dyex")])
print(ex10_16.params, ex10_17.params)
# Stata: fracreg logit ..., or
ex10_18 = sp.fracreg(k, y="prate", x=["mrate", "ltotemp", "ltotemp2", "age", "sole"], link="logit")
print(np.exp(ex10_18.params))

# %% [markdown]
# ## Ordered logit: bond ratings

# %%
pan = read("panel84extract")
ex10_19 = summ(pan, ["rating83c", "ia83", "dia"])
print(pan["rating83c"].value_counts().sort_index())
# Stata: ologit rating83c ia83 dia
ol = sp.ologit("rating83c ~ ia83 + dia", data=pan)
ex10_20 = Fit(ol.params[["ia83", "dia"]], ol.std_errors[["ia83", "dia"]], int(ol.nobs))
ex10_20_cuts = scalars(cut1=ol.params["/cut1"], cut2=ol.params["/cut2"], cut3=ol.params["/cut3"],
                       ll=ol.model_info.get("ll", getattr(ol, "llf", np.nan)))
# Stata: predict spBA_B_C spBAA spAA_A spAAA
probs = pd.DataFrame(np.asarray(ol.predict(pan)), index=pan.index,
                     columns=["spBA_B_C", "spBAA", "spAA_A", "spAAA"]).apply(f32)
ex10_21 = summ(probs, list(probs.columns))
both = probs.assign(rating83c=pan["rating83c"])
print(both.loc[[probs["spAAA"].idxmax(), probs["spBA_B_C"].idxmax()]])

# %% [markdown]
# ## Count data: Poisson and negative binomial

# %%
print(ww["children"].value_counts().sort_index())
fc = "children ~ C(work) * C(married) + education"
CNT = ["C(work)[T.1.0]", "C(married)[T.1.0]", "C(work)[T.1.0]:C(married)[T.1.0]", "education"]
# Stata: poisson children i.work##i.married education [, vce(robust)]
ex10_22 = ordered(sp.poisson(fc, data=ww), *CNT)
po = sp.poisson(fc, data=ww, robust="robust")
ex10_23 = ordered(po, *CNT)

y = ww["children"].to_numpy()
wk, ma, ed = (ww[v].to_numpy() for v in ("work", "married", "education"))
one = np.ones(len(y))


def Xc(a, c, e):
    a, c = a * one, c * one
    return np.column_stack([a, c, a * c, e, one])


def count_effects(b):
    """Per-observation dydx of work and married (discrete changes) and of education."""
    mu = lambda a, c, e: np.exp(Xc(a, c, e) @ b[:5])
    return np.column_stack([mu(1, ma, ed) - mu(0, ma, ed), mu(wk, 1, ed) - mu(wk, 0, ed),
                            b[3] * mu(wk, ma, ed)])


def ll_poisson(b):
    xb = Xc(wk, ma, ed) @ b[:5]
    return y * xb - np.exp(xb) - gammaln(y + 1)


b_po = po.params[CNT + [cons(po.params)]].to_numpy()
# Stata: margins, dydx(*) vce(unconditional)
m, se = unconditional(b_po, ll_poisson, count_effects)
ex10_24 = Fit(pd.Series(m, index=["m1", "m2", "m3"]), pd.Series(se, index=["m1", "m2", "m3"]))
ex10_24_delta = mrows(sp.margins(po, ww), ["1.work", "1.married", "education"])
print(pd.DataFrame({"dydx": m, "unconditional": se, "delta": ex10_24_delta.std_errors.to_numpy()}))

# %%
# Stata: nbreg children i.work##i.married education, vce(robust)
nb = sp.nbreg(fc, data=ww, robust="robust")
ex10_25 = ordered(nb, *CNT)
alpha = nb.model_info["dispersion"]
ex10_25_alpha = scalars(lnalpha_nb=np.log(alpha), alpha_nb=alpha)


def ll_nbreg(b):
    mu, a = np.exp(Xc(wk, ma, ed) @ b[:5]), np.exp(b[5])
    return (gammaln(y + 1 / a) - gammaln(1 / a) - gammaln(y + 1)
            - (1 / a) * np.log1p(a * mu) + y * (np.log(a * mu) - np.log1p(a * mu)))


m, se = unconditional(np.r_[nb.params[CNT + [cons(nb.params)]].to_numpy(), np.log(alpha)], ll_nbreg,
                      count_effects)
ex10_26 = Fit(pd.Series(m, index=["m1", "m2", "m3"]), pd.Series(se, index=["m1", "m2", "m3"]))
ex10_26_delta = mrows(sp.margins(nb, ww), ["1.work", "1.married", "education"])

# %% [markdown]
# ## Zero-inflated negative binomial
#
# Every person with `phylim = 1` has at least one emergency-room visit, so
# the inflation coefficient of `phylim` runs off to minus infinity: both
# programs stop at an arbitrary large negative value (Stata −15.5, StatsPAI
# −63) with a meaningless standard error. The count equation and `lnalpha`
# are identified and agree.

# %%
meps = read("meps2003_er")
ex10_27 = summ(meps, ["er", "medicaid", "actlim", "totchr", "phylim"])
print(meps["er"].value_counts().sort_index().head(8))
print(pd.crosstab(meps["phylim"], meps["er"] > 0))
# Stata: zinb er medicaid actlim totchr, inflate(phylim) vce(robust)
zi = sp.zinb("er ~ medicaid + actlim + totchr", data=meps, inflate=["phylim"], robust="robust")
ZI = ["medicaid", "actlim", "totchr", cons(zi.params)]
ex10_28 = Fit(zi.params[ZI], zi.std_errors[ZI], int(zi.nobs))
ex10_28_inflate = Fit(zi.params[["inflate_phylim", "inflate_const"]].rename(lambda s: s[8:]),
                      zi.std_errors[["inflate_phylim", "inflate_const"]].rename(lambda s: s[8:]),
                      int(zi.nobs))
ex10_28_alpha = scalars(lnalpha_zinb=zi.params["ln_alpha"], ll=zi.model_info["ll"])
print(zi.summary())

# %% [markdown]
# ## Truncated regression

# %%
lab = read("laborsub")
ex10_29 = summ(lab, ["whrs", "kl6", "k618", "wa", "we"])
# Stata: regress whrs kl6 k618 wa we if whrs > 0
ex10_30 = sp.regress("whrs ~ kl6 + k618 + wa + we", data=lab[lab["whrs"] > 0])
# Stata: truncreg whrs kl6 k618 wa we, ll(0)
tr = sp.truncreg(lab, y="whrs", x=["kl6", "k618", "wa", "we"], ll=0)
ex10_31 = tr
ex10_31_sigma = scalars(sigma_trunc=np.exp(tr.params["ln_sigma"]),
                        ll=tr.model_info.get("ll", tr.model_info.get("log_likelihood", np.nan)))
print(sp.esttab(ex10_30, tr, se=True))

# %% [markdown]
# ## Tobit

# %%
ex10_32 = summ(ww, ["lwf", "age", "married", "children", "education"])
TX = ["age", "married", "children", "education"]
# Stata: regress lwf age married children education, vce(robust)
ex10_33 = sp.regress("lwf ~ " + " + ".join(TX), data=ww, robust="hc1")
# Stata: tobit lwf age married children education, ll(0) vce(robust)
tb = sp.tobit(ww, y="lwf", x=TX, ll=0, vce="robust")
ex10_34 = detail_fit(tb, drop=["sigma"])
ex10_34_sigma = scalars(sigma_tobit=tb.model_info["sigma"])
ex10_34_ll = scalars(ll=tb.model_info["log_likelihood"])
print(tb.detail)
yl = ww["lwf"].to_numpy()
XT = np.column_stack([ww[TX].to_numpy(), one])
cens = yl <= 0


def ll_tobit(b):
    xb, s = XT @ b[:5], b[5]
    return np.where(cens, stats.norm.logcdf(-xb / s), stats.norm.logpdf((yl - xb) / s) - np.log(s))


def tobit_pr(b):
    """dPr(y > 0)/dx_j = φ(xb/σ) b_j / σ"""
    z = XT @ b[:5] / b[5]
    return stats.norm.pdf(z)[:, None] * b[:4] / b[5]


def tobit_e(b):
    """dE(y | y > 0)/dx_j = b_j (1 − λ(z)(z + λ(z))), λ = φ/Φ"""
    z = XT @ b[:5] / b[5]
    lam = np.exp(stats.norm.logpdf(z) - stats.norm.logcdf(z))
    return (1 - lam * (z + lam))[:, None] * b[:4]


b_tb = np.r_[tb.params[TX + [cons(tb.params)]].to_numpy(), tb.model_info["sigma"]]
# The log likelihood at the estimates: model_info reports another number
print("log likelihood: by hand", ll_tobit(b_tb).sum(), "| model_info", tb.model_info["log_likelihood"])
# Stata: margins, dydx(*) predict(pr(0,.)) vce(unconditional)
m, se = unconditional(b_tb, ll_tobit, tobit_pr)
idx = ["m1", "m2", "m3", "m4"]
ex10_35 = Fit(pd.Series(m, index=idx), pd.Series(se, index=idx))
# Stata: margins, dydx(*) predict(e(0,.)) vce(unconditional)
m, se = unconditional(b_tb, ll_tobit, tobit_e)
ex10_36 = Fit(pd.Series(m, index=idx), pd.Series(se, index=idx))
ex10_35_delta = mrows(sp.margins(tb, ww, predict="pr(0,.)"), TX)
ex10_36_delta = mrows(sp.margins(tb, ww, predict="e(0,.)"), TX)
print(pd.DataFrame({"Pr(y>0)": ex10_35.params, "E(y|y>0)": ex10_36.params}, index=idx).set_axis(TX))

# %% [markdown]
# ## Heckman selection models

# %%
HX, HZ = ["education", "age", "children"], ["age", "married", "children", "education"]
# Stata: heckman lw education age children, select(age married children education)
hk = sp.heckman(ww, y="lw", x=HX, select="work", z=HZ, method="mle")
t = hk.detail.set_index("variable")
ex10_37 = Fit(t.loc[HX + ["const"], "coefficient"], t.loc[HX + ["const"], "se"], 2000)
sel = [f"select:{v}" for v in HZ + ["const"]]
ex10_37_select = Fit(t.loc[sel, "coefficient"].rename(lambda s: s[7:]),
                     t.loc[sel, "se"].rename(lambda s: s[7:]), 2000)
ex10_37_aux = scalars(rho_sel=hk.model_info["rho"], sigma_sel=hk.model_info["sigma"],
                      lambda_sel=hk.model_info["lambda_coef"], ll=hk.model_info["log_likelihood"])
print(hk.detail)

# %%
# Stata: heckman ..., twostep
h2 = sp.heckman(ww, y="lw", x=HX, select="work", z=HZ, method="twostep")
t = h2.detail.set_index("variable")
ex10_38 = Fit(t.loc[HX + ["const"], "coefficient"], t.loc[HX + ["const"], "se"], 2000)
# The first step is the probit of work on the selection variables
ex10_38_select = sp.probit("work ~ " + " + ".join(HZ), data=ww)
ex10_38_aux = scalars(rho_sel=h2.model_info["rho"], sigma_sel=h2.model_info["sigma"],
                      lambda_sel=h2.model_info["lambda_coef"])
print(h2.detail)

# %%
hm = read("hmda")
hm.loc[hm["deny"] == 1, "fanfred"] = np.nan
hm = hm.rename(columns={"s6": "loanamt", "vr": "vacancy", "mi": "med_income", "s50": "appr_value",
                        "s17": "appl_income", "s46": "debt_inc_r"})
hm["appl_income"] = f32(hm["appl_income"] / 1000)
HV = ["approve", "fanfred", "loanamt", "vacancy", "med_income", "appr_value", "black", "appl_income",
      "debt_inc_r"]
ex10_39 = summ(hm, HV)
# Stata: heckprobit fanfred loanamt vacancy med_income appr_value, select(approve = black appl_income debt_inc_r)
PX, PZ = ["loanamt", "vacancy", "med_income", "appr_value"], ["black", "appl_income", "debt_inc_r"]
hp = sp.heckprobit(hm, y="fanfred", x=PX, select="approve", z=PZ)
t = hp.detail.set_index("variable")
ex10_40 = Fit(t.loc[PX + ["const"], "coefficient"], t.loc[PX + ["const"], "se"], 2380)
sel = [f"select:{v}" for v in PZ + ["const"]]
ex10_40_select = Fit(t.loc[sel, "coefficient"].rename(lambda s: s[7:]),
                     t.loc[sel, "se"].rename(lambda s: s[7:]), 2380)
ex10_40_aux = scalars(rho_sel=hp.model_info["rho"], ll=hp.model_info["log_likelihood"])
print(hp.detail)

# %% [markdown]
# ## The election data: `election2024.do`
#
# `election2024.dta` was made from the Cook Political Report spreadsheet
# `cpr2024.xlsx` (`import excel ..., firstrow`, then `keep`). `pd.read_excel`
# needs `openpyxl`; without it the same columns are taken from
# `election2024.dta`.

# %%
try:
    cpr = pd.read_excel(fetch("cpr2024.xlsx"))
except ImportError:
    cpr = read("election2024")
cpr = cpr[["State", "Harris", "Trump", "Other", "Total", "Margin_Change", "Turnout_Change", "EV"]].copy()
cpr["d_share"] = cpr["Harris"] / (cpr["Total"] - cpr["Other"])
ex10_41 = summ(cpr, ["Harris", "Total", "EV", "d_share"])
fig, ax = plt.subplots(figsize=(9, 3.5))
ax.scatter(range(len(cpr)), cpr["d_share"], s=8)
for i, (s, v) in enumerate(zip(cpr["State"], cpr["d_share"])):
    ax.annotate(s, (i, v), fontsize=5, ha="center", va="top", xytext=(0, -3), textcoords="offset points")
ax.axhline(0.5, color="grey", lw=0.8); ax.set_xticks([]); ax.set_ylabel("Democratic vote share, 2024")
plt.show()

# %%
PARITY_NOTES = {
    "ex10_28_alpha": "lnalpha differs by 3e-5: the two programs stop the diverging inflation coefficient at different points (-15.5 vs -63), which moves the other estimates slightly",
    "ex10_34_ll": "StatsPAI bug: sp.tobit's model_info['log_likelihood'] is -30282.9; the tobit log likelihood at its own (correct) estimates is -3349.97, Stata's e(ll)",
    "ex10_28_inflate": "not identified: phylim = 1 predicts er > 0 perfectly, so the inflation coefficient diverges; Stata stops at -15.5, StatsPAI at -63",
}
