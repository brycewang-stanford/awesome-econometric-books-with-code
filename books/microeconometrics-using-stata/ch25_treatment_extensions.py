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
# # Chapter 25 — Endogenous Treatment and Regression Discontinuity
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 25,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch25.do`](stata/ch25.do) runs the authors'
# `mus225treatext.do`; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Left out: `eregress` (multivalued endogenous treatment), the synthetic
# control example (`synth`'s nested predictor-weight optimization differs from
# `sp.synth`'s; see the Mixtape folder for synthetic control), the
# conditional IV quantile effects of `ivqte, aai` (not ported yet;
# `sp.dist_iv(method="aai")` in StatsPAI 1.62.0), `cdeco` (not installed from its author's
# site) and graphs. Random draws (the simulated RD data, the fuzzy
# treatment and the 2,000-row subsample) are shared with Stata through
# `mus_data.py`.
#
# Original code for this chapter:
# [`mus225treatext.do`](original/mus225treatext.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from mus_data import read_data, sim_csv, sample_rows
from musfit import Fit, mg, summ
from musrd import rd, bw

# %% [markdown]
# ## 25.3 — An endogenous binary treatment
#
# ```stata
# etregress ldrugexp $x2list, treat(hi_empunion = $x2list ssiratio) vce(robust)
# margins, predict(cte)
# ```

# %%
rx = read_data("mus207mepspresdrugs").dropna(subset=["linc"])
x2 = ["totchr", "age", "female", "blhisp", "linc"]
et = sp.etregress(rx, "ldrugexp", x2, "hi_empunion", x2 + ["ssiratio"], robust="robust")
print(et.summary())
names = x2 + ["hi_empunion", "Intercept"]
sec25_3_etreg = Fit(pd.Series(et.params[names].to_numpy(), index=names),
                    pd.Series(et.std_errors[names].to_numpy(), index=names), nobs=len(rx))
sec25_3_etreg_rho = float(et.model_info["rho"])
# margins, predict(cte): the conditional treatment effect is the treatment
# coefficient here (no interactions)
sec25_3_cte = mg(pd.DataFrame({"margin": [et.params["hi_empunion"]], "se": [et.std_errors["hi_empunion"]]}))

# %% [markdown]
# ## 25.4 — Endogenous treatment in a count model

# %%
meps = read_data("mus210mepsdocvisyoung")
rows = pd.read_csv(sample_rows("ch25_sample", len(meps), 2000, 10115))
s = meps.iloc[rows.row.to_numpy() - 1]
s = s[s.docvis < 50].reset_index(drop=True)
sec25_4_summ = summ(s, ["docvis", "private", "chronic", "female", "age", "income"])
sec25_4_ols = sp.regress("docvis ~ private", data=s, robust="hc1")
po = sp.poisson("docvis ~ C(private) + C(chronic) + C(female) + age", data=s, robust="robust")
sec25_4_poisson_me = mg(sp.margins(po, s, variables=["private"]))
ep = sp.etpoisson(s, "docvis", x=["chronic", "female", "age"], treat="private",
                  z=["chronic", "female", "age", "income"], vce="robust")
print(ep.summary())
idx = list(ep.params.index)
out = ["chronic", "female", "age", "private", "_cons"]
tr = ["chronic", "female", "age", "income", "_cons"]
src_o = [t for v in out for t in idx if t in (f"docvis:{v}", v) or (v == "private" and t == "docvis:private")][:5]
src_t = [t for v in tr for t in idx if t == f"private:{v}"]
anc = [t for t in idx if "athrho" in t] + [t for t in idx if "lnsigma" in t]
lab = [f"docvis_{v}" for v in out] + [f"private_{v}" for v in tr] + ["/athrho", "/lnsigma"]
sel = src_o + src_t + anc
sec25_4_etpois = Fit(pd.Series(ep.params[sel].to_numpy(), index=lab), pd.Series(ep.std_errors[sel].to_numpy(), index=lab),
                     nobs=len(s))

# %% [markdown]
# ## 25.5 — The Oregon experiment: ITT, OLS, first stage, IV

# %%
ohie = read_data("mus224ohiesmallrecode")
waves = [c for c in ohie.columns if c.startswith("dlotdraw")] + [c for c in ohie.columns if c.startswith("dsurvdraw")]
xlist = ["dhhsize2", "dhhsize3"] + waves


def keep(m, v):
    return Fit(pd.Series({v: m.params[v]}), pd.Series({v: m.std_errors[v]}), nobs=int(m.nobs))


for tag, cols in [("x", xlist), ("none", [])]:
    X = "".join(f" + {c}" for c in cols)
    globals()[f"sec25_5_intent_{tag}"] = keep(sp.regress(f"oop ~ lottery{X}", data=ohie, cluster="household_id"),
                                              "lottery")
    globals()[f"sec25_5_ols_{tag}"] = keep(sp.regress(f"oop ~ medicaid{X}", data=ohie, cluster="household_id"),
                                           "medicaid")
    globals()[f"sec25_5_first_{tag}"] = keep(sp.regress(f"medicaid ~ lottery{X}", data=ohie,
                                                        cluster="household_id"), "lottery")
    f_iv = f"oop ~ (medicaid ~ lottery){X}"
    globals()[f"sec25_5_iv_{tag}"] = keep(sp.iv(f_iv, data=ohie, cluster="household_id", small=False), "medicaid")
print(sec25_5_iv_x.params, sec25_5_iv_x.std_errors)

# %% [markdown]
# ## 25.6 — A sharp RD design with simulated data

# %%
d = pd.read_csv(sim_csv("ch25_rd", 500, {"v": "normal", "e": "normal"}, 10113))
d["x"] = 0.25 * (np.arange(1, 501) - 250) + 5 * d.v
d["xsq"] = d.x ** 2
d["D"] = (d.x > 0).astype(float)
d["y"] = -10 + 80 * d.D + 2 * d.x - 0.025 * d.xsq + 60 * d.e
sec25_6_summ = summ(d, ["y", "x", "D"])
d["Dx"], d["Dxsq"] = d.D * d.x, d.D * d.xsq
sec25_6_global = sp.regress("y ~ D + x + xsq + Dx + Dxsq", data=d, robust="hc1")
x_plus, x_minus = d.x[d.D == 1].min(), d.x[d.D == 0].max()
plus = sp.lpoly(d[d.D == 1], y="y", x="x", degree=1, kernel="triangular", bandwidth=20, grid=np.array([x_plus]))
minus = sp.lpoly(d[d.D == 0], y="y", x="x", degree=1, kernel="triangular", bandwidth=20, grid=np.array([x_minus]))
sec25_6_ll_ate = float(np.ravel(plus.fitted)[0] - np.ravel(minus.fitted)[0])
print(f"local linear RD estimate: {sec25_6_ll_ate:.3f}")

# %% [markdown]
# ## 25.7 — Incumbency advantage in U.S. Senate elections
#
# ```stata
# regress vote i.d##c.margin##c.margin##c.margin##c.margin, vce(robust)
# rdrobust vote margin, c(0) all
# rdbwselect vote margin, c(0) all
# rdrobust vote margin, c(0) fuzzy(dtreat) all
# ```

# %%
sen = read_data("mus225rdsenate")
sec25_7_summ = summ(sen, ["vote", "margin"])
sen["d"] = (sen.margin > 0).astype(float)
for k in range(1, 5):
    sen[f"m{k}"] = sen.margin.astype(float) ** k
    sen[f"dm{k}"] = sen.d * sen[f"m{k}"]
fq = "vote ~ d + " + " + ".join(f"m{k}" for k in range(1, 5)) + " + " + " + ".join(f"dm{k}" for k in range(1, 5))
sec25_7_quartic = keep(sp.regress(fq, data=sen, robust="hc1"), "d")
sec25_7_quartic_cl = keep(sp.regress(fq, data=sen, cluster="state"), "d")
default = sp.rdrobust(sen, y="vote", x="margin", c=0)
print(default.summary())
sec25_7_default = rd(default)
for tag, kw in [("p1tri", dict(h=10, rho=0.5, p=1)), ("p1hc0", dict(h=10, rho=0.5, p=1, vce="hc0")),
                ("p1unif", dict(h=10, rho=0.5, p=1, kernel="uniform")), ("p2tri", dict(h=10, rho=0.5, p=2)),
                ("wide", dict(h=15, rho=0.5, p=2)), ("narrow", dict(h=5, rho=0.5, p=2))]:
    globals()[f"sec25_7_{tag}"] = rd(sp.rdrobust(sen, y="vote", x="margin", c=0, **kw))
sel = ["mserd", "msetwo", "msesum", "cerrd", "certwo", "cersum"]
tab = sp.rdbwselect(sen, y="vote", x="margin", c=0, all=True)
n_bw = int(sen[["vote", "margin"]].dropna().shape[0])
sec25_7_bw = bw(tab, sel, n_bw)
u = pd.read_csv(sim_csv("ch25_fuzzy", 1390, {"u1": "uniform", "u2": "uniform"}, 10114))
sen["dtreat"] = (sen.margin > 0).astype(float)
sen.loc[(u.u1.to_numpy() < 0.1) & (sen.margin < 0).to_numpy(), "dtreat"] = 1.0
sen.loc[(u.u2.to_numpy() < 0.4) & (sen.margin > 0).to_numpy(), "dtreat"] = 0.0
sec25_7_fuzzy = rd(sp.rdrobust(sen, y="vote", x="margin", c=0, fuzzy="dtreat"))

# %% [markdown]
# ## 25.12 — Unconditional quantile treatment effects
#
# ```stata
# ivqte ltotexp (suppins), dummy(white female) continuous(totchr age) ///
#    quantile(0.25(0.25)0.75) variance trim(0.1)
# ```
# Firpo's (2007) estimator with a logit propensity score. `parity="stata"`
# follows `ivqte`: observations whose score lies outside [0.1, 0.9] are
# dropped, and `se="ivqte"` computes its plug-in variance. That formula adds
# the term for the estimated propensity score. In Firpo's (2007) formula the
# term lowers the variance, so the default standard errors of `sp.qte`
# (`se="analytic"`) are smaller: 0.0655, 0.0567 and 0.0662.

# %%
meps = read_data("mus203mepsmedexp").dropna(subset=["ltotexp"])
uq = sp.qte(meps, y="ltotexp", treatment="suppins", quantiles=[0.25, 0.5, 0.75], method="firpo_qte",
            controls=["totchr", "age", "white", "female"], trim=0.1, parity="stata", se="ivqte")
print(uq.detail)
qn = ["Quantile_1", "Quantile_2", "Quantile_3"]
sec25_12_uqte = Fit(pd.Series(uq.detail.qte.to_numpy(), index=qn), pd.Series(uq.detail.se.to_numpy(), index=qn),
                    nobs=len(meps))

# %%
PARITY_NOTES = {
    "sec25_12_uqte": 'with `parity="stata", se="ivqte"`, the plug-in variance of ivqte. The default standard errors of '
        "`sp.qte` are 0.0655, 0.0567, 0.0662 against ivqte's 0.0748, 0.0644, 0.0731: estimating the propensity "
        "score lowers the variance in Firpo's (2007) formula, and ivqte adds that term instead",
}
