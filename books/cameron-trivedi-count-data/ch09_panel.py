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
# # Chapter 9 — Longitudinal data: patents and R&D
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 9, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch09.do`](stata/ch09.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Data: patents of
# 346 US firms, 1975–1979 (Hall, Griliches and Hausman 1986), with current
# and five lagged log R&D expenditures.
#
# | Stata | StatsPAI |
# |---|---|
# | `poisson y x, vce(cluster id)`; `lincom` | `sp.poisson(f, data, cluster="id")`; `sp.lincom(m, "a + b")` |
# | `xtgee y x, family(poisson) corr(exch \| ar1)` | `sp.gee(f, data, id="id", family="poisson", corstr=...)` |
# | `xtsum y x` | `sp.xtsum(data, vars, id="id")` |
# | `xtpoisson y x, fe` | `sp.poisson(f + " + C(id)")` on firms with some patents |
# | `xtpoisson y x, fe vce(robust)` | `sp.fepois("y ~ x \| id", data, vcov={"CRV1": "id"})` |
# | `xtnbreg y x, fe` / `re` | `sp.xtnbreg(f, data, entity="id", model="fe" / "re")` |
# | `xtpoisson y x, re normal` | `sp.mepoisson(data, y, x, "id", nAGQ=12)` |
# | `gmm gmm_poipre, ... instruments(...)` (Chamberlain) | `sp.gmm(moments, theta0, vcov="cluster", cluster=id)` |
#
# How the book's numbers compare: the over-identified Chamberlain GMM is
# run with a tight Stata convergence tolerance (`conv_ptol(1e-10)
# conv_vtol(1e-12)`); at the default tolerance of the authors' run Stata
# stops about 1e-4 (relative) short of the minimum.
#
# Not covered: the Poisson–gamma random-effects model (`xtpoisson, re`,
# also in the correlated random-effects and dynamic columns of Tables 9.3,
# 9.5 and 9.6; StatsPAI has the normal random effect only), the negative
# binomial GEE with a fixed α (`xtgee, family(nbinomial .78)`; `sp.gee`
# holds the negative binomial α at one), the bootstrap and jackknife
# standard errors (different random draws), and `xtdescribe`.
#
# Original code for this chapter: [`racd09.do`](original/racd09.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from racd_data import read
from racdfit import Fit, lc, nbfull, relabel, vec

d = read("racd09data").astype(float).sort_values(["id", "YEAR"]).reset_index(drop=True)
X = ["LOGR", "LOGR1", "LOGR2", "LOGR3", "LOGR4", "LOGR5", "LOGK", "SCISECT", "dyear2", "dyear3", "dyear4", "dyear5"]
XTV = ["LOGR", "LOGR1", "LOGR2", "LOGR3", "LOGR4", "LOGR5", "dyear2", "dyear3", "dyear4", "dyear5"]
f = "PAT ~ " + " + ".join(X)
SUM = "LOGR + LOGR1 + LOGR2 + LOGR3 + LOGR4 + LOGR5"

# %% [markdown]
# ## 9.3 The panel (Table 9.1)
#
# ```stata
# xtsum PAT LOGR LOGR5 dyear2 dyear5 LOGK SCISECT
# ```
# Overall, between-firm and within-firm standard deviations, minima and
# maxima (the within values are deviations from the firm mean plus the
# grand mean, as in Stata).

# %%
XS = ["PAT", "LOGR", "LOGR5", "dyear2", "dyear5", "LOGK", "SCISECT"]
xs = sp.xtsum(d, XS, id="id")
sec9_3_xtsum = vec({f"{s}_{v}": xs.loc[(v, comp), col]
                    for v in XS
                    for s, comp, col in (("mean", "overall", "mean"), ("sd", "overall", "sd"),
                                         ("min", "overall", "min"), ("max", "overall", "max"),
                                         ("sd_b", "between", "sd"), ("min_b", "between", "min"),
                                         ("max_b", "between", "max"), ("sd_w", "within", "sd"),
                                         ("min_w", "within", "min"), ("max_w", "within", "max"))})
print(xs.round(3))

# %% [markdown]
# ## 9.4 Pooled Poisson and NB2 (Table 9.2, first column)
#
# ```stata
# poisson PAT $XLIST [, vce(robust) | vce(cluster id)]
# lincom LOGR + LOGR1 + LOGR2 + LOGR3 + LOGR4 + LOGR5
# nbreg PAT $XLIST [, vce(robust) | vce(cluster id)]
# ```

# %%
sec9_4_pcs = sp.poisson(f, data=d)
sec9_4_pcs_rob = sp.poisson(f, data=d, robust="robust")
sec9_4_pcs_clu = sp.poisson(f, data=d, cluster="id")
sec9_4_pcs_clu_sum = lc(sp.lincom(sec9_4_pcs_clu, SUM))
nb = sp.nbreg(f, data=d)
sec9_4_nbcs = nbfull(nb, "PAT", X + ["_cons"])
sec9_4_nbcs_rob = nbfull(sp.nbreg(f, data=d, robust="robust"), "PAT", X + ["_cons"])
nbc = sp.nbreg(f, data=d, cluster="id")
sec9_4_nbcs_clu = nbfull(nbc, "PAT", X + ["_cons"])
sec9_4_nbcs_clu_sum = lc(sp.lincom(nbc, SUM))
sec9_4_nb_alpha = nb.model_info["dispersion"]
print(sec9_4_pcs_clu.summary())

# %% [markdown]
# ## 9.4 Population-averaged Poisson (GEE)
#
# ```stata
# xtgee PAT $XLIST, family(poisson) corr(exch)
# xtgee PAT $XLIST, family(poisson) corr(exch) vce(robust)
# xtgee PAT $XLIST, family(poisson) corr(ar1) vce(robust)
# ```
# Stata's model-based variance holds the Poisson scale at one and divides
# the correlation moments by N (`dof_correction=False`).

# %%
gx = dict(id="id", time="YEAR", family="poisson", dof_correction=False, tol=1e-12, maxiter=1000)
sec9_4_gee_exch = sp.gee(f, d, corstr="exchangeable", vce="model", scale=1, **gx)
ge = sp.gee(f, d, corstr="exchangeable", **gx)
sec9_4_gee_exch_rob = ge
sec9_4_gee_exch_rob_sum = lc(sp.lincom(ge, SUM))
sec9_4_gee_ar1_rob = sp.gee(f, d, corstr="ar1", **gx)

# %% [markdown]
# ## 9.4 Fixed effects: Poisson and NB (Table 9.2, third and fourth columns)
#
# ```stata
# xtpoisson PAT $XLIST, fe
# xtnbreg PAT $XLIST, fe
# lincom LOGR + LOGR1 + LOGR2 + LOGR3 + LOGR4 + LOGR5
# ```
# The conditional Poisson likelihood gives the estimates and standard
# errors of the Poisson with a dummy per firm. Firms with no patent in the
# five years (22 of 346) carry no information and are dropped, as Stata
# does. LOGK and SCISECT do not vary within a firm.

# %%
tot = d.groupby("id")["PAT"].transform("sum")
dfe = d[tot > 0]
pfe = sp.poisson("PAT ~ " + " + ".join(XTV) + " + C(id)", data=dfe)
sec9_4_pfe = relabel(pfe, XTV, XTV)
sec9_4_pfe.nobs = int(pfe.nobs)
sec9_4_pfe_sum = lc(sp.lincom(pfe, SUM))

# %% [markdown]
# `xtpoisson, fe vce(robust)` clusters the sandwich on the firm. The Poisson
# with firm dummies and a firm-clustered variance (`sp.fepois`, which
# absorbs the dummies) is the same estimator of β; its variance applies its
# own small-sample factor.
#
# ```stata
# xtpoisson PAT $XLIST, fe vce(robust)
# ```

# %%
sec9_4_pfe_rob = sp.fepois("PAT ~ " + " + ".join(XTV) + " | id", dfe, vcov={"CRV1": "id"})
nfe = sp.xtnbreg(f, data=d, entity="id", time="YEAR", model="fe")
sec9_4_nbfe = nfe
sec9_4_nbfe_sum = lc(sp.lincom(nfe, SUM))
print(nfe.summary())

# %% [markdown]
# ## 9.5 Random effects: Poisson-normal and NB (Table 9.3)
#
# ```stata
# xtpoisson PAT $XLIST, re normal
# xtnbreg PAT $XLIST, re
# ```

# %%
pre = sp.mepoisson(d, "PAT", X, "id", nAGQ=12)
print(pre.summary())
sec9_5_pren = relabel(pre, X + ["_cons"], X + ["_cons"])
sec9_5_pren_ll = pre.log_likelihood
nre = sp.xtnbreg(f, data=d, entity="id", time="YEAR", model="re")
sec9_5_nbre = relabel(nre, X + ["_cons"], X + ["_cons"])
sec9_5_nbre_lnr = float(nre.params["/ln_r"])
sec9_5_nbre_lns = float(nre.params["/ln_s"])
sec9_5_nbre_sum = lc(sp.lincom(nre, SUM))

# %% [markdown]
# ## 9.8 Dynamic models: pooled and population-averaged (Tables 9.5–9.6)
#
# ```stata
# poisson PAT $XLISTD, vce(cluster id)
# xtpoisson PAT $XLISTD, pa vce(robust)
# poisson PAT $XLISTD2, vce(cluster id)        // with the initial condition and firm means
# xtpoisson PAT $XLISTD2, pa vce(robust)
# ```

# %%
XD = ["PAT1", "LOGR", "LOGR1", "LOGR2", "LOGK", "SCISECT", "dyear2", "dyear3", "dyear4", "dyear5"]
for v in ("LOGR", "LOGR1", "LOGR2"):
    d[f"{v}MEAN"] = d.groupby("id")[v].transform("mean")
d["PAT_INITIAL"] = d.groupby("id")["PAT1"].transform("first")
XD2 = ["PAT1", "LOGR", "LOGR1", "LOGR2", "LOGK", "SCISECT", "PAT_INITIAL", "LOGRMEAN", "LOGR1MEAN", "LOGR2MEAN",
       "dyear2", "dyear3", "dyear4", "dyear5"]
SUMD = "LOGR + LOGR1 + LOGR2"
dp = sp.poisson("PAT ~ " + " + ".join(XD), data=d, cluster="id")
sec9_8_dpcs = dp
sec9_8_dpcs_sum = lc(sp.lincom(dp, SUMD))
dpa = sp.gee("PAT ~ " + " + ".join(XD), d, corstr="exchangeable", **gx)
sec9_8_dppa = dpa
sec9_8_dppa_sum = lc(sp.lincom(dpa, SUMD))
sec9_8_dpcs2 = sp.poisson("PAT ~ " + " + ".join(XD2), data=d, cluster="id")
sec9_8_dppa2 = sp.gee("PAT ~ " + " + ".join(XD2), d, corstr="exchangeable", **gx)

# %% [markdown]
# ## 9.8 Fixed effects by GMM: Chamberlain's quasi-differences (Table 9.6)
#
# The moment `zᵢₜ (yᵢ,ₜ₋₁ − μᵢ,ₜ₋₁ yᵢₜ / μᵢₜ)` with μ = exp(x'β) and no
# constant, x = (PAT1, LOGR, LOGR1, LOGR2, dyear3–dyear5).
#
# ```stata
# gmm gmm_poipre, mylhs(PAT) myrhs($XLISTTV) myidvar(id) nequations(1) ///
#    parameters($XLISTTV) instruments($IVLISTTV, noconstant) onestep vce(cluster id)
# gmm gmm_poipre, ... instruments($IVLISTTV2, noconstant) twostep vce(cluster id)
# estat overid
# ```

# %%
XG = ["PAT1", "LOGR", "LOGR1", "LOGR2", "dyear3", "dyear4", "dyear5"]
IV1 = ["PAT2", "LOGR1", "LOGR2", "LOGR3", "dyear3", "dyear4", "dyear5"]
IV2 = ["PAT2", "PAT3", "PAT4", "LOGR1", "LOGR2", "LOGR3", "dyear3", "dyear4", "dyear5"]
lagged = d.groupby("id").shift(1)
keep = d.YEAR > 1
Xa, Xl = d.loc[keep, XG].to_numpy(), lagged.loc[keep, XG].to_numpy()
ya, yl = d.loc[keep, "PAT"].to_numpy(), lagged.loc[keep, "PAT"].to_numpy()
ids = d.loc[keep, "id"].to_numpy()


def chamberlain(Z):
    def moments(b, data=None):
        u = yl - np.exp(Xl @ b) * ya / np.exp(Xa @ b)
        return Z * u[:, None]
    return moments


b0 = dp.params[XG].to_numpy()
Z1 = d.loc[keep, IV1].to_numpy()
sec9_8_gmm = sp.gmm(chamberlain(Z1), b0, method="onestep", W=np.linalg.inv(Z1.T @ Z1 / len(Z1)),
                    vcov="cluster", cluster=ids, small=False, param_names=XG)
Z2 = d.loc[keep, IV2].to_numpy()
g2 = sp.gmm(chamberlain(Z2), sec9_8_gmm.params.to_numpy(), method="twostep",
            W=np.linalg.inv(Z2.T @ Z2 / len(Z2)), vcov="cluster", cluster=ids, small=False,
            sandwich_weight="estimation", param_names=XG)
sec9_8_gmm_oid = g2
# sp.gmm 1.47 keeps no covariance matrix, so sp.lincom refuses the sum of the
# three R&D coefficients. Refit with the sum as a parameter
# (LOGR = s - LOGR1 - LOGR2): the same estimator, and its SE is lincom's.
R = np.eye(len(XG))
R[1, 1:4] = [1.0, -1.0, -1.0]  # b = R @ theta, theta = (PAT1, s, LOGR1, LOGR2, ...)


def chamberlain_sum(Z):
    m = chamberlain(Z)
    return lambda th, data=None: m(R @ th)


g2s = sp.gmm(chamberlain_sum(Z2), np.linalg.solve(R, sec9_8_gmm.params.to_numpy()), method="twostep",
             W=np.linalg.inv(Z2.T @ Z2 / len(Z2)), vcov="cluster", cluster=ids, small=False,
             sandwich_weight="estimation", param_names=["PAT1", "SUM"] + XG[2:])
sec9_8_gmm_oid_sum = Fit(pd.Series({"est": g2s.params["SUM"]}), pd.Series({"est": g2s.std_errors["SUM"]}))
sec9_8_gmm_oid_j = g2.diagnostics["J_stat"]
print(g2.summary())

# %% [markdown]
# ### Poisson fixed effects as GMM
#
# ```stata
# gmm gmm_poi2, mylhs(PAT) myrhs($XLISTTIMEVARYING) myidvar(id) nequations(1) ///
#  parameters($XLISTTIMEVARYING) instruments($XLISTTIMEVARYING, noconstant) onestep vce(cluster id)
# ```
# The moment `xᵢₜ (yᵢₜ − μᵢₜ ȳᵢ / μ̄ᵢ)`: the first-order conditions of the
# conditional Poisson likelihood.

# %%
Xf = d[XTV].to_numpy()
yf = d.PAT.to_numpy()
gid = d.id.to_numpy()
ybar = d.groupby("id")["PAT"].transform("mean").to_numpy()


def poi_fe(b, data=None):
    m = np.exp(Xf @ b)
    mbar = pd.Series(m).groupby(gid).transform("mean").to_numpy()
    return Xf * (yf - m * ybar / mbar)[:, None]


sec9_8_pfe_gmm = sp.gmm(poi_fe, sec9_4_pfe.params[XTV].to_numpy(), method="onestep", vcov="cluster",
                        cluster=gid, small=False, W=np.linalg.inv(Xf.T @ Xf / len(Xf)), param_names=XTV)

# %%
_GEE = ("Convention: Stata's xtgee, vce(robust) multiplies the cluster sandwich by G/(G-1) "
        "(G = 346 firms), so its standard errors are sqrt(346/345) = 1.0014 times sp.gee's; "
        "sp.gee 1.47 has no switch for the factor (StatsPAI main adds ssc=\"stata\"). "
        "Coefficients agree to 1e-6")
PARITY_NOTES = {
    "sec9_4_pfe_rob": "Convention: sp.fepois's CRV1 variance carries the fixest factor "
                      "G/(G-1) (N-1)/(N-K) = (324/323)(1619/1609) = 1.00933; the standard errors of "
                      "xtpoisson, fe vce(robust) match it without the factor (ratio 1.004655 = "
                      "sqrt(1.00933) on every term). Changing ssc= in sp.fepois 1.47 needs pyfixest. "
                      "Coefficients agree to 1e-10",
    "sec9_4_gee_exch_rob": _GEE,
    "sec9_4_gee_exch_rob_sum": _GEE,
    "sec9_4_gee_ar1_rob": _GEE,
    "sec9_8_dppa": _GEE + " (xtpoisson, pa is xtgee)",
    "sec9_8_dppa_sum": _GEE + " (xtpoisson, pa is xtgee)",
    "sec9_8_dppa2": _GEE + " (xtpoisson, pa is xtgee)",
    "sec9_5_pren": "Quadrature: the 12-point Gauss-Hermite integrals differ slightly (log likelihood "
                   "-5245.01261 in StatsPAI, -5245.01275 in Stata, unchanged by a tighter Stata "
                   "tolerance); the largest coefficient difference is 1.2e-4 relative on LOGR4 "
                   "(0.012666 against 0.0126664)",
}
