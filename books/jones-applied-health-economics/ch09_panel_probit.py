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
# # Chapter 9 — Health and lifestyles over time: static and dynamic panel probits
#
# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* (2nd ed., 2012),
# Chapter 9, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Eight waves (1991–1998) of the British Household Panel Survey: whether a
# health problem limits daily activities (`hllt`), on marital status,
# education, household composition, age, ethnicity, income and social class.
# The chapter compares pooled probits with cluster-robust standard errors,
# Mundlak's correlated random effects (the individual mean of log income),
# random-effects probits and the conditional (fixed-effects) logit, then adds
# state dependence — last wave's health problem — and Wooldridge's treatment
# of the initial conditions (the first wave's health problem). Every model is
# fitted on the unbalanced panel and on the balanced panel of people seen in
# all eight waves. The Stata reference run is [`stata/ch09.do`](stata/ch09.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `probit y $xvars, robust cluster(pid)` | `sp.probit(f, d, cluster="pid")` |
# | `probit y i.male … c.age#c.age …` + `margins, dydx(*)` | `sp.probit("y ~ C(male) + … + I(age**2)", …)` + `sp.margins` |
# | `clogit y $xvars, group(pid)` | `sp.clogit(f, d, group="pid")` |
# | `xtprobit y $xvars, intp(24)` | `sp.panel_probit(d, y="y", x=xs, id="pid", time="wavenum", n_quadrature=24)` |
# | `xtprobit y $xvars_f` + `margins, dydx(*) predict(pu0)` | `sp.panel_probit(d, formula=…, …)` + `sp.margins` (on the `pu0` scale) |
#
# `xtprobit` reports `/lnsig2u`, the log variance of the random effect; it is compared
# with `model_info["lnsig2u"]`, together with the log likelihood. The factor-variable
# random-effects models are compared under Stata's names (`1.male`, `c.age#c.age`). The
# book's `dprobit` calls (obsolete since Stata 11) are replaced by `margins, dydx(*)` on
# the same models.
#
# Original code for this chapter: [`AHE_2ed_Ch_9.do`](original/AHE_2ed_Ch_9.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ahefit import Fit, only, scalars, summ
from ahe_panel import XV, XVARD, XVARW, ape, factor_formula, panel


XVARM = XV + ["mlninc"]
PARITY_NOTES = {
    "sec9_2_clogit": "armed is not identified: in the people whose limitation changes, armed = 1 only with "
                     "y = 0, so its coefficient runs off to minus infinity and each program stops somewhere "
                     "(-18.27, SE 8574 in Stata; -27.17, SE 7.4e5 here, without a warning). Every other "
                     "coefficient agrees to 1.2e-3 (age2) or better, the SEs to 2e-6",
    "sec9_2_clogit_bal": "the same non-identified armed coefficient on the balanced panel (-18.25 in Stata, "
                         "-24.17 here); the other coefficients agree to 3e-4, the SEs to 2e-6",
}
RE12 = ("12-point quadrature: xtprobit and sp.panel_probit (both mean-variance adaptive) approximate the "
        "integral differently at 12 nodes (log likelihood -17660.529 in Stata, -17660.553 here); with 24 "
        "nodes the static models below agree to 1e-4")
DYN = ("StatsPAI problem: sp.panel_probit does not fit the dynamic random-effects probit (lagged hprobt_1): "
       "Newton stops after 200 iterations with a warning, far from the maximum (unbalanced panel: log "
       "likelihood -14531.57 against Stata's -14391.14, hprobt_1 1.32 against 1.067, lnsig2u -1.28 against "
       "-0.042), and the SE of hprobt_1 is NaN. The static random-effects probits on the same panel agree")
PARITY_NOTES.update({
    "sec9_2_re12": RE12 + "; the largest difference is hhsize, near zero (-0.0020333 vs -0.0020348)",
    "sec9_2_re12_aux": RE12,
    "sec9_2_re12_ape": RE12,
    "sec9_3_re_dyn": DYN,
    "sec9_3_re_dyn_aux": DYN,
    "sec9_3_re_dyn_bal": "the same sp.panel_probit failure on the balanced panel (Stata: hprobt_1 0.9322, log "
                         "likelihood -11014.40)",
    "sec9_3_re_dyn_bal_aux": "see sec9_3_re_dyn_bal",
    "sec9_3_re_wool": "the same sp.panel_probit failure with Wooldridge's initial conditions (Stata: hprobt_1 "
                      "0.6974, hprobt1 1.8043, log likelihood -13548.21)",
    "sec9_3_re_wool_aux": "see sec9_3_re_wool",
    "sec9_3_re_wool_ape": "not computed: sp.margins refuses the fit of sec9_3_re_wool, whose covariance is not "
                          "finite",
    "sec9_3_re_wool_bal": "the same sp.panel_probit failure on the balanced panel (Stata: hprobt_1 0.7149, "
                          "log likelihood -10413.85)",
    "sec9_3_re_wool_bal_aux": "see sec9_3_re_wool_bal",
})

d = panel(XV)
bal = d[d["allwavesm"] == 1]
# In the balanced panel `armed != 0 predicts failure perfectly`: Stata drops armed and its 20
# observations, and so do we.
balp = bal[bal["armed"] != 1]
no_armed = lambda xs: [v for v in xs if v != "armed"]
probit = lambda xs, data: sp.probit("y ~ " + " + ".join(xs), data, cluster="pid")


def stata_names(index):
    """StatsPAI's formula labels under Stata's factor-variable names."""
    def one(t):
        if t.startswith("C(") and (t.endswith("[T.1]") or t.endswith("[T.1.0]")):
            return "1." + t[2:t.index(")")]
        t2 = t.replace(" ", "")
        return {"I(age**2)": "c.age#c.age", "I(age**3)": "c.age#c.age#c.age"}.get(t2, t)
    return [one(t) for t in index]


def re_probit(data, xs=None, formula=None, q=24, intmethod="mvaghermite"):
    """``xtprobit, re intp(q)``: the coefficients, and the log likelihood and ``/lnsig2u``."""
    if formula is None:
        r = sp.panel_probit(data, y="y", x=xs, id="pid", time="wavenum", n_quadrature=q,
                            intmethod=intmethod)
    else:
        r = sp.panel_probit(data, formula=formula, id="pid", time="wavenum", n_quadrature=q,
                            intmethod=intmethod)
    mi = r.model_info
    aux = scalars(ll=mi["log_likelihood"], lnsig2u=mi["lnsig2u"], lnsig2u_se=mi["se_lnsig2u"])
    b, se = pd.Series(r.params, dtype=float), pd.Series(r.std_errors, dtype=float)
    b.index = se.index = stata_names(b.index)
    return r, Fit(b, se, int(r.nobs)), aux

# %% [markdown]
# ## Section 9.2 — The data

# %%
sec9_1_summ = summ(d, ["y"] + XV)
sec9_1_summ_bal = summ(bal, ["y"] + XV)
sec9_1_counts = scalars(insampm=d["insampm"].sum(), allwavesm=d["allwavesm"].sum(),
                        nextwavem=d["nextwavem"].notna().sum())
print(sec9_1_counts.params)

# %% [markdown]
# ## Section 9.3 — Static models
# Pooled probit with cluster-robust standard errors, and its average partial effects
# (`margins, dydx(*)` after the factor-variable version of the model).

# %%
sec9_2_pooled = probit(XV, d)
sec9_2_pooled_ape = ape(sp.probit(factor_formula("y", XV), d, cluster="pid"), d)
sec9_2_pooled_bal = probit(no_armed(XV), balp)
sec9_2_pooled_bal_ape = ape(sp.probit(factor_formula("y", no_armed(XV)), bal, cluster="pid"), bal)
sec9_2_pooled

# %% [markdown]
# Mundlak's specification adds the individual mean of log income.

# %%
sec9_2_mundlak = probit(XVARM, d)
sec9_2_mundlak_ape = ape(sp.probit(factor_formula("y", XVARM), d, cluster="pid"), d)
sec9_2_mundlak_bal = probit(no_armed(XVARM), balp)
sec9_2_mundlak.params[["lninc", "mlninc"]]

# %% [markdown]
# Random-effects probits: the book's `xtprobit y $xvars_f` (12 quadrature points, Stata's
# default) with the average partial effects at u = 0 (`margins, dydx(*) predict(pu0)`), then
# 24 points on the balanced panel (also with non-adaptive quadrature, `intmethod(ghermite)`,
# the book's `quadchk` comparison) and Mundlak's specification.

# %%
r, sec9_2_re12, sec9_2_re12_aux = re_probit(d, formula=factor_formula("y", XV), q=12)
sec9_2_re12_ape = ape(r, d)
r, sec9_2_re_bal, sec9_2_re_bal_aux = re_probit(balp, no_armed(XV))
r, sec9_2_re_bal_gh, sec9_2_re_bal_gh_aux = re_probit(balp, no_armed(XV), intmethod="ghermite")
r, sec9_2_re_mundlak, sec9_2_re_mundlak_aux = re_probit(d, XVARM)
r, sec9_2_re_mundlak_bal, sec9_2_re_mundlak_bal_aux = re_probit(balp, no_armed(XVARM))
print(pd.DataFrame({k: globals()[f"sec9_2_{k}_aux"].params
                    for k in ("re12", "re_bal", "re_bal_gh", "re_mundlak", "re_mundlak_bal")}).round(4))

# %% [markdown]
# The conditional logit uses only the people whose health limitation changes over the panel;
# time-invariant regressors drop out.

# %%

s = d[d["insampm"] == 1]
# Stata omits the regressors with no within-person variance (male, deghdeg, hndalev, ocse, nonwhite)
within = lambda data: [v for v in XV if (data.groupby("pid")[v].nunique() > 1).any()]
sec9_2_clogit = sp.clogit("y ~ " + " + ".join(within(s)), s, group="pid")
sec9_2_clogit_bal = sp.clogit("y ~ " + " + ".join(within(bal)), bal, group="pid")
sec9_2_clogit

# %% [markdown]
# ## Section 9.4 — Dynamic models
# State dependence: last wave's health problem (`hprobt_1`), first in the pooled probit, then
# with Wooldridge's initial-conditions terms: the first wave's health problem (`hprobt1`) and
# the individual mean of log income.

# %%
sec9_3_dyn = probit(XVARD, d)
sec9_3_dyn_ape = ape(sp.probit(factor_formula("y", XVARD), d, cluster="pid"), d)
sec9_3_dyn_bal = probit(no_armed(XVARD), balp)
sec9_3_wool = probit(XVARW, d)
sec9_3_wool_ape = ape(sp.probit(factor_formula("y", XVARW), d, cluster="pid"), d)
sec9_3_wool_bal = probit(no_armed(XVARW), balp)
pd.DataFrame({"pooled": sec9_3_dyn.params, "Wooldridge": sec9_3_wool.params}).loc[["hprobt_1", "hprobt1"]]

# %% [markdown]
# The dynamic random-effects probits (24 points), and Wooldridge's with its average partial
# effects at u = 0.

# %%
r, sec9_3_re_dyn, sec9_3_re_dyn_aux = re_probit(d, XVARD)
r, sec9_3_re_dyn_bal, sec9_3_re_dyn_bal_aux = re_probit(balp, no_armed(XVARD))
r, sec9_3_re_wool, sec9_3_re_wool_aux = re_probit(d, formula=factor_formula("y", XVARW))
if np.isfinite(sec9_3_re_wool.std_errors).all():
    sec9_3_re_wool_ape = ape(r, d)
else:
    # sp.panel_probit did not converge here (see the note): sp.margins refuses a fit without a
    # finite covariance, so the partial effects are reported as missing
    terms = [t for t in sec9_3_re_wool.params.index if t != "_cons" and not t.startswith("c.age#")]
    sec9_3_re_wool_ape = Fit(pd.Series(np.nan, index=terms), pd.Series(np.nan, index=terms))
r, sec9_3_re_wool_bal, sec9_3_re_wool_bal_aux = re_probit(balp, no_armed(XVARW))
pd.Series({"RE": sec9_3_re_dyn.params["hprobt_1"], "RE Wooldridge": sec9_3_re_wool.params["1.hprobt_1"]})
