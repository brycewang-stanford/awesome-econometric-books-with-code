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
# # Chapter 2 — The error component model
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 2, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch02.do`](stata/ch02.do). The code is in the examples
# of `?TobinQ`, `?ForeignTrade`, `?TurkishBanks`, `?TexasElectr` and
# `?DemocracyIncome25`.
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `plm(model="pooling")` | `sp.panel(method="pooled")` | `regress` |
# | `plm(model="within")` | `sp.panel(method="fe")` | `xtreg, fe` |
# | `plm(model="between")` | `sp.panel(method="be")` | `xtreg, be` |
# | `fixef(within, type = )` | `PanelResults.fixef(type="level")` | `predict, u` + `_b[_cons]` |
# | `plm(model="random")` (Swamy–Arora), `ercomp` | `sp.panel(method="re")`, `model_info` | `xtreg, re` |
# | `random.method = "amemiya"`, `"nerlove"` | `sp.panel(method="re", random_method=)` | quasi-demeaning by hand (`revariant.ado`) |
# | `effect = "twoways"` (random effects) | `sp.panel(method="re", effect="twoways", random_method=)` | quasi-demeaning by hand (`retwoway.ado`) |
#
# Not compared: `summary()` of the regressors (R's quartiles), `pdim`/`index`
# bookkeeping.
#
# Original code for this chapter: [`Ch2.R`](original/Codes/Ch2.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import Fit, scalars

q = read_data("TobinQ")

# %% [markdown]
# ## Example 2-1 — Pooling, within and between: Tobin's Q
#
# 188 firms observed for 35 years; the investment rate `ikn` on Tobin's Q.

# %%
ex2_1_pooling = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="pooled")
ex2_1_within = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="fe")
ex2_1_between = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="be")
print(ex2_1_within.summary())

# %% [markdown]
# The individual effects of the within model: `fixef(Q.within)` (levels),
# `type = "dmean"` (deviations from their mean) and `type = "dfirst"`
# (differences from the first firm), first six firms.

# %%
fx = ex2_1_within.fixef(type="level")["cusip"]
ex2_1_fixef = scalars(**{f"a{j}": fx.iloc[j - 1] for j in range(1, 7)})
ex2_1_fixef_dmean = scalars(**{f"a{j}": fx.iloc[j - 1] - fx.mean() for j in range(1, 7)})
ex2_1_fixef_dfirst = scalars(**{f"a{j}": fx.iloc[j] - fx.iloc[0] for j in range(1, 7)})
print(pd.DataFrame({"level": ex2_1_fixef.params.values, "dmean": ex2_1_fixef_dmean.params.values,
                    "dfirst": ex2_1_fixef_dfirst.params.values}, index=fx.index[:6]))

# %% [markdown]
# `lm(ikn ~ qn + factor(cusip))`, the least-squares dummy-variable model.

# %%
ex2_1_lsdv = sp.regress("ikn ~ qn + C(cusip)", data=q)
print(ex2_1_lsdv.params.head(6))

# %% [markdown]
# ## Example 2-2 — Random effects and the variance components
#
# The Swamy–Arora estimator and `ercomp`: the idiosyncratic and individual
# variances and the GLS weight θ. Then the same model with Amemiya's and
# Nerlove's variance components. (The book's `Q.walhus` is
# `update(Q.swar, random.method = "swar")`, Swamy–Arora again; its numbers are
# those of `Q.swar`.) `sp.panel(random_method="amemiya" | "nerlove")` has
# plm's components; Stata has no such option, so the do-file quasi-demeans
# the data with each method's θ by hand ([`revariant.ado`](stata/revariant.ado)).

# %%
ex2_2_swar = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="re")
mi = ex2_2_swar.model_info
ex2_2_ercomp = scalars(sigma2_e=mi["sigma_e"] ** 2, sigma2_u=mi["sigma_u"] ** 2, theta=mi["theta"])


def re_method(method):
    """plm's one-way random effects with other variance components; the
    constant is named _c, as in the do-file's quasi-demeaned regression."""
    r = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="re", random_method=method)
    mi = r.model_info
    fit = Fit(r.params.rename({"Intercept": "_c"}), r.std_errors.rename({"Intercept": "_c"}), int(r.nobs))
    return fit, scalars(sigma2_e=mi["sigma_e"] ** 2, sigma2_u=mi["sigma_u"] ** 2, theta=mi["theta"])


ex2_2_amemiya, ex2_2_amemiya_comp = re_method("amemiya")
ex2_2_nerlove, ex2_2_nerlove_comp = re_method("nerlove")
print(pd.DataFrame({"swar": ex2_2_ercomp.params, "amemiya": ex2_2_amemiya_comp.params,
                    "nerlove": ex2_2_nerlove_comp.params}))
print(pd.DataFrame({"swar": ex2_2_swar.params.values, "amemiya": ex2_2_amemiya.params.values,
                    "nerlove": ex2_2_nerlove.params.values}, index=["(Intercept)", "qn"]))

# %% [markdown]
# ## Example 2-3 — The random-effects estimator as a weighted average
#
# The slopes and standard errors of the four estimators are those of the
# fits above. The share of the within variation of `qn` in its total
# variation weights the within and between slopes into the OLS slope; with
# the variance ratio φ² the weight gives the GLS slope.

# %%
x = q.qn
xm = q.groupby("cusip").qn.transform("mean")
SxxW = float(((x - xm) ** 2).sum())
SxxB = float(((xm - x.mean()) ** 2).sum())
SxxTot = float(((x - x.mean()) ** 2).sum())
bW, bB = ex2_1_within.params["qn"], ex2_1_between.params["qn"]
pondW = SxxW / SxxTot
T, N = 35, 188
ssr_b = float(np.sum(np.asarray(ex2_1_between.residuals(), float) ** 2))
ssr_w = float(np.sum(np.asarray(ex2_1_within.residuals(), float) ** 2))
smxt2 = ssr_b * T / (N - 2)
sidios2 = ssr_w / (N * (T - 1) - 1)
phi = np.sqrt(sidios2 / smxt2)
pondW2 = SxxW / (SxxW + phi ** 2 * SxxB)
ex2_3_weights = scalars(pondW_ols=pondW, b_ols=pondW * bW + (1 - pondW) * bB,
                        pondW_gls=pondW2, b_gls=pondW2 * bW + (1 - pondW2) * bB)
print(ex2_3_weights.params)

# %% [markdown]
# ## Examples 2-4 to 2-7 — The four estimators on four more data sets
#
# For each data set `ercomp` (Swamy–Arora) and the slope of the within,
# random-effects, pooled and between estimators:
#
# * 2-4: imports on GNP, 31 countries (`ForeignTrade`);
# * 2-5: log cost on log output, Turkish banks (`na.omit`: complete rows only;
#   an unbalanced panel, so θ differs by bank: its smallest and largest value).
#   In an unbalanced panel the Swamy–Arora idea has several versions:
#   StatsPAI's is Stata's default `xtreg, re` (σ²_u = 0.21439); `plm`'s
#   (the book: 0.21555, slope 0.64706) is yet another, close to Stata's
#   `xtreg, re sa` (0.21559);
# * 2-6: log cost on log output, Texas electricity producers;
# * 2-7: democracy on lagged income, every 25 years (`DemocracyIncome25`).

# %%
def four(data, formula, entity, time, slope):
    fits = {m: sp.panel(data, formula, entity=entity, time=time, method=m)
            for m in ("fe", "re", "pooled", "be")}
    return fits, scalars(**{m: f.params[slope] for m, f in fits.items()})


def comps(fit):
    mi = fit.model_info
    th = mi["theta"]
    th = (th, th) if np.isscalar(th) else (th["min"], th["max"])
    return scalars(sigma2_e=mi["sigma_e"] ** 2, sigma2_u=mi["sigma_u"] ** 2,
                   theta_min=th[0], theta_max=th[1])


ft = read_data("ForeignTrade")
ft_fits, ex2_4_slopes = four(ft, "imports ~ gnp", "country", "year", "gnp")
ex2_4_ercomp = comps(ft_fits["re"])

tb = read_data("TurkishBanks").dropna()
tb["lcost"], tb["loutput"] = np.log(tb.cost), np.log(tb.output)
tb_fits, ex2_5_slopes = four(tb, "lcost ~ loutput", "id", "year", "loutput")
ex2_5_ercomp = comps(tb_fits["re"])

te = read_data("TexasElectr")
te["lcost"] = np.log(te.explab + te.expfuel + te.expcap)
te["loutput"] = np.log(te.output)
te_fits, ex2_6_slopes = four(te, "lcost ~ loutput", "id", "year", "loutput")
ex2_6_ercomp = comps(te_fits["re"])

di = read_data("DemocracyIncome25").sort_values(["country", "year"]).reset_index(drop=True)
di["lincome"] = di.groupby("country").income.shift(1)   # plm's lag(): the previous period
di["t"] = di.year.rank(method="dense").astype(int)  # periods "1850-1874", ... in order
di_fits, ex2_7_slopes = four(di, "democracy ~ lincome", "country", "t", "lincome")
ex2_7_ercomp = comps(di_fits["re"])

print(pd.DataFrame({k: v.params for k, v in
                    {"2-4": ex2_4_slopes, "2-5": ex2_5_slopes, "2-6": ex2_6_slopes, "2-7": ex2_7_slopes}.items()}))
print(pd.DataFrame({k: v.params for k, v in
                    {"2-4": ex2_4_ercomp, "2-5": ex2_5_ercomp, "2-6": ex2_6_ercomp, "2-7": ex2_7_ercomp}.items()}))

# %% [markdown]
# ## Example 2-8 — Two-way random effects
#
# The models of Example 2-2 with individual and time effects
# (`effect = "twoways"`): the standard deviations of the idiosyncratic,
# individual and time components, and the three GLS weights θ (individual,
# time, and the overall mean). The book's `walhus` model is Swamy–Arora
# again (see Example 2-2), so three methods remain. Stata has no two-way
# random-effects estimator: the do-file computes plm's variance components
# by hand and runs OLS on the quasi-demeaned data
# ([`retwoway.ado`](stata/retwoway.ado)).

# %%
def re_twoways(method):
    r = sp.panel(q, "ikn ~ qn", entity="cusip", time="year", method="re", effect="twoways",
                 random_method=method)
    mi, th = r.model_info, r.model_info["theta"]
    fit = Fit(r.params.rename({"Intercept": "_c"}), r.std_errors.rename({"Intercept": "_c"}), int(r.nobs))
    return fit, scalars(sigma_idios=mi["sigma_e"], sigma_id=mi["sigma_u"], sigma_time=mi["sigma_lambda"],
                        theta_id=th["id"], theta_time=th["time"], theta_total=th["total"])


ex2_8_swar, ex2_8_swar_comp = re_twoways("swar")
ex2_8_amemiya, ex2_8_amemiya_comp = re_twoways("amemiya")
ex2_8_nerlove, ex2_8_nerlove_comp = re_twoways("nerlove")
print(pd.DataFrame({m: globals()[f"ex2_8_{m}_comp"].params for m in ("swar", "amemiya", "nerlove")}))

# %%
PARITY_NOTES = {
    "ex2_1_between": "N: sp.panel(method='be') reports the 188 firms (the observations of the "
    "between regression; model_info['n_rows'] holds the 6,580 rows), xtreg, be the 6,580 rows; "
    "coefficients and standard errors identical",
}
