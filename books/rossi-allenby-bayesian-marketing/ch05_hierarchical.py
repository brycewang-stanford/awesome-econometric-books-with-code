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
# # Chapter 5 — Hierarchical models: logit, linear, negative binomial
#
# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing*: the
# hierarchical models of bayesm on the `margarine`, `bank`, `orangeJuice`,
# `detailing` and `customerSat` data (Chapter 5 of the 1st edition; the data
# and code are bayesm 3.1-7, the release for the 2nd edition, 2024), re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch05.do`](stata/ch05.do) is the Stata 18 reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | bayesm (R) | StatsPAI | Stata |
# |---|---|---|
# | data summaries (`table`, `mean`, `quantile`) | pandas, type-7 quantiles | `tabulate`, `summarize`, Mata |
# | `rhierMnlRwMixture` (margarine, camera) | — (no hierarchical Bayes MNL) | — |
# | `rhierBinLogit` (bank) | `sp.bayes_mixed(family="logit")`, reduced model (shown) | (`bayes: melogit` did not mix in the time available) |
# | per-store `lsfit` (orangeJuice) | `sp.regress` per store | `regress` per store |
# | `rhierLinearModel` (orangeJuice) | `sp.bayes_mixed`, 14 random coefficients (shown) | (`bayes: mixed` did not finish) |
# | `rhierNegbinRw` (detailing) | `sp.bayes_mixed(family="negbin")` (shown); pooled `sp.nbreg` and `sp.bayes_regress(model="negbin")` | `nbreg`, `bayes: nbreg` (`bayes: menbreg` did not mix) |
# | `rscaleUsage` (customerSat) | — | — |
#
# **Priors.** bayesm's defaults wherever both sides can take them: N(0, 100)
# on coefficients and V_β ~ IW(q + 3, (q + 3) I) for q random coefficients.
#
# **What is compared, and what is not.**
# - `rhierBinLogit` on bank has 14 random part-worths whose mean depends on
#   three demographics (Δ'zᵢ). StatsPAI fits a reduced model: the 14
#   attributes as fixed effects (no constant, as in the book) and random
#   coefficients on the two interest-rate attributes, no demographics. **Not
#   compared with Stata**: Stata's `bayes: melogit` of the same model took
#   about 15 minutes for 10,000 draws and mixed too slowly to judge (smallest
#   efficiency 0.0018; its posterior means were 5–7 of its MCSEs away from
#   StatsPAI's, e.g. Med_FInt 1.593 against 1.657, Low_FInt 3.216 against
#   3.349), and the maximum-likelihood fit (`melogit`, Laplace) did not
#   converge (more than 100 non-concave steps). The StatsPAI posterior is
#   shown only.
# - `rhierLinearModel` gives each store its own error variance and scales the
#   prior of Δ by V_β; StatsPAI fits one common error variance with
#   independent N(0, 100) priors, all 14 coefficients random, the store
#   demographics Z left out. **Not compared with Stata**: `bayes: mixed` with
#   a 14 × 14 unstructured covariance had not finished after 80 minutes. The
#   per-store regressions are compared (✅).
# - `rhierNegbinRw` (hierarchical NB): StatsPAI 1.48.0 fits it with
#   `sp.bayes_mixed(family="negbin")`, the demographics entering as
#   cross-level interactions (shown). **Not compared with Stata**: `bayes:
#   menbreg` with three random coefficients for 1,000 doctors took 52 seconds
#   for 300 draws and its fixed effects had not moved from their starting
#   values (acceptance 0), so 10,000 draws would neither finish in reasonable
#   time nor mix. The pooled negative binomial, by maximum likelihood and by
#   MCMC, is compared.
# - The examples sit in `if(0)` blocks; `orangeJuice.Rd` leaves `R` unset.
#
# Original code for this chapter:
# [`margarine.Rd`](original/man/margarine.Rd#L57-L136),
# [`bank.Rd`](original/man/bank.Rd#L53-L117),
# [`orangeJuice.Rd`](original/man/orangeJuice.Rd#L65-L133),
# [`detailing.Rd`](original/man/detailing.Rd#L36-L116),
# [`customerSat.Rd`](original/man/customerSat.Rd#L33-L39),
# [`rscaleUsage.Rd`](original/man/rscaleUsage.Rd#L93-L104),
# [`bayesm_Overview_Vignette.Rmd`](original/vignettes/bayesm_Overview_Vignette.Rmd#L564-L679),
# [`Constrained_MNL_Vignette.Rmd`](original/vignettes/Constrained_MNL_Vignette.Rmd#L169-L297)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bsm_data import _stata_names, read
from bsmfit import mc, q7, vec


def counts(s: pd.Series, prefix: str) -> dict:
    """``table(x)`` as {f"{prefix}_<value>": count}; negative values as m1."""
    t = s.value_counts().sort_index()
    return {f"{prefix}_{str(int(v)).replace('-', 'm')}": float(c) for v, c in t.items()}


# %% [markdown]
# ## Margarine: choices, prices, demographics (margarine.Rd:58-68)

# %%
mg = read("margarine")
cp, demos = mg["choicePrice"], _stata_names(mg["demos"])
ex5_1_tab = vec(counts(cp["choice"], "choice"))
ex5_1_price = vec(cp.iloc[:, 2:12].astype(float).mean())
ex5_1_q = q7(demos, list(demos.columns[1:8]))
print(ex5_1_tab.params.to_frame("n").T)
print(ex5_1_price.params.round(4).to_frame("mean price").T)

# %% [markdown]
# `rhierMnlRwMixture` (margarine.Rd:70-136; and on the camera data, the
# Overview and Constrained MNL vignettes) — a hierarchical multinomial logit
# with a mixture-of-normals heterogeneity distribution — has no StatsPAI
# counterpart and is not ported (ex5_2, ex5_3).
#
# ## Bank: binary conjoint choices (bank.Rd:53-62)

# %%
bank = read("bank")
ca, bdemo = bank["choiceAtt"].astype(float), bank["demo"].astype(float)
attrs = list(ca.columns[2:16])
tab = counts(ca["choice"], "choice")
for a in attrs:
    tab.update(counts(ca[a], a))
ex5_4_tab = vec(tab)
ex5_4_demo = vec(bdemo.iloc[:, 1:3].mean())
print(ca["choice"].value_counts().sort_index().to_dict(), bdemo.iloc[:, 1:3].mean().round(4).to_dict())
print(ca.groupby("id").size().describe()[["count", "min", "max"]])

# %% [markdown]
# ## Hierarchical binary logit (bank.Rd:64-117), reduced
#
# Fixed part: the 14 attributes, no constant. Random coefficients on
# `Med_FInt` and `Low_FInt` across the 946 respondents, D ~ IW(5, 5 I)
# (bayesm's ν = q + 3, V = ν I with q = 2): `re_prior=(5, 1.0)` in
# StatsPAI, where the scale matrix is df · scale.

# %%
fit_bank = sp.bayes_mixed("choice ~ 0 + " + " + ".join(attrs), data=ca, group="id",
                          random=["Med_FInt", "Low_FInt"], random_intercept=False,
                          family="logit", prior_mean=0.0, prior_var=100.0, re_prior=(5, 1.0),
                          draws=10000, burnin=2500, seed=66)
print(fit_bank.summary())
_names = {a: a for a in attrs}
_names.update({"var(Med_FInt)": "var_Med_FInt", "var(Low_FInt)": "var_Low_FInt",
               "cov(Med_FInt,Low_FInt)": "cov_Med_Low"})
bank_post, _ = mc(fit_bank, _names)  # not compared: see the note above

# %% [markdown]
# ## Orange juice: quantiles (orangeJuice.Rd:66-74)

# %%
oj = read("orangeJuice")
yx, sd = oj["yx"].astype(float), oj["storedemo"].astype(float)
ex5_5_q = q7(yx, list(yx.columns))
ex5_5_qdemo = q7(sd, list(sd.columns))

# %% [markdown]
# ## Brand 1: a regression for each store (orangeJuice.Rd:77-99)
#
# logmove on the logs of the 11 prices, deal and feat, store by store (83
# stores, in sorted order).

# %%
b1 = yx[yx["brand"] == 1].copy()
for k in range(1, 12):
    b1[f"lp{k}"] = np.log(b1[f"price{k}"])
xs = [f"lp{k}" for k in range(1, 12)] + ["deal", "feat"]
coef, se = {}, {}
stores = sorted(b1["store"].unique())
for s_ in stores:
    f = sp.regress("logmove ~ " + " + ".join(xs), data=b1[b1["store"] == s_])
    for t in f.params.index:
        name = f"s{int(s_)}_{'cons' if t == 'Intercept' else t}"
        coef[name], se[name] = f.params[t], f.std_errors[t]
ex5_5_ols = vec(coef, se)
print(len(stores), "stores;", len(b1), "store-weeks")
print(pd.Series({t: np.mean([coef[f"s{int(s_)}_{t}"] for s_ in stores]) for t in ["cons"] + xs})
      .round(3).to_frame("mean over stores").T)

# %% [markdown]
# ## Hierarchical linear model across stores (orangeJuice.Rd:100-112)
#
# All 14 coefficients random across stores, D ~ IW(17, 17 I) (bayesm's
# ν = q + 3, V = ν I); a common error variance with σ² ~ IG(1.5, 1.5 var(y));
# store demographics left out (see the note at the top).

# %%
ssq = b1["logmove"].var()
fit_oj = sp.bayes_mixed("logmove ~ " + " + ".join(xs), data=b1, group="store", random=xs,
                        prior_mean=0.0, prior_var=100.0, sigma2_prior=(3.0, 3.0 * ssq),
                        re_prior=(17, 1.0), draws=5000, burnin=1000, seed=66)
tid = fit_oj.tidy().set_index("term")
print(tid.loc[[t for t in tid.index if not t.startswith("cov(")]].round(4))
_names = {x: x for x in xs}
_names.update({"Intercept": "_cons", "sigma2": "sigma2", "var(Intercept)": "var_cons"})
_names.update({f"var({x})": f"var_{x}" for x in xs})
oj_post, _ = mc(fit_oj, _names)  # not compared: see the note above

# %% [markdown]
# ## Detailing: counts of prescriptions (detailing.Rd:36-48)

# %%
det = read("detailing")
cnt, ddemo = det["counts"].astype(float), det["demo"].astype(float)
ex5_6_tab = vec(counts(cnt["scripts"], "scripts"))
ex5_6_demo = vec(ddemo.iloc[:, 1:4].mean())
print(cnt["scripts"].describe().round(3).to_dict())

# %% [markdown]
# ## The hierarchical negative binomial (`rhierNegbinRw`, detailing.Rd:48-95)
#
# ```r
# Z[,2:4] = Z[,2:4] - column means;  X = cbind(1, detailing, lagged_scripts) per doctor
# Prior = list(deltabar=0, Vdelta=0.01*diag(nz), nu=nvar+3, V=0.01*diag(nvar), a=0.5, b=0.1)
# out = rhierNegbinRw(Data, Prior, Mcmc=list(R=10000, ...))
# ```
#
# Each doctor's coefficients βᵢ on (1, detailing, lagged scripts) are
# normal around Δ'zᵢ, zᵢ the centred demographics. Written as a mixed
# model, the demographics and their products with the two regressors are
# fixed effects and the three coefficients are random. `sp.bayes_mixed(...,
# family="negbin")` (StatsPAI 1.48.0) with bayesm's priors where it can take
# them: V_β ~ IW(6, 0.01 I) (`re_prior=(6, 0.01 / 6)`), Gamma(0.5, rate 0.1)
# on the size; N(0, 100) on the fixed effects instead of bayesm's prior on Δ
# scaled by V_β. Shown, not compared (see above).

# %%
cz = ddemo.copy()
for v in ["generalphys", "specialist", "mean_samples"]:
    cz[v] = cz[v] - cz[v].mean()
cnz = cnt.merge(cz, on="id")
xz = []
for v in ["generalphys", "specialist", "mean_samples"]:
    for x in ["detailing", "lagged_scripts"]:
        cnz[f"{x}_{v}"] = cnz[x] * cnz[v]
        xz.append(f"{x}_{v}")
fit_hnb = sp.bayes_mixed("scripts ~ detailing + lagged_scripts + generalphys + specialist + mean_samples + "
                         + " + ".join(xz), data=cnz, group="id", random=["detailing", "lagged_scripts"],
                         family="negbin", prior_mean=0.0, prior_var=100.0, re_prior=(6, 0.01 / 6),
                         size_prior=(0.5, 0.1), draws=5000, burnin=1000, seed=66)
print(fit_hnb.tidy().set_index("term")[["estimate", "std_error"]].round(4))

# %% [markdown]
# ## The pooled negative binomial
#
# The MCMC prior: N(0, 100) on the coefficients and Gamma(0.5, rate 0.1) on
# the size 1/α (StatsPAI's `size_prior`). For Stata's `{lnalpha}` this is
# the log density −0.5·lnα − 0.1·e^(−lnα).

# %%
ex5_6_mle = sp.nbreg("scripts ~ detailing + lagged_scripts", data=cnt)
print(ex5_6_mle.summary())
fit_nb = sp.bayes_regress("scripts ~ detailing + lagged_scripts", data=cnt, model="negbin",
                          prior_mean=0.0, prior_var=100.0, size_prior=(0.5, 0.1),
                          draws=10000, burnin=2000, seed=66)
print(fit_nb.summary())
ex5_6_bayes, _mcse6 = mc(fit_nb, {"detailing": "detailing", "lagged_scripts": "lagged_scripts",
                                  "Intercept": "_cons"})

# %% [markdown]
# ## Customer satisfaction: frequency tables (customerSat.Rd:33-36)
#
# `rscaleUsage` (the scale-usage model of rscaleUsage.Rd:93-104) has no
# StatsPAI or Stata counterpart; only the tables are ported.

# %%
cs = read("customerSat").astype(float)
tab = {}
for c in cs.columns:
    tab.update(counts(cs[c], c))
ex5_7_tab = vec(tab)
print(cs.apply(lambda s: s.value_counts().sort_index()).fillna(0).astype(int))

# %%
PARITY_MCMC = {"ex5_6_bayes": _mcse6}
PARITY_NOTES = {
    "ex5_5_ols": "83 stores × 14 coefficients",
    "ex5_6_bayes": "pooled NB (the hierarchical fit is shown, not compared); coefficients only",
}
