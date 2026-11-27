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
# # Chapter 17 — Limited Dependent Variable Models and Sample Selection Corrections
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 17,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch17.do`](stata/ch17.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`.

# %%
import numpy as np
import statspai as sp
import wooldridge as woo

PARITY_NOTES = {
    "ex17_5": "coefficients identical; StatsPAI's two-step N is the 428 selected "
              "observations, Stata's e(N) the 753 used by the probit",
}

# %% [markdown]
# ## Example 17.1 — Married women's labor force participation
#
# Table 17.1 compares the linear probability model, logit and probit for
# `inlf` (= 1 if the woman worked in 1975).
#
# Stata:
# ```stata
# regress inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6, vce(robust)
# logit   inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6
# probit  inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6
# ```

# %%
mroz = woo.data("mroz")
f_inlf = "inlf ~ nwifeinc + educ + exper + I(exper**2) + age + kidslt6 + kidsge6"

ex17_1_lpm = sp.regress(f_inlf, data=mroz, robust="hc1")
ex17_1_logit = sp.logit(f_inlf, data=mroz)
ex17_1_probit = sp.probit(f_inlf, data=mroz)
print(sp.regtable(ex17_1_lpm, ex17_1_logit, ex17_1_probit,
                  model_labels=["LPM (OLS)", "Logit (MLE)", "Probit (MLE)"]))

# %% [markdown]
# The log-likelihoods and McFadden pseudo R-squared reported under Table 17.1:

# %%
ex17_1_ll_logit = ex17_1_logit.diagnostics["Log-Likelihood"]
ex17_1_ll_probit = ex17_1_probit.diagnostics["Log-Likelihood"]
ex17_1_r2p_logit = ex17_1_logit.diagnostics["Pseudo R-squared"]
ex17_1_r2p_probit = ex17_1_probit.diagnostics["Pseudo R-squared"]
print(f"logit : log L = {ex17_1_ll_logit:.2f}, pseudo R2 = {ex17_1_r2p_logit:.3f}")
print(f"probit: log L = {ex17_1_ll_probit:.2f}, pseudo R2 = {ex17_1_r2p_probit:.3f}")

# %% [markdown]
# ### Partial effects
#
# Logit and probit coefficients are not partial effects. The average partial
# effect (APE) averages $g(x_i\hat\beta)\hat\beta_j$ over the sample; it is
# the number to compare with the LPM slope. `sp.margins` reads the formula,
# so the effect of `exper` includes its square, as Stata does with
# `c.exper##c.exper`.
#
# Stata: `margins, dydx(*)` after `logit` / `probit`.

# %%
ape_logit = sp.margins(ex17_1_logit, mroz)
ape_probit = sp.margins(ex17_1_probit, mroz)
print("Logit APEs\n", ape_logit[["variable", "dy/dx", "se"]])
print("Probit APEs\n", ape_probit[["variable", "dy/dx", "se"]])

# %%
ex17_1_ape_logit_educ = ape_logit.set_index("variable").loc["educ", "dy/dx"]
ex17_1_ape_logit_exper = ape_logit.set_index("variable").loc["exper", "dy/dx"]
ex17_1_ape_logit_kidslt6 = ape_logit.set_index("variable").loc["kidslt6", "dy/dx"]
ex17_1_ape_probit_educ = ape_probit.set_index("variable").loc["educ", "dy/dx"]
ex17_1_ape_probit_exper = ape_probit.set_index("variable").loc["exper", "dy/dx"]
ex17_1_ape_probit_kidslt6 = ape_probit.set_index("variable").loc["kidslt6", "dy/dx"]
ex17_1_ape_probit_kidslt6_se = ape_probit.set_index("variable").loc["kidslt6", "se"]

# %% [markdown]
# The partial effect at the average (PEA) evaluates the derivative at the
# sample means instead.
#
# Stata: `margins, dydx(*) atmeans` after `probit`.

# %%
pea_probit = sp.margins(ex17_1_probit, mroz, method="mem")
print(pea_probit[["variable", "dy/dx", "se"]])
ex17_1_pea_probit_educ = pea_probit.set_index("variable").loc["educ", "dy/dx"]
ex17_1_pea_probit_kidslt6 = pea_probit.set_index("variable").loc["kidslt6", "dy/dx"]

# %% [markdown]
# Having one more child under six lowers the probability of working by about
# 0.26 in logit and probit (APE), close to the LPM's 0.262: the LPM slope is
# a good approximation of the average effect, even though the LPM's
# constant-effect assumption cannot hold for going from zero to four young
# children.
#
# ## Example 17.2 — Married women's annual labor supply (Tobit)
#
# Hours worked are zero for 325 of the 753 women: a corner solution.
#
# Stata: `tobit hours nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6, ll(0)`

# %%
f_hours = "hours ~ nwifeinc + educ + exper + I(exper**2) + age + kidslt6 + kidsge6"
ex17_2_ols = sp.regress(f_hours, data=mroz)
ex17_2_tobit = sp.tobit(mroz, formula=f_hours, ll=0)
print(ex17_2_tobit.summary())

# %%
ex17_2_sigma = ex17_2_tobit.params["sigma"]
print(f"sigma-hat = {ex17_2_sigma:.2f}")

# %% [markdown]
# The Tobit coefficients estimate effects on the latent $y^*$. The average
# partial effects on $E(hours \mid x)$, which are comparable with the OLS
# slopes, are smaller:
#
# Stata: `margins, dydx(*) predict(ystar(0,.))`

# %%
ape_tobit = sp.margins(ex17_2_tobit, mroz, predict="ystar(0,.)")
print(ape_tobit[["variable", "dy/dx", "se"]])
ex17_2_ape_educ = ape_tobit.set_index("variable").loc["educ", "dy/dx"]
ex17_2_ape_kidslt6 = ape_tobit.set_index("variable").loc["kidslt6", "dy/dx"]

# %% [markdown]
# ## Example 17.3 — Poisson regression for number of arrests
#
# Stata: `poisson narr86 pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60`

# %%
crime1 = woo.data("crime1")
f_arr = "narr86 ~ pcnv + avgsen + tottime + ptime86 + qemp86 + inc86 + black + hispan + born60"
ex17_3 = sp.poisson(f_arr, data=crime1)
print(ex17_3.summary())

# %% [markdown]
# The Poisson variance equals the mean, which is rarely true. Wooldridge
# estimates $\sigma^2$ in $\mathrm{Var}(y\mid x) = \sigma^2 E(y\mid x)$ and
# scales the standard errors by $\hat\sigma$ (the quasi-MLE, or GLM, standard
# errors). Here $\hat\sigma^2 \approx 1.52$ and $\hat\sigma \approx 1.23$, so every
# standard error grows by about 23 percent.
#
# Stata: `glm narr86 ..., family(poisson) link(log) scale(x2)`

# %%
ex17_3_qmle = sp.glm(f_arr, data=crime1, family="poisson", scale="x2")
print(ex17_3_qmle.summary())
# poisson labels the constant `_cons`, glm `Intercept`: divide by position
ex17_3_ratio = (ex17_3_qmle.std_errors.values / ex17_3.std_errors.values)[0]
print(f"sigma-hat = {ex17_3_ratio:.3f}, sigma2-hat = {ex17_3_ratio**2:.3f}")

# %% [markdown]
# A fully robust (sandwich) alternative makes no assumption on the variance.
#
# Stata: `poisson narr86 ..., vce(robust)`

# %%
ex17_3_robust = sp.poisson(f_arr, data=crime1, robust="robust")
print(ex17_3_robust.summary())

# %% [markdown]
# ## Example 17.4 — Duration of recidivism (censored regression)
#
# `durat` is the number of months until a released prisoner is arrested
# again; for 893 of 1,445 men no arrest occurred during the follow-up, so
# their duration is right-censored at the end of follow-up. Censored normal
# regression is interval regression with an open upper bound for those men.
#
# Stata:
# ```stata
# gen ub = ldurat if cens == 0
# intreg ldurat ub workprg priors tserved felon alcohol drugs black married educ age
# ```

# %%
recid = woo.data("recid")
recid["ub"] = np.where(recid["cens"] == 0, recid["ldurat"], np.nan)
ex17_4 = sp.intreg(
    recid, y_lower="ldurat", y_upper="ub",
    x=["workprg", "priors", "tserved", "felon", "alcohol", "drugs",
       "black", "married", "educ", "age"],
)
print(ex17_4.summary())
ex17_4_sigma = ex17_4.params["sigma"]

# %% [markdown]
# One more prior conviction shortens the expected time to the next arrest by
# about 13.7 percent; the work program has no significant effect.
#
# ## Example 17.5 — Wage offer equation for married women (Heckit)
#
# Wages are observed only for the 428 women who worked. Heckman's two-step
# method adds the inverse Mills ratio from a probit for `inlf`; `nwifeinc`,
# `age`, `kidslt6` and `kidsge6` are excluded from the wage equation.
#
# Stata:
# ```stata
# heckman lwage educ exper expersq, ///
#     select(inlf = nwifeinc educ exper expersq age kidslt6 kidsge6) twostep
# ```

# %%
ex17_5_ols = sp.regress("lwage ~ educ + exper + expersq", data=mroz)
ex17_5 = sp.heckman(
    mroz, y="lwage", x=["educ", "exper", "expersq"], select="inlf",
    z=["nwifeinc", "educ", "exper", "expersq", "age", "kidslt6", "kidsge6"],
)
print(ex17_5.summary())
ex17_5_lambda = ex17_5.params["lambda (IMR)"]
ex17_5_lambda_se = ex17_5.std_errors["lambda (IMR)"]

# %% [markdown]
# The coefficient on $\lambda$ is small and insignificant ($t \approx 0.24$):
# there is no evidence of selection bias, and the return to education
# (0.109) is almost the OLS estimate on working women (0.108).
#
# Maximum likelihood estimates the probit and the wage equation jointly.
#
# Stata: `heckman lwage educ exper expersq, select(inlf = ...)`

# %%
heck_mle = sp.heckman(
    mroz, y="lwage", x=["educ", "exper", "expersq"], select="inlf",
    z=["nwifeinc", "educ", "exper", "expersq", "age", "kidslt6", "kidsge6"],
    method="mle",
)
print(heck_mle.summary())
ex17_5_mle_educ = heck_mle.params["educ"]
ex17_5_mle_educ_se = heck_mle.std_errors["educ"]
ex17_5_mle_rho = heck_mle.params["rho"]
ex17_5_mle_sigma = heck_mle.params["sigma"]

# %% [markdown]
# ## Section 17.3 — Truncated regression
#
# Wooldridge has no data example for truncated regression. As an
# illustration, treat the sample of working women as truncated from below at
# zero hours: `truncreg` estimates the hours equation for the population from
# the 428 positive observations only.
#
# Stata: `truncreg hours nwifeinc educ exper expersq age kidslt6 kidsge6 if hours > 0, ll(0)`

# %%
workers = mroz[mroz["hours"] > 0]
sec17_3_truncreg = sp.truncreg(
    workers, formula="hours ~ nwifeinc + educ + exper + expersq + age + kidslt6 + kidsge6",
    ll=0,
)
print(sec17_3_truncreg.summary())
