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
# # Chapter 15 — Instrumental Variables Estimation and Two-Stage Least Squares
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 15,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch15.do`](stata/ch15.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# `sp.ivreg` takes an R/`fixest`-style formula: the endogenous regressor and its
# instruments go in parentheses, `y ~ exog + (endog ~ z1 + z2)`. Standard errors
# use the small-sample degrees-of-freedom correction, as in the textbook and in
# Stata's `ivregress 2sls ..., small`. StatsPAI lists the exogenous regressors
# first and the endogenous ones last.
#
# Original code for this chapter:
# [`../heiss-using-python-intro-econometrics/original/15/`](../heiss-using-python-intro-econometrics/original/15/)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import wooldridge as woo
import pandas as pd


def textbook_data(name):
    """Read the textbook's own data file, the one Stata's `bcuse` loads.

    A few files in the `wooldridge` package differ slightly from it (401k,
    jtrain, mlb1, rdchem, vote1, ...), so those are read from the source.
    """
    url = f"http://fmwww.bc.edu/ec-p/data/wooldridge/{name}.dta"
    df = pd.read_stata(url, convert_categoricals=False)
    return df.astype({c: "float64" for c in df.columns if df[c].dtype == "float32"})

# %% [markdown]
# ## Example 15.1 — Return to education for married women
#
# OLS, the first stage, and simple IV with father's education as the instrument,
# for the 428 women in the labor force.
#
# Stata: `regress lwage educ`, `regress educ fatheduc`,
# `ivregress 2sls lwage (educ = fatheduc), small`

# %%
mroz = woo.data("mroz")
mroz = mroz[mroz["lwage"].notna()].copy()   # women in the labor force

ex15_1_ols = sp.regress("lwage ~ educ", data=mroz)
ex15_1_fs = sp.regress("educ ~ fatheduc", data=mroz)
ex15_1 = sp.ivreg("lwage ~ (educ ~ fatheduc)", data=mroz)
print(ex15_1.summary())

# %% [markdown]
# OLS puts the return to a year of education near 10.9%; IV cuts it to about
# 5.9%, with a standard error roughly three times as large. The first stage
# shows that `fatheduc` is a strong predictor of `educ`.
#
# The simple IV estimator is $\hat\beta_1 = \widehat{\mathrm{Cov}}(z,y) / \widehat{\mathrm{Cov}}(z,x)$:

# %%
cov = mroz[["fatheduc", "lwage", "educ"]].cov()
print(f"IV slope by hand: {cov.loc['fatheduc', 'lwage'] / cov.loc['fatheduc', 'educ']:.4f}")

# %% [markdown]
# ## Example 15.2 — Return to education for men
#
# Number of siblings as an instrument for education.
#
# Stata: `regress educ sibs`, `ivregress 2sls lwage (educ = sibs), small`

# %%
wage2 = woo.data("wage2")
ex15_2_fs = sp.regress("educ ~ sibs", data=wage2)
ex15_2 = sp.ivreg("lwage ~ (educ ~ sibs)", data=wage2)
print(ex15_2.summary())

# %% [markdown]
# The IV estimate (about 12.2%) is *larger* than OLS. A bad instrument can
# make IV worse than OLS, which is why the textbook stresses the first stage.
#
# ## Example 15.3 — Estimating the effect of smoking on birth weight
#
# Cigarette price as an instrument for packs smoked per day.
#
# Stata: `regress packs cigprice`, `ivregress 2sls lbwght (packs = cigprice), small`

# %%
bwght = woo.data("bwght")
ex15_3_fs = sp.regress("packs ~ cigprice", data=bwght)
ex15_3 = sp.ivreg("lbwght ~ (packs ~ cigprice)", data=bwght)
print(ex15_3_fs.summary())
print(ex15_3.summary())

# %% [markdown]
# `cigprice` has essentially no effect on `packs` in the first stage, so the
# instrument is useless: the IV estimate has the wrong sign and a huge
# standard error.
#
# ## Example 15.4 — Using college proximity as an IV for education
#
# Card (1995): growing up near a four-year college (`nearc4`) as an instrument.
#
# Stata:
# `ivregress 2sls lwage exper expersq black smsa south smsa66 reg662-reg669 (educ = nearc4), small`

# %%
card = woo.data("card")
controls = "exper + expersq + black + smsa + south + smsa66 + " + " + ".join(
    f"reg66{i}" for i in range(2, 10)
)
ex15_4_fs = sp.regress(f"educ ~ {controls} + nearc4", data=card)
ex15_4_ols = sp.regress(f"lwage ~ {controls} + educ", data=card)
ex15_4 = sp.ivreg(f"lwage ~ {controls} + (educ ~ nearc4)", data=card)
print(f"first stage, nearc4: {ex15_4_fs.params['nearc4']:.3f} (se {ex15_4_fs.std_errors['nearc4']:.3f})")
print(f"OLS return to educ : {ex15_4_ols.params['educ']:.4f}")
print(f"IV  return to educ : {ex15_4.params['educ']:.4f} (se {ex15_4.std_errors['educ']:.4f})")

# %% [markdown]
# Living near a college raises schooling by about a third of a year. The IV
# return to education (about 13%) exceeds OLS (about 7.5%), but its 95%
# confidence interval is wide.
#
# ## Example 15.5 — Return to education for working women (2SLS)
#
# Both parents' education as instruments, with experience and its square as
# exogenous controls.
#
# Stata: `ivregress 2sls lwage exper expersq (educ = motheduc fatheduc), small`

# %%
ex15_5_fs = sp.regress("educ ~ exper + expersq + motheduc + fatheduc", data=mroz)
ex15_5 = sp.ivreg("lwage ~ exper + expersq + (educ ~ motheduc + fatheduc)", data=mroz)
print(ex15_5.summary())

# %% [markdown]
# The 2SLS return to education is about 6.1% (se 0.031).
#
# **Instrument strength.** The F statistic on the excluded instruments in the
# first stage, and the Cragg–Donald minimum eigenvalue for comparison with the
# Stock–Yogo critical values.
#
# Stata: `estat firststage`

# %%
fs = sp.estat(ex15_5, "firststage", print_results=False)
ex15_5_fstat = fs["statistic"]
ex15_5_mineig = fs["minimum_eigenvalue"]
print(fs["interpretation"])

# %% [markdown]
# **Heteroskedasticity-robust 2SLS (Section 15.4).**
#
# Stata: `ivregress 2sls lwage exper expersq (educ = motheduc fatheduc), vce(robust) small`

# %%
ex15_5_robust = sp.ivreg(
    "lwage ~ exper + expersq + (educ ~ motheduc + fatheduc)", data=mroz, robust="hc1"
)
print(ex15_5_robust.summary())

# %% [markdown]
# ## Example 15.6 — Using two test scores as indicators of ability
#
# IQ is a proxy for ability measured with error; the KWW test score serves as
# its instrument.
#
# Stata: `ivregress 2sls lwage educ exper tenure married south urban black (IQ = KWW), small`

# %%
ex15_6 = sp.ivreg(
    "lwage ~ educ + exper + tenure + married + south + urban + black + (IQ ~ KWW)",
    data=wage2,
)
print(ex15_6.summary())

# %% [markdown]
# Once ability is instrumented, the return to education falls to about 2.5%
# and is no longer statistically significant.
#
# ## Example 15.7 — Return to education for working women: testing endogeneity
#
# The regression-based (control function) Hausman test: add the first-stage
# residual $\hat v_2$ to the structural equation and test its coefficient.
#
# Stata: `regress educ exper expersq motheduc fatheduc`, `predict v2hat, residuals`,
# `regress lwage educ exper expersq v2hat`

# %%
mroz["v2hat"] = ex15_5_fs.residuals()
ex15_7_cf = sp.regress("lwage ~ educ + exper + expersq + v2hat", data=mroz)
print(ex15_7_cf.summary())

# %% [markdown]
# The coefficient on $\hat v_2$ (about 0.058, t ≈ 1.67) is significant at the
# 10% level only, so the evidence that `educ` is endogenous is modest. The
# control-function slopes equal the 2SLS estimates.
#
# The built-in versions are the Wu–Hausman F test and Durbin's $\chi^2$ test.
#
# Stata: `estat endogenous` after the 2SLS fit of Example 15.5

# %%
endog = sp.estat(ex15_5, "endogenous", print_results=False)
ex15_7_wu = endog["statistic"]
ex15_7_durbin = endog["durbin"]
print(endog["interpretation"])
print(f"Wu-Hausman F = {ex15_7_wu:.4f}, Durbin chi2 = {ex15_7_durbin:.4f}")

# %% [markdown]
# ## Example 15.8 — Return to education for working women: overidentification
#
# With two instruments for one endogenous regressor there is one
# overidentifying restriction. Sargan's test is $nR^2$ from the regression of
# the 2SLS residuals on all exogenous variables.
#
# Stata: `estat overid` after the 2SLS fit of Example 15.5

# %%
overid = sp.estat(ex15_5, "overid", print_results=False)
ex15_8_sargan = overid["statistic"]
print(overid["interpretation"])

# The same statistic by hand
mroz["u2sls"] = ex15_5.residuals()
aux = sp.regress("u2sls ~ exper + expersq + motheduc + fatheduc", data=mroz)
print(f"n R-squared = {aux.nobs * aux.r2:.4f}")

# %% [markdown]
# $nR^2 \approx 0.378$ with a $\chi^2_1$ p-value of about 0.54: the
# overidentifying restriction is not rejected.
#
# Adding the husband's education as a third instrument:
#
# Stata: `ivregress 2sls lwage exper expersq (educ = motheduc fatheduc huseduc), small`,
# then `estat overid`

# %%
ex15_8_hus = sp.ivreg("lwage ~ exper + expersq + (educ ~ motheduc + fatheduc + huseduc)",
                      data=mroz)
ex15_8_hus_sargan = sp.estat(ex15_8_hus, "overid", print_results=False)["statistic"]
print(f"2SLS educ: {ex15_8_hus.params['educ']:.4f} (se {ex15_8_hus.std_errors['educ']:.4f})")
print(f"Sargan nR-squared, 2 df: {ex15_8_hus_sargan:.3f}")

# %% [markdown]
# The estimate rises to about 0.080 and is more precise; the two
# overidentifying restrictions are still not rejected (p about 0.57).
#
# ## Example 15.9 — Effect of education on fertility
#
# Parents' education as instruments for a woman's education, with age, race,
# region, residence type and survey-year dummies as controls.
#
# Stata:
# `regress kids educ age agesq black east northcen west farm othrural town smcity y74-y84`,
# `ivregress 2sls kids age agesq ... y84 (educ = meduc feduc), small`

# %%
fertil1 = woo.data("fertil1")
fert_controls = (
    "age + agesq + black + east + northcen + west + farm + othrural + town + smcity"
    " + y74 + y76 + y78 + y80 + y82 + y84"
)
ex15_9_ols = sp.regress(f"kids ~ {fert_controls} + educ", data=fertil1)
ex15_9 = sp.ivreg(f"kids ~ {fert_controls} + (educ ~ meduc + feduc)", data=fertil1)
print(f"OLS  educ: {ex15_9_ols.params['educ']:.4f} (se {ex15_9_ols.std_errors['educ']:.4f})")
print(f"2SLS educ: {ex15_9.params['educ']:.4f} (se {ex15_9.std_errors['educ']:.4f})")

# %% [markdown]
# 2SLS gives a somewhat larger negative effect than OLS: each year of
# education lowers the expected number of children by about 0.15.
#
# ## Example 15.10 — Job training and worker productivity (IV on panel data)
#
# First-differenced equation for 1987–1988: the change in hours of training
# per employee, instrumented by the change in grant status.
#
# Stata: `ivregress 2sls clscrap (chrsemp = cgrant) if year == 1988, small`

# %%
jtrain = textbook_data("jtrain")
jt88 = jtrain[jtrain["year"] == 1988]
ex15_10_fs = sp.regress("chrsemp ~ cgrant", data=jt88.dropna(subset=["clscrap", "chrsemp"]))
ex15_10 = sp.ivreg("clscrap ~ (chrsemp ~ cgrant)", data=jt88)
print(ex15_10.summary())

# %% [markdown]
# Ten more hours of training per employee lower the scrap rate by about 14%
# ($-0.014 \times 10$). Receiving a grant raises training by about 24 hours per
# employee in the first stage.

# %%
print(sp.regtable(
    ex15_1_ols, ex15_1, ex15_5, ex15_5_robust,
    model_labels=["OLS", "IV fatheduc", "2SLS", "2SLS robust"],
    keep=["educ", "exper", "expersq"],
))
