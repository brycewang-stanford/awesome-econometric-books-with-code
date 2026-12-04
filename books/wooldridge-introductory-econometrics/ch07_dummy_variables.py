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
# # Chapter 7 — Multiple Regression Analysis with Qualitative Information
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 7,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch07.do`](stata/ch07.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Original code for this chapter:
# [`../heiss-using-python-intro-econometrics/original/07/`](../heiss-using-python-intro-econometrics/original/07/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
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
# ## Example 7.1 — Hourly wage equation
#
# Stata: `regress wage female educ exper tenure` and `regress wage female`

# %%
wage1 = woo.data("wage1")
ex7_1 = sp.regress("wage ~ female + educ + exper + tenure", data=wage1)
print(ex7_1.summary())

# %% [markdown]
# Holding education, experience and tenure fixed, women earn \$1.81 less per
# hour. Without controls, the coefficient on `female` is the raw gap in mean wages:

# %%
ex7_1_simple = sp.regress("wage ~ female", data=wage1)
print(ex7_1_simple.params)
print(wage1.groupby("female")["wage"].mean())

# %% [markdown]
# ## Example 7.2 — Effects of computer ownership on college GPA
#
# Stata: `regress colGPA PC hsGPA ACT`

# %%
gpa1 = woo.data("gpa1")
ex7_2 = sp.regress("colGPA ~ PC + hsGPA + ACT", data=gpa1)
print(ex7_2.summary())
ex7_2_simple = sp.regress("colGPA ~ PC", data=gpa1)
print(ex7_2_simple.params)

# %% [markdown]
# ## Example 7.3 — Effects of training grants on hours of training
#
# Stata: `regress hrsemp grant lsales lemploy if year == 1988`

# %%
jtrain = textbook_data("jtrain")
jtrain88 = jtrain[jtrain["year"] == 1988]
ex7_3 = sp.regress("hrsemp ~ grant + lsales + lemploy", data=jtrain88)
print(ex7_3.summary())

# %% [markdown]
# Firms that received a grant trained their workers about 26 more hours per
# employee. Missing values cut the sample to 105 firms.
#
# ## Example 7.4 — Housing price regression
#
# Stata: `regress lprice llotsize lsqrft bdrms colonial`

# %%
hprice1 = woo.data("hprice1")
ex7_4 = sp.regress("lprice ~ llotsize + lsqrft + bdrms + colonial", data=hprice1)
print(ex7_4.summary())

# %% [markdown]
# ## Example 7.5 — Log hourly wage equation
#
# Stata: `regress lwage female educ exper expersq tenure tenursq`

# %%
ex7_5 = sp.regress(
    "np.log(wage) ~ female + educ + exper + I(exper**2) + tenure + I(tenure**2)", data=wage1
)
print(ex7_5.summary())
gap = ex7_5.params["female"]
print(f"approximate gap: {100 * gap:.1f}%   exact: {100 * (np.exp(gap) - 1):.1f}%")

# %% [markdown]
# ## Example 7.6 — Log hourly wage equation with marital status
#
# Four groups, three dummies; single men are the base group.
#
# Stata:
# ```stata
# gen marrmale = (1 - female) * married
# gen marrfem  = female * married
# gen singfem  = female * (1 - married)
# regress lwage marrmale marrfem singfem educ exper expersq tenure tenursq
# lincom marrfem - singfem
# ```

# %%
wage1["marrmale"] = (1 - wage1["female"]) * wage1["married"]
wage1["marrfem"] = wage1["female"] * wage1["married"]
wage1["singfem"] = wage1["female"] * (1 - wage1["married"])
controls = "educ + exper + I(exper**2) + tenure + I(tenure**2)"
ex7_6 = sp.regress(f"np.log(wage) ~ marrmale + marrfem + singfem + {controls}", data=wage1)
print(ex7_6.summary())
diff = ex7_6.lincom("marrfem - singfem")
ex7_6_lincom = diff["estimate"]
print(f"married vs single women: {diff['estimate']:.3f} (se {diff['se']:.3f}), t = {diff['statistic']:.2f}")

# %% [markdown]
# The same model written with an interaction between `female` and `married`
# (Stata: `regress lwage i.female##i.married educ exper expersq tenure tenursq`):

# %%
ex7_6_inter = sp.regress(f"np.log(wage) ~ female + married + female:married + {controls}", data=wage1)
print(ex7_6_inter.params.head(4))

# %% [markdown]
# ## Example 7.8 — Effects of law school rankings on starting salaries
#
# Rank dummies with schools ranked below 100 as the base group.
#
# Stata:
# ```stata
# gen r61_100 = rank > 60 & rank <= 100
# regress lsalary top10 r11_25 r26_40 r41_60 r61_100 LSAT GPA llibvol lcost
# test LSAT GPA llibvol lcost
# ```

# %%
lawsch85 = textbook_data("lawsch85")
lawsch85["r61_100"] = ((lawsch85["rank"] > 60) & (lawsch85["rank"] <= 100)).astype(int)
ex7_8 = sp.regress(
    "lsalary ~ top10 + r11_25 + r26_40 + r41_60 + r61_100 + LSAT + GPA + llibvol + lcost",
    data=lawsch85,
)
print(ex7_8.summary())
print(f"top-10 premium: {100 * (np.exp(ex7_8.params['top10']) - 1):.1f}%")
ex7_8_f = sp.test(ex7_8, ["LSAT = 0", "GPA = 0", "llibvol = 0", "lcost = 0"])
print(f"F (LSAT, GPA, llibvol, lcost) = {ex7_8_f['statistic']:.2f}, p = {ex7_8_f['pvalue']:.3f}")

# %% [markdown]
# ## Example 7.10 — Log hourly wage equation: does the return to education differ by sex?
#
# Stata:
# ```stata
# gen femeduc = female * educ
# regress lwage female educ femeduc exper expersq tenure tenursq
# test female femeduc
# ```

# %%
ex7_10 = sp.regress(
    "np.log(wage) ~ female + educ + female:educ + exper + I(exper**2) + tenure + I(tenure**2)",
    data=wage1,
)
print(ex7_10.summary())
ex7_10_f = sp.test(ex7_10, ["female = 0", "female:educ = 0"])
print(f"F (female, female:educ) = {ex7_10_f['statistic']:.2f}, p = {ex7_10_f['pvalue']:.4f}")

# %% [markdown]
# The interaction is small and insignificant, yet the two terms are jointly
# very significant: `female` and `female:educ` are highly collinear.
#
# ## Example 7.11 — Effects of race on baseball player salaries
#
# Stata:
# ```stata
# regress lsalary years gamesyr bavg hrunsyr rbisyr runsyr fldperc allstar ///
#     black hispan blckpb hispph
# test black hispan blckpb hispph
# ```

# %%
mlb1 = textbook_data("mlb1")
ex7_11 = sp.regress(
    "np.log(salary) ~ years + gamesyr + bavg + hrunsyr + rbisyr + runsyr + fldperc + allstar"
    " + black + hispan + black:percblck + hispan:perchisp",
    data=mlb1,
)
print(ex7_11.summary())
ex7_11_f = sp.test(
    ex7_11, ["black = 0", "hispan = 0", "black:percblck = 0", "hispan:perchisp = 0"]
)
print(f"F (race terms) = {ex7_11_f['statistic']:.2f}, p = {ex7_11_f['pvalue']:.3f}")

# %% [markdown]
# ## Section 7.4 — Testing for differences across groups (Chow test)
#
# Do men and women athletes have the same model of cumulative GPA (spring
# term)? Interact every regressor with `female` and test all the female terms.
#
# Stata:
# ```stata
# regress cumgpa female sat hsperc tothrs femsat femhsperc femtothrs if spring == 1
# test female femsat femhsperc femtothrs
# test femsat femhsperc femtothrs
# ```

# %%
gpa3 = woo.data("gpa3")
spring = gpa3[gpa3["spring"] == 1]
sec7_4 = sp.regress(
    "cumgpa ~ female + sat + hsperc + tothrs + female:sat + female:hsperc + female:tothrs",
    data=spring,
)
print(sec7_4.summary())
sec7_4_chow = sp.test(
    sec7_4, ["female = 0", "female:sat = 0", "female:hsperc = 0", "female:tothrs = 0"]
)
sec7_4_slopes = sp.test(sec7_4, ["female:sat = 0", "female:hsperc = 0", "female:tothrs = 0"])
print(f"Chow F (all female terms) = {sec7_4_chow['statistic']:.2f}, p = {sec7_4_chow['pvalue']:.4f}")
print(f"F (slopes only)           = {sec7_4_slopes['statistic']:.2f}, p = {sec7_4_slopes['pvalue']:.3f}")

# %% [markdown]
# The slopes are the same for men and women; only the intercept differs.
#
# ## Section 7.5 — A linear probability model of women's labor force participation
#
# Stata: `regress inlf nwifeinc educ exper expersq age kidslt6 kidsge6`
# (and the same with `, vce(robust)`)

# %%
mroz = woo.data("mroz")
lpm = "inlf ~ nwifeinc + educ + exper + I(exper**2) + age + kidslt6 + kidsge6"
sec7_5_lpm = sp.regress(lpm, data=mroz)
print(sec7_5_lpm.summary())
fitted = sec7_5_lpm.fitted_values()
print(f"fitted probabilities outside [0, 1]: {((fitted < 0) | (fitted > 1)).sum()}")

# %% [markdown]
# The LPM is heteroskedastic by construction, so robust standard errors
# (Chapter 8) are the safer default; they barely change here:

# %%
sec7_5_lpm_robust = sp.regress(lpm, data=mroz, robust="hc1")
print(sp.regtable(sec7_5_lpm, sec7_5_lpm_robust, model_labels=["usual SE", "robust SE"]))

# %% [markdown]
# ## Example 7.12 — A linear probability model of arrests
#
# Stata:
# ```stata
# gen arr86 = narr86 > 0
# regress arr86 pcnv avgsen tottime ptime86 qemp86
# regress arr86 pcnv avgsen tottime ptime86 qemp86, vce(robust)
# ```

# %%
crime1 = woo.data("crime1")
crime1["arr86"] = (crime1["narr86"] > 0).astype(int)
arr = "arr86 ~ pcnv + avgsen + tottime + ptime86 + qemp86"
ex7_12 = sp.regress(arr, data=crime1)
ex7_12_robust = sp.regress(arr, data=crime1, robust="hc1")
print(sp.regtable(ex7_12, ex7_12_robust, model_labels=["usual SE", "robust SE"]))

# %% [markdown]
# A rise in `pcnv` (proportion of prior arrests that led to conviction) of
# 0.5 lowers the probability of arrest by about 0.077, i.e. 7.7 points.
#
# Adding the race dummies:
#
# Stata: `regress arr86 pcnv avgsen tottime ptime86 qemp86 black hispan`

# %%
ex7_12_race = sp.regress(arr + " + black + hispan", data=crime1)
print(ex7_12_race.params[["black", "hispan"]])

# %% [markdown]
# Black men are about 17 points, and Hispanic men about 10 points, more likely
# to be arrested than the base group, holding the other factors fixed.
#
# ## Section 7.6 — Program evaluation: job training and earnings
#
# A raw comparison suggests that training *lowers* 1998 earnings; controlling
# for prior earnings and demographics reverses the sign.
#
# Stata: `regress earn98 train` and `regress earn98 train earn96 educ age married`

# %%
jtrain98 = woo.data("jtrain98")
sec7_6_simple = sp.regress("earn98 ~ train", data=jtrain98)
sec7_6_controls = sp.regress("earn98 ~ train + earn96 + educ + age + married", data=jtrain98)
print(sp.regtable(sec7_6_simple, sec7_6_controls, model_labels=["no controls", "controls"]))
