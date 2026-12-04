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
# # Chapter 11 — Regression with a Binary Dependent Variable
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): race and
# mortgage lending in the Boston HMDA data (equations 11.1–11.10, Tables
# 11.1–11.2), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# Original code for this chapter: [`ch11.do`](original/ch11/ch11.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import expit
from scipy.stats import norm
from sw_data import read_data
from swfit import scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
h = read_data("hmda_sw")
h["deny"] = (h.s7 == 3).astype(float)
h["pi_rat"] = f32(h.s46 / 100)
h["black"] = (h.s13 == 3).astype(float)
sec11_0_black = scalars(mean=h.deny[h.black == 1].mean(), N=(h.black == 1).sum())
sec11_0_white = scalars(mean=h.deny[h.black == 0].mean(), N=(h.black == 0).sum())

# %% [markdown]
# ## Equations 11.1–11.10 — Linear probability, probit and logit

# %%
sec11_1_lpm = sp.regress("deny ~ pi_rat", data=h, robust="hc1")
sec11_1_lpm_black = sp.regress("deny ~ pi_rat + black", data=h, robust="hc1")
sec11_2_probit = sp.probit("deny ~ pi_rat", data=h, robust="robust")
sec11_2_probit_black = sp.probit("deny ~ pi_rat + black", data=h, robust="robust")
sec11_3_logit = sp.logit("deny ~ pi_rat + black", data=h, robust="robust")
print(sec11_3_logit.summary())

# %% [markdown]
# ## Table 11.1 — Variables

# %%
h["hse_inc"] = f32(h.s45 / 100)
h["loan_val"] = f32(h.s6 / h.s50)
h["ccred"], h["mcred"] = h.s43, h.s42
h["pubrec"] = (h.s44 > 0).astype(float)
h["denpmi"] = (h.s53 == 1).astype(float)
h["selfemp"] = (h.s27a == 1).astype(float)
h["married"] = (h.s23a == "M").astype(float)
h["single"] = (h.married == 0).astype(float)
h["hischl"] = (h.school >= 12).astype(float)
h["probunmp"] = h.uria
h["condo"] = (h.s51 == 1).astype(float)
sec11_4_summ = summ(h, ["pi_rat", "hse_inc", "loan_val", "ccred", "mcred", "pubrec", "denpmi", "selfemp",
                        "single", "hischl", "probunmp", "condo", "black", "deny"])
h["ltv_med"] = ((h.loan_val >= 0.80) & (h.loan_val <= 0.95)).astype(float)
h["ltv_high"] = (h.loan_val > 0.95).astype(float)
h["blk_pi"] = f32(h.black * h.pi_rat)
h["blk_hse"] = f32(h.black * h.hse_inc)
for j in range(3, 7):
    h[f"ccred{j}"] = (h.ccred == j).astype(float)
h["mcred3"], h["mcred4"] = (h.mcred == 3).astype(float), (h.mcred == 4).astype(float)
sec11_5_summ = summ(h, ["deny", "black", "pi_rat", "hse_inc", "ltv_med", "ltv_high", "ccred", "mcred",
                        "mcred3", "mcred4", "ccred3", "ccred4", "ccred5", "ccred6", "condo"])

# %% [markdown]
# ## Table 11.2 — Mortgage denial regressions

# %%
base = ["black", "pi_rat", "hse_inc", "ltv_med", "ltv_high", "ccred", "mcred", "pubrec", "denpmi", "selfemp"]
x4 = base + ["single", "hischl", "probunmp"]
x5 = x4 + ["mcred3", "mcred4", "ccred3", "ccred4", "ccred5", "ccred6", "condo"]
x6 = x4 + ["blk_pi", "blk_hse"]
f = lambda xs: "deny ~ " + " + ".join(xs)
sec11_6_col1 = sp.regress(f(base), data=h, robust="hc1")
sec11_6_col2 = sp.logit(f(base), data=h, robust="robust")
sec11_6_col3 = sp.probit(f(base), data=h, robust="robust")


def chi2(res, terms):
    t = sp.test(res, terms)
    return scalars(chi2=t["chi2"], p=t["pvalue"])


sec11_6_col4_oim = sp.probit(f(x4), data=h)
sec11_6_col4_t_oim = chi2(sec11_6_col4_oim, "single hischl probunmp")
sec11_6_col4 = sp.probit(f(x4), data=h, robust="robust")
sec11_6_col4_t = chi2(sec11_6_col4, "single hischl probunmp")
oim5 = sp.probit(f(x5), data=h)
sec11_6_col5 = sp.probit(f(x5), data=h, robust="robust")
groups5 = ["single hischl probunmp", "mcred3 mcred4 ccred3 ccred4 ccred5 ccred6", "condo"]
for i, g in enumerate(groups5, start=1):
    globals()[f"sec11_6_col5_t{i}_oim"] = chi2(oim5, g)
    globals()[f"sec11_6_col5_t{i}"] = chi2(sec11_6_col5, g)
oim6 = sp.probit(f(x6), data=h)
sec11_6_col6 = sp.probit(f(x6), data=h, robust="robust")
for i, g in enumerate(["single hischl probunmp", "black blk_pi blk_hse", "blk_pi blk_hse"], start=1):
    globals()[f"sec11_6_col6_t{i}_oim"] = chi2(oim6, g)
    globals()[f"sec11_6_col6_t{i}"] = chi2(sec11_6_col6, g)
print(pd.DataFrame({f"({k})": m.params for k, m in enumerate(
    [sec11_6_col1, sec11_6_col2, sec11_6_col3, sec11_6_col4, sec11_6_col5, sec11_6_col6], start=1)}).round(3).astype(object).fillna(""))

# %% [markdown]
# ### Predicted denial probabilities, white and black applicants at the means

# %%
means = dict(black=0, pi_rat=.3308136, hse_inc=.2553461, ltv_med=.3743697, ltv_high=.0323529, ccred=2.116387,
             mcred=1.721008, pubrec=.0735294, denpmi=.0201681, selfemp=.1163866, single=.3932773,
             hischl=.9836134, probunmp=3.774496, mcred3=.0172269, mcred4=.0088235, ccred3=.0529412,
             ccred4=.0323529, ccred5=.0764706, ccred6=.0844538, condo=.2882353)
for k, m, link in [(2, sec11_6_col2, expit), (3, sec11_6_col3, norm.cdf), (4, sec11_6_col4, norm.cdf),
                   (5, sec11_6_col5, norm.cdf), (6, sec11_6_col6, norm.cdf)]:
    b = m.params
    const = b.index[0]
    z0 = b[const] + sum(b[v] * means[v] for v in b.index if v in means)
    z1 = z0 + b["black"]
    if k == 6:
        z1 += b["blk_pi"] * .3308136 + b["blk_hse"] * .2553461
    globals()[f"sec11_7_col{k}"] = scalars(white=link(z0), black=link(z1))
    print(f"column ({k}): white {link(z0):.3f}, black {link(z1):.3f}, difference {link(z1) - link(z0):.3f}")
