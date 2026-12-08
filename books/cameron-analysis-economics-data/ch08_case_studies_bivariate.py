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
# # Chapter 8 — Case studies for bivariate regression
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): health outcomes
# and health spending across 34 OECD countries, the CAPM beta of Coca-Cola,
# and Okun's law for the US. The Stata reference run is
# [`stata/ch08.do`](stata/ch08.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress y x [if ...], vce(robust)` | `sp.regress("y ~ x", data=d[...], robust="hc1")` |
# | `test x = 1` | `sp.test(m, "x = 1")` |
# | `newey y x, lag(13)` | `sp.regress("y ~ x", data=d, robust="newey", hac_lags=13)` |
# | `correlate x l.x` | pandas `shift(1)` on the time-ordered data |
# | `corrgram x, lag(10)` | `sp.corrgram(d, "x", lags=10)` |
#
# The numbers are the book's (Table 8.3: Coca-Cola beta 0.6063 with
# standard error 0.0634; Okun's law slope −1.5875).
#
# **Not covered.** The figures.
#
# Original code for this chapter: [`aed_ch08.do`](original/stata/aed_ch08.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import cg, scalars, summ, test_dict

# %% [markdown]
# ## 8.1 Health outcomes across countries (Table 8.1, Figure 8.1)

# %%
health = read("health2009")
sec8_1_summ = summ(health, ["gdppc", "hlthpc", "hlthgdp", "lifeexp", "infmort"])
sec8_1_life = sp.regress("lifeexp ~ hlthpc", data=health)
sec8_1_life_rob = sp.regress("lifeexp ~ hlthpc", data=health, robust="hc1")
nous = health[health["code"] != "USA"]
sec8_1_life_nous = sp.regress("lifeexp ~ hlthpc", data=nous)
sec8_1_life_nous_rob = sp.regress("lifeexp ~ hlthpc", data=nous, robust="hc1")
sec8_1_inf = sp.regress("infmort ~ hlthpc", data=health)
sec8_1_inf_rob = sp.regress("infmort ~ hlthpc", data=health, robust="hc1")
print(sp.regtable(sec8_1_life, sec8_1_life_rob, sec8_1_life_nous, sec8_1_inf))

# %% [markdown]
# ## 8.2 Health expenditures across countries (Table 8.2, Figure 8.2)

# %%
sec8_2_spend = sp.regress("hlthpc ~ gdppc", data=health)
sec8_2_spend_rob = sp.regress("hlthpc ~ gdppc", data=health, robust="hc1")
sub = health[(health["code"] != "USA") & (health["code"] != "LUX")]
sec8_2_spend_sub = sp.regress("hlthpc ~ gdppc", data=sub)
sec8_2_spend_sub_rob = sp.regress("hlthpc ~ gdppc", data=sub, robust="hc1")
sec8_2_loglog = sp.regress("lnhlthpc ~ lngdppc", data=health)
sec8_2_test = test_dict(sp.test(sec8_2_loglog, "lngdppc = 1"))
sec8_2_loglog_rob = sp.regress("lnhlthpc ~ lngdppc", data=health, robust="hc1")
print(sp.regtable(sec8_2_spend, sec8_2_spend_sub, sec8_2_loglog))

# %% [markdown]
# ## 8.3 The CAPM: Coca-Cola (Table 8.3, Figure 8.3)
#
# Monthly excess returns, 1983–2012. The robust-regression residuals are
# autocorrelated (first-order correlation), so the book also reports
# Newey–West standard errors with 13 lags.

# %%
capm = read("capm").sort_values("date").reset_index(drop=True)
sec8_3_summ = summ(capm, ["rm", "rf", "rko", "rtgt", "rwmt", "rm_rf", "rko_rf", "rtgt_rf", "rwmt_rf"])
sec8_3_ko = sp.regress("rko_rf ~ rm_rf", data=capm)
print(sec8_3_ko.summary())
sec8_3_test = test_dict(sp.test(sec8_3_ko, "rm_rf = 1"))
sec8_3_ko_rob = sp.regress("rko_rf ~ rm_rf", data=capm, robust="hc1")
res = pd.Series(np.asarray(sec8_3_ko_rob.residuals(), float))
sec8_3_rescorr = scalars(corr=res.corr(res.shift(1)))
sec8_3_ko_newey = sp.regress("rko_rf ~ rm_rf", data=capm, robust="newey", hac_lags=13)

# %% [markdown]
# ## 8.4 Output and unemployment in the US: Okun's law (Table 8.4, Figure 8.4)

# %%
gdp = read("gdpunemploy").sort_values("year").reset_index(drop=True)
sec8_4_summ = summ(gdp, ["rgdpgrowth", "uratechange"])
sec8_4_okun = sp.regress("rgdpgrowth ~ uratechange", data=gdp)
sec8_4_test = test_dict(sp.test(sec8_4_okun, "uratechange = -2"))
sec8_4_corr_level = scalars(corr=gdp["rgdp"].corr(gdp["rgdp"].shift(1)))
sec8_4_corrgram_level = cg(sp.corrgram(gdp, "rgdp", lags=10))
sec8_4_corr_growth = scalars(corr=gdp["rgdpgrowth"].corr(gdp["rgdpgrowth"].shift(1)))
sec8_4_corrgram_growth = cg(sp.corrgram(gdp, "rgdpgrowth", lags=10))
print(sp.corrgram(gdp, "rgdpgrowth", lags=10).round(3))
sec8_4_okun_newey = sp.regress("rgdpgrowth ~ uratechange", data=gdp, robust="newey", hac_lags=5)
sec8_4_okun_rob = sp.regress("rgdpgrowth ~ uratechange", data=gdp, robust="hc1")
print(sp.regtable(sec8_4_okun, sec8_4_okun_newey, sec8_4_okun_rob))
