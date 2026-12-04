# %% [markdown]
# # Chapter 5 — Estimation and hypothesis testing: the CAPM
#
# *Python Guide*, Chapter 5: Ford's monthly excess return on the excess
# return of the S&P 500, and a test that beta is one. Stata reference:
# [`stata/ch05.do`](stata/ch05.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress erford ersandp` | `sp.regress("erford ~ ersandp", data=df)` |
# | `test ersandp = 1` | `sp.test(fit, "ersandp = 1")` |
#
# Original code for this chapter:
# [`CAPM.py`](original/src/chapter-05-the-CAPM/CAPM.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp

import bf_data

# %%
df = bf_data.capm()
print(df.head())
fig, ax = plt.subplots(1, 2, figsize=(10, 3.5))
df[["ersandp", "erford"]].plot(ax=ax[0])
ax[1].scatter(df["ersandp"], df["erford"], s=8)
ax[1].set_xlabel("ersandp")
ax[1].set_ylabel("erford")
plt.show()

# %%
sec5_1_capm = sp.regress("erford ~ ersandp", data=df)
print(sec5_1_capm.summary())
sec5_2_beta1_F = sp.test(sec5_1_capm, "ersandp = 1")
print(sec5_2_beta1_F)
