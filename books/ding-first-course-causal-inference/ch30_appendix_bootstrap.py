# %% [markdown]
# # Appendix A1 — The bootstrap (numbered 30 here)
#
# Peng Ding, *A First Course in Causal Inference* (2024), Appendix A1 (the
# bootstrap), redone in Python. The book's R code is
# [`original/chapterA1.R`](original/chapterA1.R); the Stata reference run is
# [`stata/ch30.do`](stata/ch30.do).
#
# 500 samples of 100 draws from N(1, 1): the sample mean, its estimated
# variance var(Y)/n, and the bootstrap variance of the mean over 200
# resamples. On average the three agree with the truth, 1 and 1/100. The
# samples are saved for the Stata run, which reproduces the first two
# columns; the bootstrap resamples (500 × 200 × 100) are drawn here only.

# %%
import numpy as np

from dn_data import save_draws
from dnfit import scalars

rng = np.random.default_rng(30)
n, MC, n_boot = 100, 500, 200
Y = rng.normal(1, 1, (MC, n))
save_draws("ch30_y", Y)
boot_var = np.array([Y[m][rng.integers(0, n, (n_boot, n))].mean(1).var(ddof=1) for m in range(MC)])
res = np.array([Y.mean(1).mean(), (Y.var(1, ddof=1) / n).mean(), boot_var.mean()])
print(res)
sec30_1_bootstrap = scalars(mean=res[0], var_hat=res[1])
