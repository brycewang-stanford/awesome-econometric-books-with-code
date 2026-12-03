# %% [markdown]
# # Chapter 22 — Disentangling mixture distributions with a binary IV
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 22, redone
# in Python. The book's R code is
# [`original/chapter22.R`](original/chapter22.R); the Stata reference run is
# [`stata/ch22.do`](stata/ch22.do).
#
# With binary Z, D and Y, monotonicity and the exclusion restrictions identify
# the shares of compliers, never-takers and always-takers and the mean outcome
# of each stratum from the eight counts n_zdy. Plain arithmetic: StatsPAI has
# no function for it, nor is one needed.

# %%
from dnfit import scalars


def iv_binary(n111, n110, n101, n100, n011, n010, n001, n000):
    """n_zdy: counts by assignment z, treatment received d and outcome y."""
    n_tr = n111 + n110 + n101 + n100
    n_co = n011 + n010 + n001 + n000
    pi_n = (n101 + n100) / n_tr
    pi_a = (n011 + n010) / n_co
    pi_c = 1 - pi_n - pi_a
    mean_y_11 = n111 / (n111 + n110)
    mean_y_10 = n101 / (n101 + n100)
    mean_y_01 = n011 / (n011 + n010)
    mean_y_00 = n001 / (n001 + n000)
    mu_n1 = mu_n0 = mean_y_10
    mu_a0 = mu_a1 = mean_y_01
    mu_c1 = ((pi_c + pi_a) * mean_y_11 - pi_a * mu_a1) / pi_c
    mu_c0 = ((pi_c + pi_n) * mean_y_00 - pi_n * mu_n0) / pi_c
    return dict(pi_c=pi_c, pi_n=pi_n, pi_a=pi_a, mu_c1=mu_c1, mu_c0=mu_c0,
                mu_n1=mu_n1, mu_n0=mu_n0, mu_a1=mu_a1, mu_a0=mu_a0, tau_c=mu_c1 - mu_c0)


# %% [markdown]
# ## 22.4 Two examples
#
# The investigators' study and the flu-shot encouragement experiment.

# %%
investigators = iv_binary(107, 42, 68, 42, 24, 8, 131, 79)
flu = iv_binary(31, 422, 84, 935, 30, 233, 99, 1027)
sec22_4_investigators = scalars(**investigators)
sec22_4_flu = scalars(**flu)
for k in investigators:
    print(f"{k:6s} {investigators[k]: .4f} {flu[k]: .4f}")
