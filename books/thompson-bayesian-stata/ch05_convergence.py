# %% [markdown]
# # Chapter 5 — Assessing convergence
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 5. Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (the author's `mcmc*` programs) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `mcmcstats theta` (mean, sd, median, 95% interval) | `sp.mcmc_summary(chain)` | `summarize` and type-7 quantiles (`pchain.ado`) |
# | `mcmcac theta` (autocorrelations) | `sp.corrgram(chain, lags=10)` | `corrgram theta, lags(10)` |
# | `mcmcbgr theta, chain(chain)` (Brooks–Gelman–Rubin) | `sp.gelman_rubin([chain1, chain2, chain3])` | coda's `gelman.diag` formula in Mata |
# | `mcmcgeweke theta` | `sp.geweke_diag(chain)` | — (printed only) |
# | `mcmcrun logpost` for the beta-blocker model (Section 5.6) | `sp.bayes_custom(logpost, ...)` | `bayesmh y, likelihood(llf(...))` |
#
# **The chains.** Sections 5.2–5.4 analyse artificial AR(1) chains
# (mean 5, sd 1, autocorrelation 0 or 0.8, with and without an early
# drift) that the do-file draws with Stata's random numbers. The port draws
# them once with NumPy (`bas_data.sim_chains`, the book's seed) and Stata
# reads the same draws, so every comparison here is between two summaries
# of one chain and is exact (✅); the numbers differ from the book's
# because the draws do. Section 5.6 summarises the stored chain
# `betablocker_mcmc` (5,000 draws of 24 parameters) that comes with the
# book: these are the book's numbers.
#
# **Definitions.** `sp.mcmc_summary` reports coda's summaries: sd with
# divisor n − 1 and R's default (type 7) quantiles. The author's
# `mcmcstats` uses Stata's `centile` (a different interpolation) and an
# AR(1) (`prais`) standard error of the mean; `sp.mcmc_summary`'s
# `ts_se` is coda's spectral standard error. The quantiles are compared
# with the type-7 definition on both sides; the standard errors of the
# mean are printed, not compared. The Brooks–Gelman–Rubin factor is coda's
# (Gelman and Rubin 1992 with the Brooks–Gelman degrees-of-freedom
# correction, on the whole chains), which `stata/ch05.do` computes in Mata;
# the author's `mcmcbgr` plots Brooks and Gelman's interval version
# instead.
#
# **Not covered.** `mcmcgeweke` (the author's version uses AR(1) standard
# errors, `sp.geweke_diag` coda's spectral density at zero: printed only);
# `mcmclength`, `mcmcsection`, `mcmccusum`, `mcmctrace` (plots and run-length
# rules).
#
# Original code for this chapter: [`chapter5.do`](original/bas/do/chapter5.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.special import expit

from bas_data import read, sim_chains
from basfit import Fit, chain_stats, scalars

chains = sim_chains()
short, long, three = chains["short"], chains["long"], chains["three"]

# %% [markdown]
# ## Section 5.2 — four artificial chains (Figures 5.1–5.4)

# %%
sec5_2_c1 = chain_stats(short["c1"])
sec5_2_c2 = chain_stats(short["c2"])
sec5_2_c3 = chain_stats(short["c3"])
sec5_2_c4 = chain_stats(short["c4"])
print(sp.mcmc_summary(short))

# %% [markdown]
# ## Section 5.2 — Geweke's test on the drifting chain (printed only)

# %%
print(sp.geweke_diag(short["c4"]).table)

# %% [markdown]
# ## Section 5.3 — a long autocorrelated chain and its autocorrelations (Figure 5.6)
#
# Stata: `corrgram theta, lags(10)`.

# %%
sec5_3_long = chain_stats(long["theta"])
ac = sp.corrgram(long["theta"], lags=10)
print(ac)
sec5_3_ac = scalars(**{f"ac{k}": v for k, v in zip(range(1, 11), ac["AC"].to_numpy())})
print(sp.mcmc_summary(long), sp.mcmc_ess(long), sep="\n")

# %% [markdown]
# ## Section 5.4 — three chains: Gelman–Rubin (Figures 5.7, 5.8)

# %%
sec5_4_c1 = chain_stats(three["theta1"])
sec5_4_c2 = chain_stats(three["theta2"])
sec5_4_c3 = chain_stats(three["theta3"])
gr = sp.gelman_rubin([three[c].to_numpy() for c in three])
print(gr.table)
sec5_4_bgr = scalars(psrf=gr.table["psrf"].iloc[0], upper=gr.table["upper"].iloc[0])
gr2 = sp.gelman_rubin([three[c].to_numpy()[500:] for c in three])
sec5_4_bgr_late = scalars(psrf=gr2.table["psrf"].iloc[0], upper=gr2.table["upper"].iloc[0])
print(gr2.table)

# %% [markdown]
# ## Section 5.6 — the stored beta-blocker chain
#
# `betablocker_mcmc`: the book's 5,000 draws of the 22 trial risks `p1`–`p22`,
# the odds ratio `phi` and the log posterior. Stata: `summarize` and
# type-7 quantiles of each column.

# %%
bb = read("betablocker_mcmc")
summ = sp.mcmc_summary(bb, quantiles=(0.025, 0.5, 0.975))
print(summ)
sec5_6_mean = scalars(**summ["mean"].to_dict())
sec5_6_sd = scalars(**summ["sd"].to_dict())
sec5_6_q025 = scalars(**summ["q2.5"].to_dict())
sec5_6_q50 = scalars(**summ["q50"].to_dict())
sec5_6_q975 = scalars(**summ["q97.5"].to_dict())

# %% [markdown]
# ## Section 5.6 — the beta-blocker model, sampled again
#
# The book's `logpost`: in trial i the control deaths y0ᵢ ~ Bin(n0ᵢ, pᵢ)
# and the treated deaths y1ᵢ ~ Bin(n1ᵢ, φ pᵢ), with priors pᵢ ~ Beta(4, 36)
# and φ ~ Gamma(2, scale 0.5), 23 parameters. `sp.bayes_custom` samples
# (logit pᵢ, log φ) with one multivariate random-walk proposal (200,000
# draws); Stata's `bayesmh` takes the same log likelihood as an `llf()`
# expression on the 44 trial arms, with one Metropolis block per
# parameter as in the book's `mcmcrun` (50,000 draws). The posterior means
# of the 22 risks and φ are compared within three Monte Carlo standard
# errors.
#
# ```stata
# mcmcrun logpost theta using temp/temp.csv, ///
#     samp(22(mhstrnc , sd(sigma) lb(0) ub(1)) (mhslogn , sd(sigma)) ) ///
#     burn(1000) adapt update(25000) savelogp thin(5) par(p1-p22 phi)
# ```

# %%
bbd = read("betablocker")
y0, n0, y1, n1 = (bbd[c].to_numpy(float) for c in ("y0", "n0", "y1", "n1"))


def bb_logpost(th):
    p, phi = expit(th[:22]), np.exp(th[22])
    q = phi * p
    if np.any(q >= 1):
        return -np.inf
    loglik = np.sum(y0 * np.log(p) + (n0 - y0) * np.log1p(-p) + y1 * np.log(q) + (n1 - y1) * np.log1p(-q))
    logprior = np.sum(3 * np.log(p) + 35 * np.log1p(-p)) + np.log(phi) - 2 * phi
    return loglik + logprior + np.sum(np.log(p) + np.log1p(-p)) + np.log(phi)    # + Jacobians


bbfit = sp.bayes_custom(bb_logpost, {**{f"lp{i}": np.log(0.1 / 0.9) for i in range(1, 23)}, "lphi": 0.0},
                        draws=200000, burnin=5000, seed=386719)
bdr = bbfit.draws
bdr = pd.concat([expit(bdr.iloc[:, :22]).set_axis([f"p{i}" for i in range(1, 23)], axis=1),
                 np.exp(bdr["lphi"]).rename("phi")], axis=1)
summ56 = pd.concat({c: sp.mcmc_summary(bdr[c].to_numpy()).iloc[0] for c in bdr}, axis=1).T
sec5_6_bayes = Fit(summ56["mean"].astype(float), summ56["sd"].astype(float), 2 * len(bbd))
mcse5_6 = summ56["ts_se"].astype(float).to_dict()
summ56[["mean", "sd", "ts_se", "q2.5", "q97.5"]]

# %%
PARITY_MCMC = {"sec5_6_bayes": mcse5_6}
