# Chan, Koop, Poirier & Tobias, *Bayesian Econometric Methods* — in StatsPAI

<img src="cover.jpg" alt="Cover of Bayesian Econometric Methods" width="180" align="right">

Joshua Chan, Gary Koop, Dale J. Poirier and Justin L. Tobias, *Bayesian
Econometric Methods* (2nd ed., Cambridge University Press, Econometric
Exercises 7, 2019). <https://web.ics.purdue.edu/~jltobias/bayesmethods.html>

Chan, Koop, Poirier and Tobias's worked exercises (Chapters 11–20, the
computational ones) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 39 results compared — 29 identical (✅), 10 MCMC or
Monte Carlo results within Monte Carlo error (🎲), none differ.** Full
report: [`parity/PARITY.md`](parity/PARITY.md).

Most of the book's exercises are MCMC samplers for Bayesian models that
StatsPAI does not have (Bayesian ARCH/GARCH, Markov switching, TAR with an
unknown threshold, SSVS and TVP VARs, ...). For those the
maximum-likelihood or OLS fit of the same model is compared instead (ids
ending in `_mle`, `_ml`, `_ols`), and the Bayesian part is listed under
*Not covered*.

## Run it

```bash
pip install statspai jupytext
python bem_data.py                 # downloads the data once, writes CSV copies for Stata
python ch12_mcmc.py                # or open notebooks/ch12_mcmc.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`do ch12.do` from that
folder, after `python bem_data.py`); [`stata/ck_setup.do`](stata/ck_setup.do)
holds the natural-conjugate posterior in Mata and the loader of the CSV
copies, [`stata/pall.ado`](stata/pall.ado) writes all equations of `e(b)`.
`python tools/compare.py books/chan-koop-bayesian-methods` from the
repository root rebuilds the parity report.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 11 | [Basics of Bayesian computation](ch11_posterior_simulation.py) | [ipynb](notebooks/ch11_posterior_simulation.ipynb) | [do](stata/ch11.do) | 2/2 ✅ |
| 12 | [Posterior simulation via MCMC](ch12_mcmc.py) | [ipynb](notebooks/ch12_mcmc.ipynb) | [do](stata/ch12.do) | 4 ✅ · 2 🎲 |
| 13 | [Hierarchical models](ch13_hierarchical.py) | [ipynb](notebooks/ch13_hierarchical.ipynb) | [do](stata/ch13.do) | 1 ✅ · 1 🎲 |
| 14 | [Latent variable models](ch14_latent_variable.py) | [ipynb](notebooks/ch14_latent_variable.ipynb) | [do](stata/ch14.do) | 6 ✅ · 3 🎲 |
| 15 | [Mixture models](ch15_mixtures.py) | [ipynb](notebooks/ch15_mixtures.ipynb) | [do](stata/ch15.do) | 2/2 ✅ |
| 16 | [Model comparison and BMA](ch16_model_comparison.py) | [ipynb](notebooks/ch16_model_comparison.ipynb) | [do](stata/ch16.do) | 3/3 ✅ |
| 17 | [Univariate time series](ch17_univariate_ts.py) | [ipynb](notebooks/ch17_univariate_ts.ipynb) | [do](stata/ch17.do) | 5 ✅ · 2 🎲 |
| 18 | [State space and Markov switching](ch18_state_space.py) | [ipynb](notebooks/ch18_state_space.ipynb) | [do](stata/ch18.do) | 3/3 ✅ |
| 19 | [Time-varying volatility](ch19_volatility.py) | [ipynb](notebooks/ch19_volatility.ipynb) | [do](stata/ch19.do) | 2/2 ✅ |
| 20 | [Multivariate time series (VAR)](ch20_var.py) | [ipynb](notebooks/ch20_var.ipynb) | [do](stata/ch20.do) | 1 ✅ · 2 🎲 |

What is compared, and how:

- ✅ closed forms and classical fits: the natural-conjugate posterior
  (means, standard deviations, σ², log marginal likelihood) against the
  same formulas in Mata (11.3, 16.3, 17.2); OLS, probit, ordered probit,
  tobit, frontier, FMM, `qreg`, `mixed`, `arima`, `threshold`, `ucm`,
  `mswitch`, `arch` and `var` against the Stata commands.
- 🎲 MCMC: posterior means of `sp.bayes_regress` (normal, probit, tobit),
  `sp.bayes_sur`, `sp.bayes_mixed` and `sp.bvar` (Normal–Wishart and
  Minnesota, StatsPAI 1.48.0) against `bayes:` / `bayesmh` with the book's
  priors, within three Monte Carlo standard errors of the
  difference (StatsPAI's MCSE from `tidy()`, Stata's from
  `bayesstats summary`). 🎲 Monte Carlo: the probabilities of an
  explosive and an oscillating AR(3) (17.1), 200,000 posterior draws on
  each side.
- The book's own printed MCMC numbers differ from both by Monte Carlo
  error, and its simulated data sets were drawn from clock seeds; the same
  designs are drawn once with NumPy in `bem_data.py` and Stata reads the
  same draws.

## Decisions

- **Priors.** Koop's Normal–Gamma prior h ~ Gamma(s0⁻², ν0) is
  σ² ~ IG(ν0/2, ν0 s0²/2): `sigma2_prior=(ν0, ν0 s0²)` in StatsPAI,
  `igamma(ν0/2, ν0 s0²/2)` in Stata. Matlab's `invgamrnd(a, b)` is
  IG(a, 1/b).
- **12.13** is run in its homoskedastic form. The book's
  heteroskedasticity of known form has no StatsPAI sampler; it could be
  written as a log posterior for `sp.bayes_custom` (StatsPAI 1.48.0) and
  for `bayesmh, llf()`, but then both sides would run a hand-written
  likelihood, not a StatsPAI estimator. **12.18**
  uses StatsPAI's default IW(3, 0.02 I) prior on Σ on both sides (the book
  is flat). **13.4** draws 50,000 in Stata against 20,000 in StatsPAI,
  because Stata's Metropolis–Hastings updates of the fixed effects mix
  slowly.
- **12.15–12.16**: Stata's `arima` is run with Newton–Raphson and tight
  tolerances; with its defaults it stops at a point 1e-4 away (same log
  likelihood to 1e-11).
- **14.9**: the tobit's σ is not among the compared terms (the comparison
  tool skips `sigma`); the Bayesian tobit compares σ².
- **16.6 BMA** is run on both sides (g = max(n, K²), uniform model prior,
  50,000 MC³ draws) but not compared: neither side reports a Monte Carlo
  error for an inclusion probability. They agree to about 0.01.
- **20.1**: observations 5–195 as in `VAR.m` (the CSV ends in 24 empty
  rows). The impulse responses are not computed.
- **20.2**: the Minnesota prior of `bvar_minnesota.m` in `sp.bvar`'s and
  Stata's parameters (λ₁ = λ₂ = √0.5, λ₃ = 1, λ₄ = 10/√0.5, prior mean 0).
  Both fix Σ at the AR variances; the book's code puts the OLS covariance
  of the VAR in the likelihood, so its printed numbers differ a little.
  StatsPAI's posterior is exact, Stata's is sampled.

## Not covered

No StatsPAI function (listed in the notes on StatsPAI): the Gibbs sampler
for a bivariate normal and the slice samplers (12.3–12.4); the Poisson
change point (12.7); heteroskedasticity of known form, Student-t errors
with unknown ν, AR(p) and MA(1) errors and inequality constraints as
Bayesian models (12.13–12.17); convergence diagnostics (12.19);
centred/non-centred parameterisations and the smoothness-prior
nonparametric regression (13.6–13.7); the ordered treatment model, the
Bayesian stochastic frontier and the Bayesian two-part model
(14.13–14.15); the missing-data sampler (14.19); skew-normal regression
(15.9); Gelfand–Dey and Chib marginal likelihoods (16.3) and Smith–Kohn
selection (16.9); the TAR with an unknown threshold (17.2–17.3) and the
Sims–Uhlig experiment; the UC output gap, the dynamic factor model and
Bayesian Markov switching (18.2, 18.4, 18.5); UC-SV, SV-in-mean and
Bayesian ARCH/GARCH (19.2, 19.4–19.5); SSVS-VAR, TVP-VAR and VAR-SV
(20.5–20.7).

StatsPAI runs it but Stata has no counterpart: the Bayesian ordered probit
(14.5, cut-point priors differ), the multinomial probit (14.7), the normal
mixtures by Gibbs (15.5, 15.7), the Bayesian quantile regression (15.11),
SSVS and the Bayesian LASSO (16.7–16.8), the local level model by Gibbs
(18.1, run in the notebook) and stochastic volatility (19.1).

Data not available: 12.6 needs `lightbulbdata.mat`, which the authors'
site does not publish. Chapter 11's other exercises (11.2, 11.7, 11.12) are
sampler demonstrations with no estimator to compare. Plots are not
reproduced.

## Data

```bash
pip install -r ../../requirements.txt
python bem_data.py      # downloads the data once into ~/.cache/bem-data
```

```python
from bem_data import read
hprice = read("hprice")
```

The book is a set of exercises with worked solutions. The computational ones
(Chapters 11–20) come with Matlab programs and data, linked from one page per
chapter on the authors' site. [`bem_data.py`](bem_data.py) downloads the 26
data files that the programs load (1.3 MB; identical copies in several
exercise folders are downloaded once) and reads them the way Matlab's `load`
does, with column names where the authors give them.

| Ch. | Data sets |
|---:|---|
| 12 | `coaldata` (coal-mining disasters, 112 × 1), `hprice` (house prices, 546 × 12), `yankees` (97 × 8), `raw_cigdata` (production function, 39 × 4), `lightbulbdata` (1000 × 2) |
| 13 | `rats` (rat growth, 30 × 6) |
| 14 | `affdata2` (affairs, 601 × 15), `healthdata` (drinking and health, 1122 × 12), `tobit_data` (2477 × 7), `tradedata` (3081 × 1) |
| 15 | `responses` (17 × 30), `wages` (1000 × 1), `acsdata` (wage and education, 888 × 2) |
| 16 | `growth` (Fernández, Ley & Steel growth data, 72 countries × 42) |
| 17 | `realgdp` (US real GDP, 234 × 2) |
| 18 | `uspce_2015q4`, `usgdp_2015q4`, `freddata_q` (225 × 257), `usgdp` |
| 19 | `audusd`, `uscpi_2015q4`, `dff`, `sp500`, `nyse` |
| 20 | `us_macrodata` (inflation, unemployment, Fed funds, 219 × 4), `us_macrodata1` |

`path(name)` gives the raw file. The chapter scripts use `table(name)`, the
analysis tables built from them (cleaned as the authors' programs clean
them, with column names, and the simulated data sets the programs draw);
`python bem_data.py` also writes these as CSV files to
`~/.cache/bem-data/csv` for the Stata do-files. `growth` is reshaped from 6 lines per
country to one row, as `ch16q3.m` does.

The authors' server uses a root certificate ("SSL.com TLS RSA Root CA 2022")
that older system trust stores lack, macOS's included. The module then
retries with the `certifi` bundle, or with `curl` if `certifi` is not
installed.

## Original code

[`original/`](original/) holds the 112 Matlab files linked from the chapter
pages, in one folder per chapter (`ch11/` … `ch20/`; the folders of the
Chapter 17–20 exercises follow the site's `code_for_exercise_k/` layout),
plus the read-me of the health data. They include the shared helper
functions (random number generators, densities, samplers) that each page
lists.

## Gaps

- Some programs load files that the site does not publish: `prod_function`,
  `nonparm_data`, `ordprob_dat`, `health_clean`, `stoch_front.out`,
  `postvar.out`, `ch2q2.out`, `ch17q7.out`. Each is written by one of the
  authors' programs (`clean_prodfun.m`, `gen_nonpdata.m`, `ord_prob.m`,
  `clean_healthdata.m`, `ch14q13dgp.m`, a first run of `ch13q2_000.m`,
  `ch11q3a.m`, a first run of the Chapter 19 `ARCH.m`), so they have to be
  rebuilt by running those programs; several are simulated. `table()`
  rebuilds the ones the port uses (`prodfun`, `ordprob`, `stochfront`,
  `ch2q2`) in Python, the simulated ones with fixed NumPy seeds.
- Chapters 1–10 are analytical exercises with no code or data.
- The two Chapter 20 spreadsheets (`US_macrodata.xls`, `macrodata_Q.xls`)
  are not used by any program and are not downloaded.
