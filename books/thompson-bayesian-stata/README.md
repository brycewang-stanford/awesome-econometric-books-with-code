# Thompson, *Bayesian Analysis with Stata* — in StatsPAI

<img src="cover.jpg" alt="Cover of Bayesian Analysis with Stata" width="180" align="right">

John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014).
<https://www.stata-press.com/books/bayesian-analysis-with-stata/>
The author's do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18.

**Parity with Stata: 49 results; the 41 deterministic ones are identical
(within 1e-4) and the 8 MCMC posterior means agree within Monte Carlo
error (🎲); none differ.** Full report: [`parity/PARITY.md`](parity/PARITY.md);
notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-thompson-bayesian-stata-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-thompson-bayesian-stata-done.md).

The book predates Stata's own `bayes` commands: its examples run the
author's Mata samplers (`mcmcrun`, `mhs*`, `gbs*`) or WinBUGS/OpenBUGS. The
port fits the same models with StatsPAI's samplers and compares them in
three ways:

- **Deterministic anchors (✅)**: grid posteriors, conjugate closed forms,
  maximum-likelihood fits (the posterior mode under flat priors), and
  summaries of one stored chain computed on both sides.
- **Same chain, two summaries (✅)**: Chapter 5's chains (the book's stored
  `betablocker_mcmc` and artificial AR(1) chains written once by NumPy) are
  summarised by `sp.mcmc_summary`, `sp.corrgram` and `sp.gelman_rubin` and
  by the same definitions in Stata.
- **Two samplers (🎲)**: StatsPAI's posterior means against Stata 18's
  `bayes:`/`bayesmh` (or, for the Bayesian lasso, the book's own Mata
  sampler) with the same priors, within three Monte Carlo standard errors
  of the difference, 3·√(MCSE_StatsPAI² + MCSE_Stata²)
  (`PARITY_MCMC` in each script).

## Run it

```bash
pip install statspai jupytext
python bas_data.py                  # downloads the data once; writes CSV copies for Stata
python ch05_convergence.py          # or open notebooks/ch05_convergence.ipynb
```

```python
from bas_data import read
df = read("polyp")
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata`, then
`do chNN.do` after `python bas_data.py`); they write
`parity/stata_results/chNN.csv`, and `python tools/compare.py
books/thompson-bayesian-stata` (from the repository root) writes the report.
Helpers: [`basfit.py`](basfit.py) (named numbers for the report, chain
summaries, grid posteriors), [`stata/pchain.ado`](stata/pchain.ado) (mean,
sd and type-7 quantiles of a chain) and [`stata/pnum.ado`](stata/pnum.ado).

## Data

Stata Press publishes the book's do-files, data and the author's packages as one zip file on the
support page, <https://www.stata-press.com/data/bas.html> (`bas.zip`).
[`bas_data.py`](bas_data.py) downloads it into `~/.cache/bas-data` (or `$BAS_CACHE`) and keeps
its `data/` folder. `dudongs.txt` (Chapter 8) is in WinBUGS list format; `read("dudongs")`
returns its vectors `x` and `Y` as columns. Stata value labels are not applied unless
`read(name, labels=True)`. Data the do-files simulate (the chains of Chapter 5, the binomial
data of Chapter 7) or type in (the 3 × 5 table of Chapter 6) are made by `bas_data.sim_chains`,
`sim_logit` and `ordinal_table`; `python bas_data.py` writes them to `<cache>/csv/` so Stata
reads the same numbers.

| Data set | Rows × columns |
|---|---|
| `asthma` | 1,037 × 7 |
| `betablocker` | 22 × 4 |
| `betablocker_mcmc` | 5,000 × 24 |
| `broomrape` | 21 × 4 |
| `diabetes` | 442 × 11 |
| `dudongs` | 27 × 2 |
| `gene` | 4,360 × 13 |
| `hungarian_all` | 294 × 80 |
| `jaw` | 20 × 9 |
| `larynx` | 432 × 8 |
| `oman` | 438 × 15 |
| `polyp` | 20 × 3 |
| `salm` | 18 × 2 |
| `salmplus` | 18 × 4 |
| `shoulder` | 24 × 2 |
| `swiss` | 123 × 3 |

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Bayesian calculations](ch02_bayesian_calculations.py) | [ipynb](notebooks/ch02_bayesian_calculations.ipynb) | [do](stata/ch02.do) | 6 ✅ · 1 🎲 |
| 3 | [Metropolis–Hastings: polyp counts](ch03_metropolis_hastings.py) | [ipynb](notebooks/ch03_metropolis_hastings.ipynb) | [do](stata/ch03.do) | 3 ✅ · 1 🎲 |
| 4 | [Gibbs sampling: shoulder pain](ch04_gibbs_sampling.py) | [ipynb](notebooks/ch04_gibbs_sampling.ipynb) | [do](stata/ch04.do) | 2 ✅ · 2 🎲 |
| 5 | [Assessing convergence](ch05_convergence.py) | [ipynb](notebooks/ch05_convergence.ipynb) | [do](stata/ch05.do) | 16/16 ✅ |
| 6 | [Validating the code: ordinal regression](ch06_ordinal.py) | [ipynb](notebooks/ch06_ordinal.ipynb) | [do](stata/ch06.do) | 2/2 ✅ |
| 7 | [Logistic regression and plate random effects](ch07_logistic.py) | [ipynb](notebooks/ch07_logistic.ipynb) | [do](stata/ch07.do) | 3 ✅ · 2 🎲 |
| 8 | [WinBUGS: the dugongs growth curve](ch08_nonlinear.py) | [ipynb](notebooks/ch08_nonlinear.ipynb) | [do](stata/ch08.do) | 2/2 ✅ |
| 9 | [Model checking: salmonella](ch09_model_checking.py) | [ipynb](notebooks/ch09_model_checking.ipynb) | [do](stata/ch09.do) | 3/3 ✅ |
| 10 | [Bayes factors: neural tube defects](ch10_bayes_factors.py) | [ipynb](notebooks/ch10_bayes_factors.ipynb) | [do](stata/ch10.do) | 1 ✅ · 1 🎲 |
| 11 | [Case studies: larynx cancer rates](ch11_case_studies.py) | [ipynb](notebooks/ch11_case_studies.ipynb) | [do](stata/ch11.do) | 2/2 ✅ |
| 12 | [Writing programs: the Bayesian lasso](ch12_bayesian_lasso.py) | [ipynb](notebooks/ch12_bayesian_lasso.ipynb) | [do](stata/ch12.do) | 1 ✅ · 1 🎲 |

Chapter 1 (two figures) is not covered.

What the 🎲 results are: posterior means of the normal regression with
informative priors (Ch. 2), the Poisson rate (Ch. 3), the Gibbs-sampled
regression and the Laplace (median) regression (Ch. 4), the logistic
regression and the random-effects logit of the broomrape data (Ch. 7), the
four simulated log marginal likelihoods (Ch. 10) and the ten Bayesian-lasso
slopes (Ch. 12). The largest |Δ| / MCSE of the difference is 2.5 (limit 3).

## Decisions and differences

- **Priors the samplers cannot both express are replaced on both sides, and
  said so in the chapter.** The book's σ ~ Uniform(5, 35) (Ch. 2) becomes
  σ² ~ inverse-gamma(0.01, 0.01); its gamma prior on the Poisson rate (Ch. 3)
  becomes log λ ~ N(0, 100) (the gamma prior is compared in closed form);
  the Laplace regression's σ ~ Uniform(0, 5) becomes inverse-gamma(1, 1) (Ch. 4).
  Precisions in the book (τ ~ gamma) are converted to inverse-gamma priors on
  variances, which is the same prior.
- **Simulated data and chains are drawn by NumPy**, written to CSV and read by
  Stata, so both sides summarise the same numbers; they differ from the
  book's printed values, which came from Stata's random numbers.
- **Binomial data are expanded** to one 0/1 row per trial for the Bayesian
  models (`sp.bayes_mixed` has no `trials=`); the likelihood is the same.
- **The Chapter 12 Stata reference is the book's own `BLASSO` sampler**
  (copied unchanged into `stata/ch12.do`): the Stata 18 installation used has
  no `bayesselect`. Its Monte Carlo standard errors are batch means (50
  batches); the intercept, whose prior differs (the book's N(175, precision
  0.0004)), is not compared.
- **Definitions of chain summaries**: `sp.mcmc_summary` uses coda's (sd with
  n − 1, R type-7 quantiles, spectral MCSE). The author's `mcmcstats` uses
  Stata's `centile` and an AR(1) MCSE; the comparison uses the type-7
  definition on both sides. `sp.gelman_rubin` is coda's `gelman.diag`,
  computed in Mata with the same formula.
- **The book's numbers** are not reproduced digit for digit where they are
  MCMC output: any two runs differ by Monte Carlo error.

## Not covered

- **No StatsPAI counterpart** (listed in the notes on StatsPAI): a sampler for
  a user-written log posterior (the book's `mcmcrun`; the beta-blocker
  meta-analysis of Ch. 5, the gamma-prior MH of Ch. 3); Bayesian nonlinear
  regression (the dugongs posterior, Ch. 8); the Bayesian ordered logit with
  the book's priors on the cut-points (Ch. 6, printed only); the
  observation-level random effect of the salmonella model (Ch. 9:
  `sp.bayes_mixed` refuses one observation per group); the multivariate
  normal jaw-growth model (Ch. 8.4); the Bayesian age–period–cohort,
  measurement-error, mixture and recurrent-event case studies (Ch. 11).
- **Not ported**: WinBUGS/OpenBUGS runs; proposal-scale experiments,
  griddy-Gibbs and slice samplers (Ch. 3–4); `mcmcgeweke` (printed only:
  different standard-error definition), `mcmclength`, `mcmccusum` and the
  trace plots (Ch. 5); the prior-simulation validation of Ch. 6.3; Mata
  speed-ups and timings (Ch. 7, 12); posterior predictive checks (Ch. 9);
  harmonic-mean, product-space and reversible-jump Bayes factors and DIC
  (Ch. 10); `apcfit` (user-written, Ch. 11); the fixed-λ lasso runs and the
  simulated example (Ch. 12); all figures.

## Original code

[`original/bas/`](original/bas/): 78 files — the do-files of Chapters 1–12 (`do/`), the
author's packages `wbs` (WinBUGS/OpenBUGS link), `gbs` (Gibbs samplers), `mhs`
(Metropolis–Hastings samplers), `mcmc` (summaries and convergence) and `wbmod` (`ado/`), and
the set-up files (`additions/`).

## Gaps

The book predates Stata's own `bayes` commands (Stata 14+): its examples run the author's Mata
samplers or WinBUGS/OpenBUGS. Data sets under `temp/` in the do-files are MCMC output written by
earlier steps, not downloads.
