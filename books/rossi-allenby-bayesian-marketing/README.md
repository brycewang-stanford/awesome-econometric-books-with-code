# Rossi, Allenby & McCulloch, *Bayesian Statistics and Marketing* — in StatsPAI

<img src="cover.jpg" alt="Cover of Bayesian Statistics and Marketing" width="180" align="right">

Peter E. Rossi, Greg M. Allenby and Robert McCulloch, *Bayesian Statistics
and Marketing* (1st ed., Wiley, 2005; 2nd ed. 2024).
<https://onlinelibrary.wiley.com/book/10.1002/0470863692>
The book's code is the authors' R package bayesm; the examples of its help
pages and vignettes are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.64.0): 27 of 34 results identical, 7 MCMC posteriors within Monte Carlo error (🎲), none differ.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).
🎲 marks MCMC output: posterior means of StatsPAI and Stata agree within
three Monte Carlo standard errors of their difference, with the same data,
model and prior on both sides.

## Run it

```bash
pip install statspai jupytext
python bsm_data.py             # downloads the data once, writes CSV copies for Stata
python ch03_linear_models.py   # or open notebooks/ch03_linear_models.ipynb
```

The Stata reference runs are in [`stata/`](stata/): run `python bsm_data.py`
and the chapter script first (the scripts write the simulated data sets
that the do-files read), then `do chNN.do` from `stata/`.

## Chapters

The help pages cite chapters of the 1st edition; the chapter numbers below
are theirs.

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Bayesian regression, conjugate prior (`runireg`)](ch02_regression.py) | [ipynb](notebooks/ch02_regression.ipynb) | [do](stata/ch02.do) | 6 ✅ · 1 🎲 |
| 3 | [Per-unit and hierarchical regression, MNL, probit, SUR](ch03_linear_models.py) | [ipynb](notebooks/ch03_linear_models.ipynb) | [do](stata/ch03.do) | 4 ✅ · 3 🎲 |
| 4 | [Multivariate and multinomial probit (Scotch)](ch04_unit_level.py) | [ipynb](notebooks/ch04_unit_level.ipynb) | [do](stata/ch04.do) | 2/2 ✅ |
| 5 | [Hierarchical models (margarine, bank, orangeJuice, detailing, customerSat)](ch05_hierarchical.py) | [ipynb](notebooks/ch05_hierarchical.ipynb) | [do](stata/ch05.do) | 12 ✅ · 1 🎲 |
| 7 | [Simultaneity: Bayesian IV (`rivGibbs`, tuna)](ch07_simultaneity.py) | [ipynb](notebooks/ch07_simultaneity.ipynb) | [do](stata/ch07.do) | 3 ✅ · 2 🎲 |

Chapter 6 (model choice) has no example of its own in bayesm; its tool, the
log marginal likelihood, is compared in Chapter 2 (`ex2_2_lml`, exact).

## Decisions and differences

- **Priors.** bayesm's defaults on both sides wherever both can take them:
  N(0, 100) on coefficients (precision 0.01 I); σ² ~ ν s²/χ²_ν with ν = 3,
  s² = var(y); inverse-Wishart priors IW(ν, ν I) with bayesm's ν. Note the
  two conventions of StatsPAI: `bayes_mixed(re_prior=(df, s))` is
  IW(df, df·s), `bayes_sur` / `bayes_ivreg(sigma_prior=(df, S))` is
  IW(df, S). Stata's `igamma(a, b)` is IG with shape a and scale b (rate of
  the gamma).
- **Exact where possible.** The conjugate posterior of `runireg` (means,
  standard deviations, σ² and the log marginal likelihood) is computed in
  closed form on both sides (Mata in Stata) and matches to 1e-12; it is
  checked once more by `bayesmh` (🎲).
- **Simulated examples** (`runireg`, `rbprobitGibbs`, `rsurGibbs`,
  `rivGibbs`) are redrawn with NumPy (R's `set.seed(66)` cannot be
  reproduced) and written to CSV; Stata reads the same draws.
- **Common error variance.** `rhierLinearModel` gives each unit its own error
  variance; StatsPAI (`bayes_mixed`) and Stata (`bayes: mixed`) have one, so
  the cheese hierarchical model is compared on the common-variance model, not
  against bayesm. Stata's chain mixes slowly here: 10,000 draws left the
  price coefficient 4.3 MCSEs from StatsPAI's (StatsPAI −2.199, REML
  −2.195, Stata −2.254); keeping every 5th of 50,000 draws gives −2.175 and
  agreement (🎲).
- **The Bayesian MNL** (`rmnlIndepMetrop`): `sp.bayes_custom` (StatsPAI
  1.48.0, random-walk Metropolis on the MNL log posterior) is shown, not
  compared. Stata's `bayes: clogit` with the 28 coefficients in one block did
  not converge in 200,000 draws (means up to one posterior s.d. from the
  MLE, efficiency 0.001), and a blocked sampler ran at about 0.1 s per draw.
  The MLE at the centre of bayesm's proposal is compared (✅).
- **Classical anchors** where the Bayesian model has no counterpart on one
  side: the MNL maximum likelihood (`sp.clogit` = `clogit`) for
  `rmnlIndepMetrop`; the 21 intercept-only probits for `rmvpGibbs`; per-unit
  OLS for the hierarchical models; OLS and 2SLS for `rivGibbs`; the pooled
  negative binomial (ML and MCMC) for `rhierNegbinRw`.
- **Shown, not compared.** `sp.bayes_mvprobit` on the 21 Scotch brands
  (Stata has no Bayesian multivariate probit). The reduced bank
  `rhierBinLogit` (14 fixed attributes, random coefficients on the two
  interest-rate attributes): Stata's `bayes: melogit` of the same model mixed
  too slowly in 10,000 draws to judge (smallest efficiency 0.0018; its means
  5–7 of its MCSEs from StatsPAI's) and the Laplace ML fit did not converge.
  The detailing `rhierNegbinRw`, fitted by `sp.bayes_mixed(family="negbin")`
  (StatsPAI 1.48.0) with the demographics as cross-level interactions:
  Stata's `bayes: menbreg` with three random coefficients for 1,000 doctors
  took 52 seconds for 300 draws with its fixed effects not yet moved.
  The orangeJuice `rhierLinearModel` with all 14 coefficients random: Stata's
  `bayes: mixed` with a 14 × 14 covariance had not finished after 80 minutes.
  bayesm's IW(17, 17 I) prior dominates its variance components (StatsPAI
  warns: 46–94% of each sum of squares comes from the prior).
- **Draws.** `tuna.Rd` and `orangeJuice.Rd` leave `R` unset; the port uses
  20,000 and 5,000 draws after a burn-in. The book's numbers are Monte Carlo
  summaries of bayesm's chains and are not targets.

## Not covered

No StatsPAI counterpart (StatsPAI 1.48.0): the multinomial probit with
alternative-specific regressors (`rmnpGibbs`); the hierarchical MNL with a
mixture-of-normals or Dirichlet-process heterogeneity and sign constraints
(`rhierMnlRwMixture`, `rhierMnlDP`, margarine and camera); unit-specific error variances
(`rhierLinearModel`, `rhierLinearMixture`); mixtures of multivariate normals
(`rnmixGibbs`, `rDPGibbs`); the scale-usage model (`rscaleUsage`); the
nonhomothetic logit (`llnhlogit`); IV with a Dirichlet-process error
(`rivDP`). Plots are not reproduced.

## Data

```bash
pip install -r ../../requirements.txt
python bsm_data.py      # downloads the data once into ~/.cache/bsm-data
```

```python
from bsm_data import read
margarine = read("margarine")          # dict: "choicePrice", "demos"
cheese = read("cheese")                # DataFrame
```

The book's data sets ship with the authors' R package
[bayesm](https://cran.r-project.org/package=bayesm).
[`bsm_data.py`](bsm_data.py) downloads the package's `data/` files at release
3.1-7 from the CRAN mirror on GitHub (<https://github.com/cran/bayesm>) and
reads them with the `rdata` package, so R is not needed. 9 data sets,
0.8 MB.

| Data set | What `read` returns | Size |
|---|---|---|
| `Scotch` | DataFrame: brands bought by 2,218 respondents | 2,218 × 21 |
| `bank` | dict: `choiceAtt` (conjoint choices), `demo` | 14,799 × 16; 946 × 4 |
| `camera` | list of 332 respondents: `y` (choices), `X` (design) | 16 choices, 80 × 10 each |
| `cheese` | DataFrame: weekly sliced-cheese sales by retailer | 5,555 × 4 |
| `customerSat` | DataFrame: survey answers on a 10-point scale | 1,811 × 10 |
| `detailing` | dict: `counts` (prescriptions, detailing), `demo` | 23,000 × 4; 1,000 × 4 |
| `margarine` | dict: `choicePrice` (purchases, prices), `demos` | 4,470 × 12; 516 × 8 |
| `orangeJuice` | dict: `yx` (store-level sales), `storedemo` | 106,139 × 19; 83 × 12 |
| `tuna` | DataFrame: weekly canned-tuna sales and prices | 338 × 30 |

R factors become pandas categoricals; integer columns use pandas' nullable
`Int32`.

## Original code

[`original/`](original/) holds bayesm 3.1-7 (GPL ≥ 2), 71 files: the 67 help
pages in `man/`, whose `\examples` sections run each model and describe each
data set, the package's two vignettes, `DESCRIPTION` and `NEWS.md`.

## Gaps

- The book has no chapter-by-chapter scripts: its code is the bayesm
  functions (`rhierMnlRwMixture`, `rmnpGibbs`, `rscaleUsage`, ...) and their
  examples.
- bayesm 3.1-7 is the release for the 2nd edition (2024). The README's
  catalogue lists the 1st edition (2005), whose examples were written for
  bayesm 2.x; `original/NEWS.md` lists what has changed since.
