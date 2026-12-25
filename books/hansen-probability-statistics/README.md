# Hansen, *Probability and Statistics for Economists* — in StatsPAI

<img src="cover.jpg" alt="Cover of Probability and Statistics for Economists" width="180" align="right">

Bruce E. Hansen, *Probability and Statistics for Economists* (Princeton
University Press, 2022;
[free draft and materials](https://users.ssc.wisc.edu/~behansen/probability/)).
Every program in the author's
[R code archive](https://www.ssc.wisc.edu/~bhansen/probability/ProbabilityRCode.zip)
that computes from data or a simulation is ported: `chapter6.R`,
`chapter10.R`, and the data-driven figure programs of Chapters 2, 4, 11, 12,
17 and 18. Each number is computed with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (or NumPy where
StatsPAI 1.48.0 has no function for it) and checked against Stata 18.

**Parity with Stata (StatsPAI 1.64.0): 58 of 58 results identical (≤ 1e-4).**
Compared: means, variances, covariances and their standard errors,
quantiles, distribution functions, histogram and kernel density estimates,
bandwidths, Nadaraya–Watson regressions, method-of-moments and GMM
estimates with robust standard errors, the Student t MLE, and
Kolmogorov–Smirnov statistics. Full report:
[`parity/PARITY.md`](parity/PARITY.md).
The author's R programs are in [`original/`](original/).

## Run it

```bash
pip install statspai jupytext
python hps_data.py                     # downloads the data once (the R archive, about 0.4 MB)
python ch10_method_of_moments.py       # or open notebooks/ch10_method_of_moments.ipynb
```

[`hps_data.py`](hps_data.py) downloads the author's R archive, keeps
`cps09mar.txt` (the March 2009 CPS extract, 50,742 observations) and writes
it with column names to `~/.cache/hansen-prob` (or `$HPS_CACHE`). It also
writes the simulated draws of Chapter 18 (`sim/fig18_6.csv`). The do-files
in [`stata/`](stata/) read the same cache; each is run from the `stata/`
folder.

## Chapters

| Ch. | Topic | What is run | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Random variables](ch02_random_variables.py) | Figures 2.2–2.8: pmf and cdf of education, wage cdf and quartiles, kernel densities of wages and log wages | [ipynb](notebooks/ch02_random_variables.ipynb) | [do](stata/ch02.do) | 8/8 ✅ |
| 4 | [Multivariate distributions](ch04_multivariate.py) | Figures 4.3–4.12: joint cdf and density of wage and experience, conditional cdfs and densities, conditional means and variances (dummy regression, Nadaraya–Watson) | [ipynb](notebooks/ch04_multivariate.ipynb) | [do](stata/ch04.do) | 10/10 ✅ |
| 6 | [Sampling](ch06_sampling.py) | `chapter6.R`: sample statistics, standard errors, covariance and correlation (n = 20) | [ipynb](notebooks/ch06_sampling.ipynb) | [do](stata/ch06.do) | 3/3 ✅ |
| 10 | [Method of moments](ch10_method_of_moments.py) | `chapter10.R`: moments and their SEs, geometric mean (delta method), ratio, gamma, lognormal and Student t by the method of moments; the same as GMM | [ipynb](notebooks/ch10_method_of_moments.ipynb) | [do](stata/ch10.do) | 13/13 ✅ |
| 11 | [Parametric fits](ch11_parametric_fits.py) | Figures 11.2–11.3: normal, gamma, lognormal and t fits to wages; order statistics and quantiles | [ipynb](notebooks/ch11_parametric_fits.ipynb) | [do](stata/ch11.do) | 6/6 ✅ |
| 12 | [The Student t likelihood](ch12_student_t_likelihood.py) | Figures 12.4, 12.6: grid search, Newton steps, MLE with Hessian SEs, the score as GMM moments | [ipynb](notebooks/ch12_student_t_likelihood.ipynb) | [do](stata/ch12.do) | 5/5 ✅ |
| 17 | [Nonparametric density](ch17_nonparametric_density.py) | Figures 17.1, 17.3, 17.5, 17.6: histograms, rule-of-thumb bandwidths, Sheather–Jones bandwidth, Gaussian, rectangular and Epanechnikov kernels | [ipynb](notebooks/ch17_nonparametric_density.ipynb) | [do](stata/ch17.do) | 9/9 ✅ |
| 18 | [Empirical process](ch18_empirical_process.py) | Figures 18.6–18.7: EDF and √n(Fₙ − F) of uniform and normal draws, one-sample Kolmogorov–Smirnov | [ipynb](notebooks/ch18_empirical_process.ipynb) | [do](stata/ch18.do) | 4/4 ✅ |

Not covered:

- **Figures that draw formulas** (all of Chapters 1, 3, 5, 7–9, 13–16, the
  remaining figures of 2, 4, 10, 11, 12, 17 and 18, e.g. the kernel shapes of
  Figure 17.2, the smoothing bias of Figure 17.4, the packing numbers of
  Figures 18.3–18.5): they plot densities and functions of known parameters,
  with no data and nothing estimated.
- **The cover figure**: the wage density of Figure 2.7 again.
- **Figure 12.6** (Nelder–Mead) shares its grid search with Figure 12.4
  (`ex12_4_grid`); the simplex steps are only drawn.

## Where the StatsPAI code needed care

| R / Stata | StatsPAI / Python | Why |
|---|---|---|
| `density(x)`, `bw.nrd0`, `kdensity, at()` | `sp.kdensity(bandwidth=, kernel=, grid=)`, `bw_method="silverman"` | R scales every kernel to unit variance: its rectangular kernel is uniform on (−√3, √3), its Epanechnikov kernel on (−√5, √5); `sp.kdensity`'s `uniform` and `epanechnikov` and Stata's `rectangle` live on (−1, 1), so they get the bandwidth b·√3 (b·√5). R evaluates `density()` on a 512-point FFT grid; both programs here compute the exact sums at chosen points |
| `bw.SJ(w)` | `sp.kdensity(bw_method="sheather-jones")` | solved exactly: 2.142230. R's `bw.SJ` bins the pairs and stops `uniroot` early (2.142972; with `nb = 2e6, tol = 1e-12` it gives 2.142228). Stata has no selector: the do-file solves the same equation in Mata (✅ to 1e-15) |
| `quantile(x, p)`, `IQR(x)` | `sp.sumstats(percentile_method="linear")`; Stata `pq7.ado` | R's default is type 7; Stata's `summarize, detail` and `_pctile` use other definitions |
| `hist(w, breaks, freq=FALSE)` | `sp.histogram(bins=edges, closed="right")` | R's bins are right-closed (the first closed on both sides), `np.histogram`'s left-closed; StatsPAI 1.48.0 takes `closed="right"`, and the edges must cover all the data |
| `sd(x)` and the book's SE formulas | `sp.sumstats` (divisor n − 1) | the book uses `var()`; the robust GMM covariance uses n, and both programs follow each one |
| `exp(mean(log(w)))` with delta-method SE | `sp.regress("lwage ~ 1")` + `sp.nlcom("exp(_b[Intercept])")` | Stata `mean` + `nlcom` |
| ratio of means with its SE | `sp.gmm` with the ratio as a parameter | Stata's form; in StatsPAI 1.48.0 `sp.nlcom` after `sp.gmm` on the two means gives the same SE |
| `nlm`/Newton for the t likelihood | the book's three Newton steps in NumPy; the MLE with `sp.mle(loglik, gradient=scores)` (StatsPAI 1.48.0); the score as `sp.gmm` moments | Stata `mlexp` from the converged Newton point stops with "backed up" (r(430)), so both programs start from r = 4, v = 0.2; the estimates agree to 1e-6 (✅) |
| `cov(x, y)`, `cor(x, y)` | `sp.pwcorr(covariance=True, output="numeric")` | StatsPAI 1.48.0 returns the covariance matrix as numbers |
| `set.seed(429); runif(100); rnorm(100)` | NumPy draws saved once to CSV, read by Stata | R's generator cannot be reproduced: the Chapter 18 numbers agree between the two programs but are not the book's sample |
| `ksmirnov u = u`, `ksmirnov z = normal(z)`; the EDF | `sp.ksmirnov(cdf="uniform")`, `sp.ksmirnov(cdf="normal")`; `sp.ecdf` | StatsPAI 1.48.0 runs the one-sample test; its table gives D⁺ on the variable's row and −D⁻ on the `Cumulative` row, as Stata's `r(D_2)` |
