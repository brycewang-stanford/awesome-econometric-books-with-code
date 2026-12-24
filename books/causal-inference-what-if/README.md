# Hernán and Robins, *Causal Inference: What If* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference: What If" width="180" align="right">

Miguel A. Hernán and James M. Robins,
[*Causal Inference: What If*](https://miguelhernan.org/whatifbook) (Chapman &
Hall/CRC), with the Stata code of Eleanor Murray. Every program of Part II
(Chapters 11–17, Programs 11.1–17.5), the part for which official Stata code
exists, is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 432 of 435 results identical, 2 within 1e-2, 1 with the same optimum (🎯).**
Compared: coefficients, standard errors, N, odds ratios, `lincom` results,
standardized means, weight distributions, Kaplan–Meier and model-based
survival curves, the g-estimation grid, and every bootstrap replication's
summary (mean, standard error, percentile limits). Full report:
[`parity/PARITY.md`](parity/PARITY.md).

None of the three is a wrong number in StatsPAI:

| Cause | ⚠️ / 🎯 | Where |
|---|:-:|---|
| Effects that are exactly zero in the toy data of Table 2.2: both programs return 1e-16 noise | 1 ⚠️ | Program 13.2 |
| A coefficient that is zero by construction (ψ = 2.396 was chosen to make it so): 2.75e-07 in both, agreeing to 3 digits | 1 ⚠️ | Program 16.3 |
| The g-estimating function of the structural nested AFT model is a step function, minimal for every ψ in [−0.051293, −0.042560]; `sp.snaft` reports the midpoint −0.046926, Stata's optimizer stops at −0.045017 inside that interval. The minimum and the 95% limits (the book's grid search and the exact ones) agree | 1 🎯 | Program 17.5 |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python whatif_data.py              # downloads nhefs.dta and draws the bootstrap resamples
python ch12_ip_weighting.py        # or open notebooks/ch12_ip_weighting.ipynb
```

[`whatif_data.py`](whatif_data.py) downloads `nhefs.dta` from the
[book's page](https://miguelhernan.org/whatifbook) into
`~/.cache/whatif-data` (or `$WHATIF_CACHE`). Stata and NumPy draw different
random numbers, so the bootstrap resamples are drawn once, with fixed seeds,
and written to CSV: both programs read the same resampled subjects, and the
replications are identical (the book's numbers of replications: 10 in
Programs 13.4, 17.3 and 17.4, 500 in 15.4). The do-files in
[`stata/`](stata/) read the same cache.

## Chapters

| Ch. | Topic | Programs | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 11 | [Why model?](ch11_why_model.py) | 11.1–11.3 | [ipynb](notebooks/ch11_why_model.ipynb) | [do](stata/ch11.do) | 11/11 ✅ |
| 12 | [IP weighting and marginal structural models](ch12_ip_weighting.py) | 12.1–12.7, Fine point 12.2 | [ipynb](notebooks/ch12_ip_weighting.ipynb) | [do](stata/ch12.do) | 139/139 ✅ |
| 13 | [Standardization and the parametric g-formula](ch13_standardization.py) | 13.1–13.4 | [ipynb](notebooks/ch13_standardization.ipynb) | [do](stata/ch13.do) | 29 ✅ · 1 ⚠️ |
| 14 | [G-estimation of structural nested models](ch14_g_estimation.py) | 14.1–14.3 | [ipynb](notebooks/ch14_g_estimation.ipynb) | [do](stata/ch14.do) | 92/92 ✅ |
| 15 | [Outcome regression and propensity scores](ch15_propensity_scores.py) | 15.1–15.4 | [ipynb](notebooks/ch15_propensity_scores.ipynb) | [do](stata/ch15.do) | 86/86 ✅ |
| 16 | [Instrumental variable estimation](ch16_instrumental_variables.py) | 16.1–16.5 | [ipynb](notebooks/ch16_instrumental_variables.ipynb) | [do](stata/ch16.do) | 15 ✅ · 1 ⚠️ |
| 17 | [Causal survival analysis](ch17_survival.py) | 17.1–17.5 | [ipynb](notebooks/ch17_survival.ipynb) | [do](stata/ch17.do) | 60 ✅ · 1 🎯 |

Not covered:

- **Parts I and III** have no official Stata code (Part I works its examples
  by hand; Table 2.2 appears in Program 13.2).
- **Written out around `sp.logit`:** g-estimation of the structural nested
  mean models of Chapter 14. `sp.g_estimation` has no observation weights,
  effect modification or grid confidence interval. (The failure-time model
  of Program 17.5 uses `sp.snaft`, StatsPAI 1.48.0.)
- Graphs (the survival and estimating-function curves are drawn, not
  compared).

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `ib(last).education` | `C(education, Treatment(5))` | reference level |
| `[pweight=w], cluster(seqn)` | `weights="w", cluster="seqn"` | same estimator and variance |
| `expand` copies with `qsmk` set to 0 and 1, then `predict` | `model.predict(data.assign(qsmk=a))` | `sp.margins_at` gives the same averages over the estimation sample only; the book averages over all subjects, censored ones included |
| IP weighting in two steps | `sp.ipw` | the Hájek-normalized estimator equals the weighted regression |
| standardization without product terms | `sp.g_computation` | equals the coefficient of the regression |
| `xtile ps_dec = ps, nq(10)` | `np.percentile(..., method="averaged_inverted_cdf")` | Stata's percentile rule; ties stay in the lower group |
| `predict` stores floats | `.astype("float32")` | the book's derived variables (weights, propensity scores, hazards) are float |
| `stset` + `sts graph` | `sp.kaplan_meier` | `survival_table.group` holds the group labels as strings |
| Program 17.4 (expand, `predict`, product of 1 − hazard) | `sp.gformula_survival` | StatsPAI keeps the hazards in double precision; it is compared with a `predict double` run (the book's floats are compared with the script's own expansion) |
| Program 17.5 (Mata `optimize` on the estimating function) | `sp.snaft(..., propensity="p_qsmk")` | finds every jump of the step function; the do-file adds the exact 95% limits by bisection |
