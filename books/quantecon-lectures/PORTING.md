# Porting plan: Sargent and Stachurski, *QuantEcon Lectures*

Status: done (2026-12-08, StatsPAI 1.47.0; also checked on StatsPAI main `6bd6a36`): 6 chapter
scripts, one per lecture, 38 results checked against Stata 18, 38 ✅ · 0 ⚠️ · 0 ❌ (see
README.md and parity/PARITY.md).

## Scope

The QuantEcon lectures are mostly economic modelling. Only lectures that estimate something a
regression package can reproduce are in scope:

| Ch. | Lecture | Series | Estimates |
|---:|---|---|---|
| 1 | `simple_linear_regression.md` | intro | OLS (ice-cream data; OWID life expectancy on log GDP, 2018) |
| 2 | `mle_intro.md` | intro | Poisson λ̂ (goals per match), normal μ̂, σ̂ (heights) |
| 3 | `ols.md` | intermediate | AJR (2001) OLS, first and second stage, IV2SLS, control-function Wu–Hausman test |
| 4 | `mle.md` | intermediate | Poisson regression (toy data; Treisman 2016, HC0), probit (toy data) |
| 5 | `hansen_singleton_1982.md` | intermediate | two-step GMM of the consumption Euler equation, NLAG 1, 2, 4, 6 |
| 6 | `kalman.md` | intermediate | Kalman filter with known matrices (exercises 1–4) |

- Book's code: [`original/`](original/), the six lecture `.md` files at the commits named in
  the README (`tools/fetch_original.py books/quantecon-lectures`).
- Data module: [`qel_data.py`](qel_data.py), files of `QuantEcon/data-lectures` at a fixed
  commit; `write_csv()` writes CSV copies and the simulated Kalman draws for Stata.
- Out of scope: the modelling lectures; Bayesian AR(1) (PyMC/NumPyro priors not expressible in
  StatsPAI or Stata's `bayes:` as the lecture sets them); distribution fitting by ML.

## Decisions

- Ids are `secC_S…` with C the chapter number above and S the order of the example within the
  lecture.
- Ch. 5 compares two variances (the lecture's and Stata `gmm`'s own) and `estat overid`'s J;
  the lecture's J with re-estimated S is in the do-file log only.
- Ch. 6's reference run is a Mata Kalman recursion, since `sspace` cannot take a given prior.
