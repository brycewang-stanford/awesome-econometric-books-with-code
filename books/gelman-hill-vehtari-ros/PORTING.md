# Porting plan: Gelman, Hill & Vehtari, *Regression and Other Stories*

Status: done (2026-12-08, StatsPAI 1.47.0): 14 chapter scripts (Chapters 6–15, 19–22), 84 compared, 79 ✅, 0 ⚠️, 0 ❌, 5 🎲. See the README for what is not covered and why.

## Scope

- **Code and data:** the authors' repository avehtari/ROS-Examples, pinned at
  commit `d35682d03d508e19ab60131e5c123643aac32bc9` (2025-05-18). One folder per
  example; `examples.Rmd` lists them by chapter. The code is in `original/`
  (`tools/fetch_original.py`), the data are downloaded by `ros_data.py`.
- **Chapters ported:** the regression chapters with models both programs fit:
  6–15 and 19–22. Chapters 1–5 have no regressions; 16–18 are simulations or
  descriptive.
- **Method of comparison:** every `stan_glm` model as least squares or maximum
  likelihood (exact), plus five models by MCMC under explicit priors set on
  both sides (`PARITY_MCMC`, 🎲).
- **Data access:** all public; nothing skipped for lack of data.

## Helpers

- `ros_data.py`: `read(name)`, `write_csv()` (CSV copies for Stata).
- `rosfit.py`: `Fit`, `vec`, `mc` (posterior means and MCSEs for `PARITY_MCMC`).
- `stata/ros_setup.do` (`rosuse <name>`), `stata/pnum.ado`, `stata/pall.ado`
  (all equations of `e(b)`, for the ordered-logit cutpoints).
