# Cunningham, *Causal Inference: The Remix* — in StatsPAI

Scott Cunningham, *Causal Inference: The Remix* (Yale University Press,
2026), the second edition of *The Mixtape*; online at
<https://mixtape.scunning.com/>. The Stata and R code printed in its
chapters is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The 1st edition is ported separately
in [`causal-inference-mixtape`](../causal-inference-mixtape/); where the
Remix kept the 1st edition's code (judge fixed effects, sex-work panel, Texas
synthetic control), the scripts reuse that port, renamed after the Remix's
sections.

**Parity with Stata: 207 of 212 results identical, none differ; the other 5
are Monte Carlo or grid results within their error (🎲).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-causal-inference-remix-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-causal-inference-remix-done.md).

## Run it

```bash
pip install statspai jupytext
python rmx_data.py                    # downloads the book's data once
python ch07_instrumental_variables.py # or open notebooks/ch07_instrumental_variables.ipynb
```

**Where the data come from.** The Remix reads its datasets from Scott
Cunningham's public GitHub repositories, as the 1st edition did.
[`rmx_data.py`](rmx_data.py) downloads them from a fixed commit into
`~/.cache/remix-data` (or `$REMIX_CACHE`):

- `https://github.com/scunning1975/mixtape/raw/ca4279a87a6f0759f6b6f02841a53bdd68e27d3c/<file>`
  for `Giffen.dta`, `ri.dta`, `thornton_hiv.dta`, `titanic.dta`,
  `nnmatch_distance.dta`, `nsw_mixtape.dta`, `cps_mixtape.dta`, `card.dta`,
  `judge_fe.dta`, `Fulton.dta`, `sasp_panel.dta`, `castle.dta`, `baker.dta`,
  `texas.dta`, `synth_smoking.dta`;
- `https://github.com/scunning1975/causal-inference-class/raw/20143dee51505d827f572f444ac93ca9ca5e31da/hansen_dwi.dta`.

The book's simulations (perfect and bad doctor, DAG examples, FWL, no
anticipation) draw with Stata's random number generator, which NumPy cannot
reproduce: `rmx_data.py` draws the same processes once with NumPy and
`python rmx_data.py` writes them to `~/.cache/remix-data/csv/`, where the
do-files in [`stata/`](stata/) read them. Both programs then estimate on the
same numbers. The book's code, as printed in the online edition, is kept
unchanged in [`original/`](original/) (one `.do` and one `.R` file per
chapter).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Potential outcomes and randomization](ch03_potential_outcomes.py) | [ipynb](notebooks/ch03_potential_outcomes.ipynb) | [do](stata/ch03.do) | 11 ✅ · 1 🎲 |
| 4 | [Directed acyclic graphs](ch04_dags.py) | [ipynb](notebooks/ch04_dags.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | [Causal cross-sectional designs (matching, FWL, NSW)](ch05_cross_sectional_designs.py) | [ipynb](notebooks/ch05_cross_sectional_designs.ipynb) | [do](stata/ch05.do) | 26/26 ✅ |
| 6 | [Regression discontinuity](ch06_regression_discontinuity.py) | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [Instrumental variables](ch07_instrumental_variables.py) | [ipynb](notebooks/ch07_instrumental_variables.ipynb) | [do](stata/ch07.do) | 15 ✅ · 4 🎲 |
| 8 | [Panel data](ch08_panel_data.py) | [ipynb](notebooks/ch08_panel_data.ipynb) | [do](stata/ch08.do) | 3/3 ✅ |
| 9 | [Difference-in-differences](ch09_difference_in_differences.py) | [ipynb](notebooks/ch09_difference_in_differences.ipynb) | [do](stata/ch09.do) | 10/10 ✅ |
| 10 | [Complex difference-in-differences (Callaway–Sant'Anna)](ch10_complex_did.py) | [ipynb](notebooks/ch10_complex_did.ipynb) | [do](stata/ch10.do) | 5/5 ✅ |
| 11 | [Synthetic control](ch11_synthetic_control.py) | [ipynb](notebooks/ch11_synthetic_control.ipynb) | [do](stata/ch11.do) | 125/125 ✅ |

The chapters not listed print no code. Examples are named after the Remix's
sections (`sec7_6_weakiv` is section 7.6).

What the Monte Carlo results are:

- 🎲 `sec3_7_thornton_p`: the p-value of 999 random re-assignments of
  Thornton's incentive; each program draws its own, so the two p-values are
  compared within three Monte Carlo standard errors (StatsPAI 0, Stata
  0.001).
- 🎲 `sec7_6_ar_lo`, `sec7_6_ar_hi`, `sec7_7_fish_ar_lo`,
  `sec7_7_fish_ar_hi`: the Anderson–Rubin confidence set. `twostepweakiv`
  inverts the test on a grid of 100 points and reports the outermost grid
  points inside the set; `sp.anderson_rubin_test` locates the end points
  exactly. They agree within one grid step.

Things that needed care, all on the Stata or data side:

- Giffen column 3 (`hh_staple_calorie_share_1>.8`): the share is stored as a
  float, and Stata compares it with the double 0.8, so the script casts it
  to double before comparing; Stata also counts the two households with a
  missing share as `> .8`, which the script follows (261 households).
- `allsynth` builds `e(Y_synthetic)` from the rounded weights before
  dividing them by their sum (0.999 for California); its `keep()` file, the
  one the book plots, uses the divided weights. The gaps are compared with
  the `keep()` file.
- The book adds `wboot` to each `estat` after `csdid2`; the comparison uses
  the analytic standard errors (the wild bootstrap is random).

Not covered:

- Section 10.2, the triple-difference event study: the book prints the code
  but does not distribute its data (see below).
- The ridge bias correction of `allsynth` (section 11.3): StatsPAI has no
  bias-corrected synthetic control. The classic fit `allsynth` reports with
  it is compared; `sp.augsynth`, the R code's alternative, is shown without
  a Stata check.
- Andrews' two-step tests of `twostepweakiv` (K and LC with size control);
  its Anderson–Rubin set is compared.
- The exact p-value of `ksmirnov, exact`: StatsPAI 1.47.0 has only the
  asymptotic one (the main branch adds `exact=True`).
- `Pre_avg` of `estat event` after `csdid2`: `sp.aggte` has no average of the
  pre-treatment event times.
- Pictures (`cmogram`, `coefplot`, `estat plot`, `synth ..., fig`) are drawn
  with matplotlib where they help; they are not compared.

## Data not public / to download by hand

- Section 10.2 (triple-difference event-study regression): the code uses a
  data set with `earnings`, `experimental`, `worker`, `state` and `year`
  (2010–2019) that the book neither names nor distributes. Not run.

Everything else is downloaded by `rmx_data.py` without a login.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `areg y x, absorb(county_time) cluster(hhid)` | `sp.regress("y ~ x + C(county_time)", cluster="hhid")` | same clustered SEs as the dummies written out; only the four regressors are compared |
| `reg guilt jail3 ... t1 ... t6, robust` | list `t1` last in the formula | the six period dummies sum to one; Stata drops `t1`, StatsPAI the last collinear column |
| `ivregress 2sls`, `jive` | `sp.iv(..., small=False)`, `sp.jive` | both drop `t6` and `judge_pre_8` as Stata does (`model_info["omitted"]`) |
| `weakivtest` | `sp.effective_f_test(..., vcov="HC1")` | `critical_values["simplified"][0.1]` is `c_TSLS_10` |
| `twostepweakiv 2sls ..., robust` | `sp.anderson_rubin_test(..., vcov="HC0", ar_vcov="HC0")["ar_ci"]` | see the 🎲 notes |
| `csdid2 ..., notyet method(stdipw) long2 cluster(state)` | `sp.callaway_santanna(..., estimator="ipw", control_group="notyettreated", base_period="universal", clustervars="state")` | `estat simple/group/calendar/event` are `sp.aggte(type=...)` |
| `synth ..., mspeperiod(1985(1)1993)` | `sp.synth(..., mspe_period=list(range(1985, 1994)), v_method="regression")` | `mspe_period` takes the list of years, not a range; Stata rounds the weights to three decimals |
| `teffects nnmatch`, `psmatch`, `ra`; `reg y i.d [aw=ipw]` | `sp.match(...)`, `sp.g_computation(...)`; ATT weights from `sp.logit` then `sp.regress(..., weights=)` | see [`ch05_cross_sectional_designs.py`](ch05_cross_sectional_designs.py) |
