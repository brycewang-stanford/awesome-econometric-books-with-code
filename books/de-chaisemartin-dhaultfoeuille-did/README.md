# de Chaisemartin & D'Haultfœuille, *Causal Inference with Differences-in-Differences* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference with Differences-in-Differences" width="180" align="right">

Clément de Chaisemartin and Xavier D'Haultfœuille,
*Causal Inference with Differences-in-Differences*
(Princeton University Press, 2026). The authors distribute the data and
Stata solutions of the book's four applications as the SSC package
[`cc_xd_didtextbook`](http://fmwww.bc.edu/repec/bocode/c/cc_xd_didtextbook.zip).
Every number those do-files compute is redone here with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.51.1): 76 of 93 results identical, 5 within 1e-2, 4 simulated on both sides and within Monte Carlo or grid error, 8 different or not computable in StatsPAI.**
Compared:
- TWFE, first-difference, distributed-lag and event-study regressions
  (coefficients, clustered standard errors, N, joint pre-trend tests, the
  condition number of the pre-trends' covariance);
- the de Chaisemartin–D'Haultfœuille (2020) decomposition of TWFE
  coefficients into weighted sums of effects (`twowayfeweights`: feTR and
  fdTR, with controls, other treatments and random-weight tests);
- Sun–Abraham (`eventstudyinteract`), Callaway–Sant'Anna (`csdid`),
  Borusyak–Jaravel–Spiess (`did_imputation`) and its pre-trend test;
- de Chaisemartin–D'Haultfœuille event-study effects (`did_multiplegt_dyn`):
  placebos, joint tests, `trends_nonparam`, `effects_equal`,
  `normalized`, `same_switchers`, `by_path`; average slopes with stayers
  (`did_multiplegt_stat, exact_match`);
- interactive fixed effects (`fect`), synthetic control and synthetic DID
  point estimates (`sdid_event`);
- Roth's pre-test power (`pretrends`), sup-t bands (`sotable`), and
  Rambachan–Roth relative-magnitude bounds (`honestdid`);
- variance-ratio tests on the distribution of treatment effects (`sdtest`);
- HC2 / Bell–McCaffrey regressions and the heterogeneous-adoption DID-RD
  estimator (`did_had`), with its bias-corrected intervals and QUG test.

Full report: [`parity/PARITY.md`](parity/PARITY.md).

Where the two programs differ, and why:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| **StatsPAI.** `sp.did_multiplegt_dyn` counts 3 more switchers than Stata among counties that enter the unbalanced Gentzkow panel after 1868 (1122 vs 1119 at effect 1). On the balanced subpanel the two agree exactly. | 4 ❌ · 1 ⚠️ | Chapter 8 |
| **StatsPAI.** `sp.fect`'s EM stops at a different point from Stata `fect`'s at the same `tol(1e-4)` (ATT 0.131 vs 0.297); the problem converges very slowly, and at StatsPAI's default `max_iter` it stops unconverged without a warning. | 2 ❌ | Chapter 4 |
| **Stata.** `did_multiplegt_stat, exact_match` fits the stayers' mean outcome change at each previous treatment level by a regression on a polynomial of degree 13–18 in that level; `regress` omits near-collinear powers, so from 1888 on the fit is not the cell mean that StatsPAI uses (AS 0.006119 vs 0.006061). Same switchers and stayers; with the binary treatment both agree exactly. | 1 ❌ | Chapter 8 |
| **Not in StatsPAI for this panel.** `csdid` with yearly population weights (each 2×2 weighted by its base year). StatsPAI 1.48.0 has that rule (`weights_period="base"`) only for a balanced panel with a weight in every state-year; 52 state-years have no divorce rate. With the 1968 population all 50 numbers agree. | 1 ❌ | Chapter 6 |
| Simulated on both sides: `sotable`'s sup-t critical value (Genz–Bretz draws vs 1,000,000 Gaussian draws). | 1 ⚠️ | Chapter 6 |
| A joint-test p-value of 6.7e-12: a 3e-6 relative difference in the χ² moves p by 2e-4. | 1 ⚠️ | Chapter 6 |
| Synthetic DID's unit and time weights come from iterative solvers in both programs: the ATT agrees, the yearly effects to 6.6e-4. | 1 ⚠️ | Chapter 4 |
| `pretrends` finds the slope by a root search with tolerance 1.2e-4 on a quasi-Monte Carlo power. | 1 ⚠️ | Chapter 3 |

🎲 marks the sup-t p-values (Chapters 3 and 6) and the Rambachan–Roth
interval (Chapter 4), which both programs find by simulation or on a grid.


## Run it

```bash
pip install statspai jupytext
python dd_data.py                       # downloads the SSC zip once
python ch06_wolfers_staggered.py        # or open notebooks/ch06_wolfers_staggered.ipynb
```

**Where the data come from.** [`dd_data.py`](dd_data.py) downloads
`cc_xd_didtextbook.zip` from SSC, checks its SHA-256 (the version of
28 April 2026), and unpacks the four `.dta` files into
`~/.cache/dcdh-did-data`, or `$DCDH_DID_CACHE` if it is set. The do-files in
[`stata/`](stata/) read the same cache. The authors' solution do-files are in
[`original/`](original/), with the exercise solutions in Stata, R and Python
of the `did_book` project (Chapters 3–8) from the authors' GitHub
organisation.

The do-files need `reghdfe`, `ftools`, `twowayfeweights`,
`did_multiplegt_dyn`, `did_multiplegt_stat`, `did_had`, `csdid`, `drdid`,
`eventstudyinteract`, `avar`, `did_imputation`, `sotable`, `pretrends`,
`honestdid`, `fect`, `_gwtmean` and `sdid_event`. Chapter 4's do-file runs
for about an hour (`fect`'s cross-validation on 290,000 subclass-years).

## Chapters

The solution files are organised by application, not by chapter. Moser–Voena
and Gentzkow et al. mark their "Chapter 3/4" and "Chapter 5/8" parts; the
Wolfers and Pierce–Schott files carry no chapter number and are numbered
here 6 (binary staggered designs) and 9 (heterogeneous adoption designs),
by the topic they illustrate.

| Ch. | Application and topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Moser–Voena (2012): classical design — TWFE, event study, pre-trend tests, BJS, pre-test power, variance of effects](ch03_moser_voena_classical.py) | [ipynb](notebooks/ch03_moser_voena_classical.ipynb) | [do](stata/ch03.do) | 19 ✅ · 1 ⚠️ · 1 🎲 |
| 4 | [Moser–Voena (2012): relaxing parallel trends — controls, `trends_nonparam`, IFE, SC, SDID, HonestDiD](ch04_moser_voena_relaxing_pt.py) | [ipynb](notebooks/ch04_moser_voena_relaxing_pt.ipynb) | [do](stata/ch04.do) | 11 ✅ · 1 ⚠️ · 2 ❌ · 2 🎲 |
| 5 | [Gentzkow et al. (2011): TWFE and FD regressions with a non-binary treatment and their weights](ch05_gentzkow_twfe_weights.py) | [ipynb](notebooks/ch05_gentzkow_twfe_weights.ipynb) | [do](stata/ch05.do) | 7/7 ✅ |
| 6 | [Wolfers (2006): binary staggered design — TWFE weights, Sun–Abraham, CS, dCDH, BJS](ch06_wolfers_staggered.py) | [ipynb](notebooks/ch06_wolfers_staggered.ipynb) | [do](stata/ch06.do) | 12 ✅ · 2 ⚠️ · 1 ❌ · 1 🎲 |
| 8 | [Gentzkow et al. (2011): general designs — distributed lags, dCDH (normalized, by path), AS/WAS, binarizing](ch08_gentzkow_general_designs.py) | [ipynb](notebooks/ch08_gentzkow_general_designs.ipynb) | [do](stata/ch08.do) | 13 ✅ · 1 ⚠️ · 5 ❌ |
| 9 | [Pierce–Schott (2016): heterogeneous adoption — HC2/Bell–McCaffrey, fdTR weights, DID-RD (`did_had`)](ch09_pierce_schott_had.py) | [ipynb](notebooks/ch09_pierce_schott_had.ipynb) | [do](stata/ch09.do) | 14/14 ✅ |

Not compared, and why:

- **Bootstrap standard errors.** `fect ..., se` and `sdid_event ...,
  brep(200)` bootstrap their standard errors; the do-files run them without
  inference (`vce(noinference)`), which gives the same point estimates.
- **Graphs.** The commented-out graph blocks of the solution files are
  redrawn from the same numbers, not compared.
- **`did_multiplegt_dyn, design(0.8, console)`** only lists the treatment
  paths; the path-specific effects of `by_path(3)` are compared (Stata keeps
  the last path, (0, 1, 2), in `e()`).

## Where the book's code was changed

- **`sotable` in Stata 18.** `sotable` 15.0.1 computes its results and then
  fails with r(198) when it displays them, because it calls `_coef_table`
  with options of Stata 19 (`pmatrix()`, `cimatrix()`, `cititle()`).
  [`stata/sotable18.ado`](stata/sotable18.ado) is the same program without
  those options. It also has to run in batch mode (`stata-mp -b do`): it
  copies the `default` frame, which some interactive front ends rename.
- **Callaway–Sant'Anna with population weights (Chapter 6).** The book
  weights `csdid` by each state's population in every year (`stpop`);
  `csdid` then weights each 2×2 comparison by its base-year population.
  `sp.callaway_santanna(weights_period="base")` follows that rule but needs
  a balanced panel with a weight in every state-year, and 52 state-years
  have no divorce rate, so the book's estimate is Stata only. Both programs
  are also run with the 1968 population (`stpop1968`, in the data set): all
  50 numbers agree.
- **Bootstrap off.** See above.
- **`sdid_event`'s yearly effects (Chapter 4).** `sp.sdid` returns the unit
  and time weights and the ATT; the yearly effects are formed from the
  weights, and their average is checked against `sp.sdid`'s ATT.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Note |
|---|---|---|
| `xtreg, fe cluster()`, `reghdfe` | `sp.hdfe_ols("y ~ x \| g + t", cluster=)` | |
| `areg, absorb() cluster()` | `sp.hdfe_ols(..., absorb_dof="areg", drop_singletons=False)` | `areg` charges the absorbed effects to the clustered variance |
| `reghdfe, absorb(year#patents1900 ...)` | an integer id for the year × patents-in-1900 cells | |
| `twowayfeweights ..., type(fdTR)` | `sp.twowayfeweights(type="fdTR", treat_level=D)` | `other_treatments=`, `covariates=`, `test_random_weights=` |
| `eventstudyinteract` with binned end points | `sp.sun_abraham(event_window=(-14, 12), window_rule="bin", control_cohort=)` | order: event times 0…12, then −2…−14 |
| `csdid ..., notyet agg(event)` | `sp.callaway_santanna(control_group="notyettreated", estimator="reg", parity="stata")` + `sp.aggte(type="dynamic")` | `parity="stata"`: varying base period, pair-balanced 2×2 |
| `did_multiplegt_dyn, effects(k)` | `sp.did_multiplegt_dyn(dynamic=k-1)` | Stata's `Effect_k` is horizon k−1 |
| `did_imputation, pre(k)` | `sp.did_imputation(pretrends=k)` | `model_info["pretrend_test"]` has the χ²(k) and Stata's F (`f_statistic`, `f_pvalue`) |
| `did_multiplegt_stat, exact_match placebo(1)` | `sp.did_multiplegt_stat(exact_match=True, placebo=1)` | |
| `sotable` | `sp.uniform_bands(which="pre")` or `(terms=[...])` | both simulate |
| `pretrends power 0.5, numpre(6)` | `sp.pretrends_slope_for_power(b, 0.5, sigma=V, num_pre_periods=6)` | the same coefficient vector |
| `honestdid, delta(rm) mvec(1)` | `sp.honest_did_from_moments(method="relative_magnitude", m_grid=[1])` | |
| `fect, method("ife") r(2) tol(1e-4)` | `sp.fect(method="ife", r=2, tol=1e-4, max_iter=10_000)` | the default `max_iter=1000` stops before the EM converges |
| `sdid_event, method("sc")` | `sp.sdid(method="sc", treat=)` | |
| `reg, vce(hc2 id, dfadjust)` | `sp.regress(robust="hc2", dfadjust=True)` | |
| `did_had, effects(4) placebo(3)` | `sp.did_had(effects=4, placebo=3)` | |
| `sdtest y, by(g)` | `sp.sdtest(data, y, by=g)` | |
