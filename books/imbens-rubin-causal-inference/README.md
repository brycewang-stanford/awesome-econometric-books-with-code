# Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference for Statistics, Social, and Biomedical Sciences" width="180" align="right">

Guido W. Imbens and Donald B. Rubin, *Causal Inference for Statistics,
Social, and Biomedical Sciences: An Introduction* (Cambridge University
Press, 2015). <https://doi.org/10.1017/CBO9781139025751>

The authors publish no code and few data. This port takes the methods of
each chapter to the open data the book analyses — the NSW job-training
experiment, Project STAR, the Electric Company experiment, Lalonde's NSW
trainees against CPS and PSID comparison groups, and the influenza-vaccine
encouragement experiment — re-runs them with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checks them
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.62.0): 42 of 47 results identical, 5 Monte Carlo p-values
within Monte Carlo error, none differ.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

The example ids (`ex6_1_neyman`, `ex18_1_att_m1`, ...) are this port's,
numbered by chapter. They are not the book's table numbers, and the book's
printed numbers are not reproduced: its own extracts of these data sets are
not published, and no copy of the book was at hand (see *Gaps*).

## Run it

```bash
pip install statspai jupytext
python ir_data.py                  # downloads the data once
python ch13_21_observational.py    # or open notebooks/ch13_21_observational.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`ir_setup.do` sets the
data cache).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 5–7 | [Fisher exact p-values, Neyman, regression (NSW experiment)](ch05_07_randomized.py) | [ipynb](notebooks/ch05_07_randomized.ipynb) | [do](stata/ch05.do) | 9 ✅ · 3 🎲 |
| 8 | [Model-based inference: the deterministic parts of Matsuura's model 3](ch08_model_based.py) | [ipynb](notebooks/ch08_model_based.ipynb) | [do](stata/ch08.do) | 3/3 ✅ |
| 9 | [Stratified experiments: Project STAR](ch09_stratified.py) | [ipynb](notebooks/ch09_stratified.ipynb) | [do](stata/ch09.do) | 3 ✅ · 2 🎲 |
| 10 | [Paired experiments: the Electric Company](ch10_paired.py) | [ipynb](notebooks/ch10_paired.ipynb) | [do](stata/ch10.do) | 6/6 ✅ |
| 13–21 | [Propensity score, overlap, trimming, subclassification, matching, weighting (Lalonde)](ch13_21_observational.py) | [ipynb](notebooks/ch13_21_observational.ipynb) | [do](stata/ch13.do) | 16/16 ✅ |
| 23–25 | [Noncompliance: ITT, LATE, principal strata (flu vaccine)](ch23_25_noncompliance.py) | [ipynb](notebooks/ch23_25_noncompliance.ipynb) | [do](stata/ch23.do) | 5/5 ✅ |

Some results worth knowing:

- Chapter 8: the imputation estimate from the two arm-specific regressions
  of Matsuura's model 3 is 1.5695 (thousand dollars), against his Stan
  posterior mean of 1.57 (0.50).
- Chapter 10: the exact Fisher interval for a constant effect (the null
  effects the test does not reject at 5%, on a grid of 0.1) runs from 2.0 to
  25.5 points.
- Chapter 13: the book's stepwise algorithm (`sp.ps_select`) selects five of
  the six candidate linear terms (all but `education`) and five second-order
  terms (`age²`, `u74·u75`, `re74·age`, `re75·married`, `re75·u74`); the same
  terms, in the same order, in Stata.
- Chapter 16: the optimal trimming threshold is α = 0.0792; 434 units remain
  (152 trainees, 282 CPS controls), split into 5 blocks in chapter 17 by the
  book's rule (`sp.ps_blocks`; Stata runs the same rule on its own score).
- Chapter 18: bias-adjusted matching gives an ATT of 1.81 (s.e. 0.90) with
  the CPS controls and 2.10 (0.81) with the PSID controls; the pseudo-outcome
  "effects" on 1975 earnings are −1.26 (0.34) and −1.65 (0.86).
- Chapter 23: the LATE of vaccination on hospitalization is −0.26, against the
  Bayesian −0.15 of Matsuura's chapter-25 model (which relaxes the exclusion
  restriction for never-takers).

What the differences are:

- 🎲 `ex5_1_fep`, `ex5_2_fep_rank`, `ex5_3_fep_ks`, `ex9_2_fep`,
  `ex9_3_fep_ols`: Fisher p-values from 5,000 random assignments on each
  side (the NSW and STAR designs have far too many assignments to
  enumerate); all within three Monte Carlo standard errors. The 256
  assignments of the paired Electric Company design are enumerated on both
  sides, so `ex10_2_fep`, `ex10_3_fep_x` and the Fisher interval
  `ex10_5_fisher_ci` are exact.

Standard-error choices that matter: `sp.ivreg(robust="hc0")` for Stata's
`ivregress, vce(robust)` (no `N/(N−K)` factor); `sp.aipw(se_method="sandwich")`
for `teffects aipw` (the default influence-function variance ignores the
estimation of the nuisance models and differs by 2.6% here);
`sp.ipw(se_method="sandwich")` for `teffects ipw`;
`sp.bal_tab(binary="std_sample")` for the book's normalized difference of a
binary covariate (sample variances; `binary="std"` uses `p(1−p)`).

Not covered (no StatsPAI counterpart, listed in the notes on StatsPAI): the
Bayesian model-based imputation of chapters 8–10 and the Bayesian principal
stratification of chapter 25 (Matsuura's Stan models). Also left out: the
data sets that are not published (honey and cough, teacher incentives,
barbiturates, the lottery, vitamin A), the Fisher interval by test
inversion for the NSW experiment (5,000 random permutations per grid point;
chapter 10 computes it exactly for the paired design), the matched-sample
design of chapter 15, the sensitivity analyses of chapter 22, and the plots.

## Data

```bash
pip install -r ../../requirements.txt
python ir_data.py      # downloads the data once into ~/.cache/ir-data
```

```python
from ir_data import read
df = read("STAR_Imbens_Rubin_Chap9")
```

The authors publish no data or code for the book. [`ir_data.py`](ir_data.py)
takes the data from two open sources, into `~/.cache/ir-data` (or
`$IR_CACHE`):

- Kentaro Matsuura's reproductions of the book's model-based chapters,
  [MatsuuraKentaro/reproducing_references](https://github.com/MatsuuraKentaro/reproducing_references/tree/main/Imbens_and_Rubin_2015)
  (fixed commit `98b8b3b`): CSV files he built from the book for chapters 8,
  9, 10 and 25.
- Rajeev Dehejia's copies of Lalonde's NSW data
  (<https://users.nber.org/~rdehejia/nswdata2.html>, CC BY-NC 2.0): the
  experimental sample and the CPS and PSID comparison groups, behind the
  book's observational Lalonde examples. The book's own extracts may differ
  from these in details.

| Data set | Chapter | Rows × cols |
|---|---|---|
| `nsw_dw` | 8: NSW job-training experiment, Dehejia-Wahba sample (Matsuura) | 445 × 11 |
| `STAR_Imbens_Rubin_Chap9` | 9: Project STAR, classes within schools (Matsuura) | 68 × 4 |
| `CTW_Imbens_Rubin_Chap10` | 10: Electric Company paired experiment (Matsuura) | 16 × 4 |
| `flu` | 25: influenza-vaccine encouragement experiment (Matsuura) | 2,891 × 7 |
| `dehejia_nsw_dw` | Lalonde NSW experimental sample (Dehejia) | 445 × 11 |
| `dehejia_cps_controls` | Lalonde CPS comparison group (Dehejia) | 15,992 × 11 |
| `dehejia_psid_controls` | Lalonde PSID comparison group (Dehejia) | 2,490 × 11 |

## Original code

[`original/`](original/), 16 files: Matsuura's R drivers and Stan models
for the model-based analyses of chapters 8, 9, 10 and 25 (and his result
summary for chapter 25). They reproduce only those four chapters.

## Gaps

- No code or data from the authors. The data of the other chapters are not
  openly published (for instance the Imbens–Rubin–Sacerdote lottery data and
  the Reinisch et al. barbiturate data); small tables printed in the book
  would have to be typed in.
- The Lalonde files are Dehejia's versions, not the book's extracts.
