# Gerber and Green, *Field Experiments* — in StatsPAI

<img src="cover.jpg" alt="Cover of Field Experiments" width="180" align="right">

Alan S. Gerber and Donald P. Green, *Field Experiments: Design, Analysis,
and Interpretation* (W. W. Norton, 2012). Data and code: Yale ISPS Dataverse,
<https://doi.org/10.60600/YU/VUH8KD>. The authors' R scripts and do-files,
chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 91 results; 80 identical, 1 within 1e-2 (a constant
that is 0 by construction), none differ, and 10 Monte Carlo
randomization-inference p-values that agree within Monte Carlo error 🎲
(StatsPAI and Stata each draw their own assignments).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-gerber-green-field-experiments-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-gerber-green-field-experiments-done.md).

## Run it

```bash
pip install statspai jupytext
python ffe_data.py                     # downloads the book's data once (42 MB, slow server)
python ch03_sampling_distributions.py  # or open notebooks/ch03_sampling_distributions.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch03.do`).
Several chapters share simulated data or assignments with Stata: run the
Python script of a chapter before its do-file; the files go to
`~/.cache/ffe-data/sim` (or `$FFE_CACHE/sim`). Chapter 7's Lee bounds use
the SSC package `leebounds` (`ssc install leebounds`).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Causal inference and experimentation](ch02_potential_outcomes.py) | [ipynb](notebooks/ch02_potential_outcomes.ipynb) | [do](stata/ch02.do) | 2/2 ✅ |
| 3 | [Sampling distributions, statistical inference and hypothesis testing](ch03_sampling_distributions.py) | [ipynb](notebooks/ch03_sampling_distributions.ipynb) | [do](stata/ch03.do) | 10 ✅ · 4 🎲 |
| 4 | [Using covariates in experimental design and analysis](ch04_covariates_blocking.py) | [ipynb](notebooks/ch04_covariates_blocking.ipynb) | [do](stata/ch04.do) | 6 ✅ · 1 🎲 |
| 5 | [One-sided noncompliance](ch05_one_sided_noncompliance.py) | [ipynb](notebooks/ch05_one_sided_noncompliance.ipynb) | [do](stata/ch05.do) | 5 ✅ · 1 ⚠️ |
| 6 | [Two-sided noncompliance](ch06_two_sided_noncompliance.py) | [ipynb](notebooks/ch06_two_sided_noncompliance.ipynb) | [do](stata/ch06.do) | 19/19 ✅ |
| 7 | [Attrition](ch07_attrition.py) | [ipynb](notebooks/ch07_attrition.ipynb) | [do](stata/ch07.do) | 8/8 ✅ |
| 8 | [Interference between experimental units](ch08_interference.py) | [ipynb](notebooks/ch08_interference.ipynb) | [do](stata/ch08.do) | 6/6 ✅ |
| 9 | [Heterogeneous treatment effects](ch09_heterogeneity.py) | [ipynb](notebooks/ch09_heterogeneity.ipynb) | [do](stata/ch09.do) | 10 ✅ · 5 🎲 |
| 10 | [Mediation](ch10_mediation.py) | [ipynb](notebooks/ch10_mediation.ipynb) | [do](stata/ch10.do) | 4/4 ✅ |
| 11 | [Integration of research findings](ch11_bayesian_dupas.py) | [ipynb](notebooks/ch11_bayesian_dupas.ipynb) | [do](stata/ch11.do) | 6/6 ✅ |
| 13 | [Writing a proposal, research report and journal article](ch13_reporting.py) | [ipynb](notebooks/ch13_reporting.ipynb) | [do](stata/ch13.do) | 4/4 ✅ |

Chapter 12 (instructive examples of experimental design) has data but no
code and is not covered; chapter 1 has neither.

What the differences are:

- 🎲 Randomization-inference p-values over a Monte Carlo sample of
  assignments (chapter 3: the Arceneaux cluster experiment, 100,000 draws;
  chapter 4: Figure 4.3, 10,000; chapter 9: Figure 9.1 and the Rosen
  experiment, 20,000): `sp.ri_test` and Stata's Mata each draw their own
  assignments, and the two p-values differ by less than 3 Monte Carlo
  standard errors. Where the assignments can be enumerated (Box 3.7's
  184,756, Exercise 10.3's 924) both sides use all of them and agree
  exactly.
- ⚠️ `ex5_2_itt_d`: the constant of the regression of contact on
  assignment is 0 by construction (no control was contacted) and comes out
  as −8e-15 on both sides; its relative difference is rounding noise.

**Choices made in this port.**

- **R's random numbers.** Every simulation in the book uses R's generator,
  which Python cannot reproduce. Simulated data and fixed sets of
  assignments are drawn once with NumPy and written to files that the
  Stata run reads (chapters 4, 6, 7, 8, 9, 10); the book's published
  Monte Carlo numbers are therefore not reproduced digit by digit.
- **Frequency weights.** `sp.regress` and `sp.ivreg` (StatsPAI 1.47.0)
  refuse frequency weights, so the rows of the authors' Table 6.5 data are
  repeated `wt` times; N, degrees of freedom and standard errors are then
  Stata's `[fw=wt]` ones.
- **2SLS standard errors** divide by N − K, as R's `ivreg` and
  `sp.ivreg`; the do-files use `ivregress ..., small`. R's HC3 for an IV
  fit (sandwich's default) has no Stata counterpart and is printed only.
- **Attrition bounds.** StatsPAI has no Manski extreme-value bounds for
  missing outcomes (`sp.manski_bounds` is for non-random treatment and
  drops missing outcomes); the authors' `manski2()` is written in NumPy and
  checked against Stata, and `sp.lee_bounds` is compared with `leebounds`.
- **Interference.** The exposure probabilities of chapter 8 are simulated
  as in the R code; the same contrasts with exact probabilities come from
  `sp.network_exposure(design="complete")` and are checked against
  hypergeometric probabilities computed in Stata.
- **Figure 9.1's F statistic** is the conventional one (the R code divides
  by the number of permutations instead of N − K; the p-value is the same).
- **Chapter 13** uses Z = 1 for a four-year term, as the R code
  (`dshort_term == "4 years"`, stored as 0).

**Not covered.** The figures (histograms, maps, density and scatter
plots); Monte Carlo quantiles and the 2.5/97.5% interval of chapter 9's
three-way interaction (printed); `Chapter9_RI_for_multiple_comparisons.R`
(a 100 × 100 Monte Carlo of a multiple-comparison correction); the
re-randomization distributions of chapter 8 and the Table 7.6 simulation
(rerun in Python with fewer draws and printed); chapter 12; the two largest
data files (`Gerber_Green_AAAPSS_2005`, `Gerber_et_al_APSR_2008`) and the
exercise data, which have no code.

## Data

```bash
pip install -r ../../requirements.txt
python ffe_data.py      # downloads the data once into ~/.cache/ffe-data (42 MB)
```

```python
from ffe_data import read
df = read("Gerber_Green_APSRsubset_2005")     # stem alone: picks the .dta file
df = read("GerberGreenBook_Chapter3_Table_3_1.csv")
```

The authors deposited the data of the book's examples and exercises, with
their R scripts, on Yale's ISPS Dataverse (doi:10.60600/YU/VUH8KD). The
dataset is pinned at version 4.0 by its Dataverse file ids;
[`ffe_data.py`](ffe_data.py) downloads each file from
`https://dataverse.yale.edu/api/access/datafile/<id>` into `~/.cache/ffe-data`
(or `$FFE_CACHE`). For the tables Dataverse converted to tab-separated text
on upload, it asks for the original file the authors uploaded
(`?format=original`: Stata `.dta`, `.csv` or `.RData`). The Dataverse lists
"Custom Dataset Terms" as its terms of use and asks nothing before a
download. Yale's server is slow (the first download took 12 minutes).

A data set is named by its file name. Nine tables were uploaded twice, as
`.dta` and as `.csv`; both are kept, and `read(stem)` picks the `.dta`.
Files named `GerberGreenBook_Chapter<N>_...` belong to chapter N; the others
are named after the study they come from.

| File | Rows × cols |
|---|---|
| `Angrist_et_al_AER_2006.dta` | 4,044 × 15 |
| `Arceneaux_AAAPSSsubset_2005.dta` | 9,712 × 24 |
| `Bertrand_Mullainathan_AEA_2004.dta` | 4,870 × 4 |
| `Bhavnani_APSR_2009.dta` | 227 × 4 |
| `Camerer_JPEsubset_1998.csv` | 34 × 4 |
| `Camerer_JPEsubset_1998.dta` | 34 × 4 |
| `Campbell_Goldstein_MetaAnalysis.dta` | 4 × 4 |
| `Campbell_WorkingPaper_2009.dta` | 719 × 9 |
| `Chapter_11_Dupas_2010_Dataset.csv` | 1,120 × 3 |
| `Clingingsmith_et_al_QJE_2009dta.dta` | 958 × 8 |
| `Dupas_WorkingPaper_2010.dta` | 4 × 3 |
| `Fieldhouse_et_al_unpublished_2010_expanded.dta` | 15,300 × 6 |
| `Gendelman_2004.csv` | 18 × 5 |
| `Gendelman_2004.dta` | 18 × 5 |
| `Gerber_et_al_APSR_2008.dta` | 344,084 × 7 |
| `Gerber_Green_AAAPSS_2005.csv` | 940,715 × 4 |
| `Gerber_Green_AAAPSS_2005.dta` | 940,715 × 4 |
| `Gerber_Green_APSRsubset_2005.dta` | 31,098 × 25 |
| `GerberGreebBook_Chapter9_Rosen.dta` | 400 × 4 |
| `GerberGreenBook_Chapter10_Table_10_1.csv` | 6 × 11 |
| `GerberGreenBook_Chapter11_Table_11_2.csv` | 7 × 6 |
| `GerberGreenBook_Chapter11_Table_11_3.csv` | 26 × 10 |
| `GerberGreenBook_Chapter12_Table_12_2.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_3.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_4.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_5.csv` | 6 × 8 |
| `GerberGreenBook_Chapter12_Table_12_7.csv` | 5 × 6 |
| `GerberGreenBook_Chapter12_Table_12_8.csv` | 5 × 5 |
| `GerberGreenBook_Chapter2_HowToRandomize_7treat2.RData` | 7 × 1 |
| `GerberGreenBook_Chapter2_Table_2_1.csv` | 7 × 4 |
| `GerberGreenBook_Chapter2_Table_2_2.csv` | 7 × 4 |
| `GerberGreenBook_Chapter3_Donations.csv` | 20 × 2 |
| `GerberGreenBook_Chapter3_Exercise_3_5.csv` | 7 × 3 |
| `GerberGreenBook_Chapter3_Exercise_3_5.dta` | 7 × 3 |
| `GerberGreenBook_Chapter3_Table_3_1.csv` | 13 × 2 |
| `GerberGreenBook_Chapter3_Table_3_2.csv` | 22 × 3 |
| `GerberGreenBook_Chapter3_Table_3_3.csv` | 14 × 4 |
| `GerberGreenBook_Chapter3_Table_3_4.csv` | 14 × 4 |
| `GerberGreenBook_Chapter3_Table_3_5.csv` | 14 × 3 |
| `GerberGreenBook_Chapter3_Table_3_6.csv` | 12 × 6 |
| `GerberGreenBook_Chapter3_Table_3_7.csv` | 12 × 6 |
| `GerberGreenBook_Chapter4_Combined_Table_4_1_4_2.dta` | 40 × 21 |
| `GerberGreenBook_Chapter4_Exercises_4-5.csv` | 40 × 6 |
| `GerberGreenBook_Chapter4_Exercises_4-5.dta` | 40 × 6 |
| `GerberGreenBook_Chapter4_Simulated_TeacherOutput.dta` | 100,000 × 15 |
| `GerberGreenBook_Chapter4_Simulated_Teacheroutputblock.dta` | 100,000 × 21 |
| `GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak.dta` | 100,000 × 21 |
| `GerberGreenBook_Chapter4_Table_4_1.csv` | 40 × 6 |
| `GerberGreenBook_Chapter4_Table_4_2.csv` | 40 × 7 |
| `GerberGreenBook_Chapter5_Table_5_1.csv` | 9 × 6 |
| `GerberGreenBook_Chapter6_ft19_mss_repdata.dta` | 743 × 200 |
| `GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta` | 32 × 11 |
| `GerberGreenBook_Chapter6_Table_6_1.csv` | 10 × 8 |
| `GerberGreenBook_Chapter6_Table_6_4.csv` | 32 × 8 |
| `GerberGreenBook_Chapter7_Table_7_1.csv` | 8 × 7 |
| `GerberGreenBook_Chapter7_Table_7_2.csv` | 8 × 8 |
| `GerberGreenBook_Chapter7_Table_7_7.csv` | 4 × 8 |
| `GerberGreenBook_Chapter8_Exercise_9c.csv` | 100 × 8 |
| `GerberGreenBook_Chapter8_Table_8_1.csv` | 3 × 5 |
| `GerberGreenBook_Chapter8_Table_8_2.csv` | 5 × 4 |
| `GerberGreenBook_Chapter8_Table_8_3.csv` | 5 × 9 |
| `GerberGreenBook_Chapter8_Table_8_4_8_5.dta` | 30 × 16 |
| `GerberGreenBook_Chapter8_Table_8_6.csv` | 2 × 5 |
| `GerberGreenBook_Chapter8_Table_8_7.csv` | 8 × 10 |
| `GerberGreenBook_Chapter8_Table_8_8.csv` | 8 × 7 |
| `GerberGreenBook_Chapter8_Table_8_9.csv` | 3 × 4 |
| `GerberGreenBook_Chapter9_Data_Figure_9_1.dta` | 200 × 10 |
| `GerberGreenBook_Chapter9_Table_9_1.csv` | 2 × 5 |
| `GerberGreenBook_Chapter9_Table_9_2.csv` | 2 × 9 |
| `Guan_Green_CPS_2006.dta` | 4,024 × 4 |
| `Hough_WorkingPaper_2010.csv` | 26 × 8 |
| `Hough_WorkingPaper_2010.dta` | 26 × 8 |
| `Howell_Peterson_BIP_2002.csv` | 1,851 × 4 |
| `Howell_Peterson_BIP_2002.dta` | 1,851 × 4 |
| `Hyde_POP_2012.csv` | 1,971 × 3 |
| `Hyde_POP_2012.dta` | 1,971 × 3 |
| `Middleton_Rogers_AI_2010.csv` | 65 × 3 |
| `Middleton_Rogers_AI_2010.dta` | 65 × 3 |
| `Mullainathan_et_al_BookChapterSubset_2010.csv` | 1,000 × 3 |
| `OBrien_Patsiorkovski_ICPSR_1999.dta` | 462 × 8 |
| `Rind_Bordia_JASP_1996.dta` | 89 × 5 |
| `Titiunik_WorkingPaper_2010.dta` | 124 × 6 |
| `Titiunik_WorkingPaper_2010_ch3.dta` | 66 × 3 |

## Original code

[`original/`](original/), 25 files: the authors' R scripts (23) and two
do-files from the same Dataverse dataset, named by the box, table, figure or
exercise they reproduce.

## Gaps

- The Dataverse also holds the book's online appendices and errata as PDFs;
  they are neither data nor code and are not kept.
- Not every data file has a script: chapter 12's tables, for one, come
  without code.
