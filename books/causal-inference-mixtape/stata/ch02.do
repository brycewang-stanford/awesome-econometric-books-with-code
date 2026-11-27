* Cunningham, Causal Inference: The Mixtape (2021), Chapter 2 -- Stata reference run.
* The book's code (yule.do, reganat.do) plus the export lines (pex/psc) that feed
* ../parity/stata_results/ch02.csv. Run from this folder.
* Data: set the global mixtape to a local copy of the book's files to avoid
* downloading them; by default they are read from the book's repository.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
parity_open ch02

* 2.1 Yule (yule.do)
use "$mixtape/yule.dta", clear
regress paup outrelief old pop
pex ex2_1_yule

* 2.2 ols.do is a simulation (set seed 1): no parity, Stata's RNG differs from NumPy's.

* 2.3 Regression anatomy (reganat.do). The book uses -sysuse auto-; the same
* file is in the book's repository.
use "$mixtape/auto.dta", clear
regress price length
pex ex2_3_short
regress price length weight headroom mpg
pex ex2_3_long
regress length weight headroom mpg
predict double length_tilde, residuals
regress price length_tilde
pex ex2_3_anatomy

parity_close
