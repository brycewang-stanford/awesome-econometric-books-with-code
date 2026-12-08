* Huber, Causal Analysis (2023), Chapter 3 -- Stata reference run.
* The author's Stata code for R examples 1-6 (original/causal_analysis_stata_code.do)
* plus the export lines. The data are the R packages' data sets, written to
* $hca/csv by `python hca_data.py`; the bootstrap of example 3 loops over the
* NumPy resamples that ch03_experiments_regression.py writes to $hca/boot.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
parity_open ch03

* 1  ATE as a difference in means (JC)
import delimited "$hca/csv/JC.csv", clear asdouble
gen D = assignment
gen Y = earny4
summarize Y if D == 1
scalar mean1 = r(mean)
summarize Y if D == 0
scalar mean0 = r(mean)
pnum ex3_1 ey1 mean1 ey0 mean0 ate mean1-mean0

* 2  OLS with heteroskedasticity-robust (HC3) standard errors
regress Y D, vce(hc3)
pex ex3_2

* 3  bootstrap of the OLS coefficient, 1999 resamples (shared draws)
gen long obs = _n
preserve
merge 1:1 obs using "$hca/boot/ex3_3.dta", nogenerate assert(match)
tempname bb
tempfile bres
postfile `bb' double b using `bres'
forvalues r = 1/1999 {
    quietly regress Y D [fweight=w`r']
    post `bb' (_b[D])
}
postclose `bb'
use `bres', clear
summarize b
local bse = r(sd)
restore
quietly regress Y D
pest ex3_3 _b[D] `bse' e(N)
psc ex3_3_p 2*normal(-abs(_b[D]/`bse'))

* 4  two randomized treatments (wexpect)
import delimited "$hca/csv/wexpect.csv", clear asdouble
gen D1 = treatmentinformation
gen D2 = treatmentorder
gen Y = wexpect2
regress Y D1 D2, vce(hc3)
pex ex3_4

* 5  kernel regression of sales on newspaper advertising (marketing):
*    local-constant, Gaussian kernel, bandwidth by least-squares cross-validation
import delimited "$hca/csv/marketing.csv", clear asdouble
gen D = newspaper
gen Y = sales
npregress kernel Y D, estimator(constant) kernel(gaussian) noderivatives
psc ex3_5_bw e(bwidth)[1,1]
* the fitted curve at D = 0, 20, ..., 140, at the bandwidth the author's
* Stata code prints (18.31489)
npregress kernel Y D, estimator(constant) kernel(gaussian) noderivatives bwidth(18.31489, copy)
margins, at(D=(0(20)140)) nose
matrix M = r(b)
pnum ex3_5_fit m0 M[1,1] m20 M[1,2] m40 M[1,3] m60 M[1,4] m80 M[1,5] m100 M[1,6] m120 M[1,7] m140 M[1,8]

* 6  covariates in an experiment (coffeeleaflet)
import delimited "$hca/csv/coffeeleaflet.csv", clear asdouble
gen D = treatment
gen Y = awarewaste
regress Y D mumedu sex, vce(hc3)
pex ex3_6

parity_close
