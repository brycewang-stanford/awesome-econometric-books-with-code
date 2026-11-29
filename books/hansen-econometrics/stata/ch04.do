* Hansen, Econometrics, Chapter 4: least squares regression -- Stata
* reference run of chapter4.do (Tables 4.1 and 4.2).
clear all
do hansen_setup.do
parity_open ch04

use "$h/cps09mar", clear
gen wage = ln(earnings/(hours*week))
gen experience = age - education - 6
gen exp2 = (experience^2)/100
gen mbf = (race == 2) & (marital <= 2) & (female == 1)
gen sam = (race == 4) & (marital == 7) & (female == 0)

* Table 4.1
reg wage education if (mbf == 1) & (experience == 12)
pex sec4_15_mbf_ols
reg wage education if (mbf == 1) & (experience == 12), r
pex sec4_15_mbf_hc1
reg wage education if (mbf == 1) & (experience == 12), vce(hc2)
pex sec4_15_mbf_hc2
reg wage education if (mbf == 1) & (experience == 12), vce(hc3)
pex sec4_15_mbf_hc3

* Equation 3.13
reg wage education experience exp2 if (sam == 1)
pex sec4_15_sam_ols
reg wage education experience exp2 if (sam == 1), r
pex sec4_15_sam_hc1
reg wage education experience exp2 if (sam == 1), vce(hc2)
pex sec4_15_sam_hc2
reg wage education experience exp2 if (sam == 1), vce(hc3)
pex sec4_15_sam_hc3

* Table 4.2
gen marriedF = (marital <= 3) & (female == 1)
gen marriedM = (marital <= 3) & (female == 0)
gen unionF = (union == 1) & (female == 1)
gen unionM = (union == 1) & (female == 0)
gen fmarriedF = (marital <= 6) & (marital > 3) & (female == 1)
gen fmarriedM = (marital <= 6) & (marital > 3) & (female == 0)
gen black = (race == 2)
gen american_indian = (race == 3)
gen asian = (race == 4)
gen mixed = (race >= 6)
reg wage education experience exp2 female unionF unionM marriedF marriedM fmarriedF fmarriedM ///
    hisp black american_indian asian mixed if (education > 11), vce(hc2)
pex sec4_19_table42

* Clustered standard errors: the Kenyan tracking experiment
use "$h/DDK2011", clear
egen testscore = std(totalscore)
reg testscore tracking, cluster(schoolid)
pex sec4_23_tracking

parity_close
