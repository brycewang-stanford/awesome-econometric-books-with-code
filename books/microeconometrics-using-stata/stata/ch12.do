* Microeconometrics Using Stata (2nd ed.), Chapter 12: bootstrap methods --
* Stata reference run of mus212bootstrap.do. Stata and NumPy resample
* differently, so the bootstrap standard errors are not compared; the
* deterministic parts are, plus the wild cluster bootstrap (with 10
* clusters, Rademacher weights are enumerated exactly). Needs boottest.
clear all
do mus_setup.do
parity_open ch12

use "$mus/mus212bootdata", clear
psum sec12_3_summ docvis chronic age
poisson docvis chronic, vce(robust)
pex sec12_3_robust
poisson docvis chronic, vce(cluster age)
pex sec12_3_cluster
nbreg docvis chronic
pex sec12_4_nbreg
summarize docvis
psc sec12_4_cv r(sd)/r(mean)

* A two-step estimator computed by hand (point estimates)
use "$mus/mus219mepsambexp", clear
global xlist age female educ blhisp totchr ins
probit dy $xlist
predict double xb, xb
generate double invmills = normalden(xb)/normal(xb)
regress lny $xlist invmills if dy == 1
pex sec12_4_hand2step
heckman lny $xlist, select(dy = $xlist) twostep
pex sec12_4_heckman, eq(lny)

* The Hausman contrast OLS - 2SLS
use "$mus/mus207mepspresdrugs", clear
regress ldrugexp hi_empunion totchr age female blhisp linc
matrix bols = e(b)
ivregress 2sls ldrugexp (hi_empunion = ssiratio) totchr age female blhisp linc, vce(robust)
endoglast
matrix biv = e(b)
* reorder OLS to the order of the reposted 2SLS coefficients
matrix bd = (bols[1,2], bols[1,3], bols[1,4], bols[1,5], bols[1,6], bols[1,1], bols[1,7]) - biv
local k = 0
foreach v in totchr age female blhisp linc hi_empunion _cons {
    local ++k
    psc sec12_4_contrast_`v' bd[1,`k']
}

* 12.6  Few clusters: wild cluster bootstrap
use "$mus/mus212occfewcluster", clear
global xlist potexp potexpsq educ union nonwhite northe midw west
regress lnw occrate $xlist, vce(robust)
pex sec12_6_robust
regress lnw occrate $xlist, vce(cluster occ_id)
pex sec12_6_cluster
boottest occrate, seed(10101) reps(9999) weight(webb) nograph
psc sec12_6_webb_p r(p)
boottest occrate, seed(10101) reps(9999) nograph     // 2^10 < 9999: enumerated
psc sec12_6_rade_p r(p)
matrix ci = r(CI)
matrix list ci                                       // boottest's own interval
* The p-value is a step function of the null value (1,024 draws, steps of 2/1024).
* boottest interpolates the ends of its interval (-0.07982, -0.01104) and does not
* locate the steps, so they are located here by bisection on boottest's own
* p-value, from its interval widened by 0.01 on each side
local mid = (ci[1,1] + ci[1,2])/2
foreach e in lo hi {
    local in = `mid'
    local out = cond("`e'" == "lo", ci[1,1] - 0.01, ci[1,2] + 0.01)
    forvalues i = 1/40 {
        local try = (`in' + `out')/2
        quietly boottest occrate = `try', reps(9999) nograph noci
        if r(p) >= 0.05 local in = `try'
        else local out = `try'
    }
    psc sec12_6_rade_`e' `in'
}

* 12.7  Jackknife
use "$mus/mus212bootdata", clear
poisson docvis chronic, vce(jackknife, mse nodots)
pex sec12_7_jackknife

parity_close
