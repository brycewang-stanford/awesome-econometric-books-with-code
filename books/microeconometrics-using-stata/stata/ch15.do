* Microeconometrics Using Stata (2nd ed.), Chapter 15: quantile regression --
* Stata reference run of mus215quantile.do. The simulated data come from
* mus_data.py; bootstrap standard errors (bsqreg, sqreg) and graphs are left
* out. Needs qreg2 (SSC).
clear all
do mus_setup.do
parity_open ch15

use "$mus/mus203mepsmedexp", clear
drop if ltotexp == .
psum sec15_2_summ ltotexp suppins totchr age female white
centile ltotexp, centile(25)
psc sec15_2_centile r(c_1)
qreg ltotexp, quantile(.25) nolog
pex sec15_2_q25_cons
qreg ltotexp suppins totchr age female white, quantile(.25) nolog
pex sec15_2_q25
predict double xb
generate double expxb = exp(xb)
summarize expxb
psc sec15_2_mult r(mean)

regress ltotexp suppins totchr age female white, vce(robust)
pex sec15_3_ols
foreach q in 25 50 75 {
    qreg ltotexp suppins totchr age female white, quantile(.`q') vce(robust)
    pex sec15_3_q`q'
}
qreg ltotexp suppins totchr age female white, quantile(.50)
pex sec15_4_iid
qreg2 ltotexp suppins totchr age female white, quantile(0.5)
pex sec15_4_qreg2
qreg2 ltotexp suppins totchr age female white, quantile(.50) cluster(educyr)
pex sec15_4_cluster
qreg2 totexp suppins totchr age female white, quantile(0.50) cluster(educyr)
pex sec15_4_levels_cluster
* the check-function loss at these coefficients: the solution is not unique
matrix bq = e(b)
matrix score double xbq = bq if e(sample)
generate double lossq = 0.5*abs(totexp - xbq)
quietly summarize lossq
psc sec15_4_levels_loss r(sum)
qui regress ltotexp suppins totchr age female white
estat hettest suppins totchr age female white, iid
psc sec15_4_hettest r(chi2)
sqreg ltotexp suppins totchr age female white, q(.25 .50 .75) reps(20)
matrix b = e(b)
local names : colfullnames b
foreach q in 25 50 75 {
    foreach v in suppins totchr age female white _cons {
        local j = colnumb(b, "q`q':`v'")
        psc sec15_4_sq_`q'_`v' b[1,`j']
    }
}

* Simulated heteroskedastic data: y = 1 + x2 + x3 + (0.1 + 0.5 x2) e
import delimited using "$mus/sim_ch15_het.csv", clear asdouble
generate double x3 = 5*n3
generate double e = 5*n4
generate double u = (.1 + 0.5*x2)*e
generate double y = 1 + 1*x2 + 1*x3 + u
psum sec15_5_summ e x2 x3 u y
regress y x2 x3
pex sec15_5_ols
regress y x2 x3, vce(robust)
pex sec15_5_ols_rob
foreach q in 25 50 75 {
    qreg y x2 x3, quantile(.`q')
    pex sec15_5_q`q'
}

* 15.6  Quantile treatment effects of supplementary insurance
use "$mus/mus203mepsmedexp", clear
qui drop if ltotexp == .
qreg ltotexp suppins, quantile(0.25) vce(robust) nolog
pex sec15_6_qte

parity_close
