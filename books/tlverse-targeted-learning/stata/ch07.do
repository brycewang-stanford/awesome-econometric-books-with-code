* Targeted Learning in R (tlverse handbook), Chapter 7: TMLE for the ATE (tmle3).
* The TMLE steps are in tmle_ate.ado.
do tl_setup.do
parity_open ch07
import delimited using "$tl/tmle.csv", clear asdouble varnames(1) case(preserve)
file open fn using "$tl/tmle_names.txt", read
file read fn names
file close fn

* 7.3 treatment-specific means of the 7 arms (all rows)
forvalues k = 2/7 {
    gen double arm`k' = trk == `k'
}
quietly regress whz arm2-arm7 `names'
preserve
forvalues k = 1/7 {
    forvalues j = 2/7 {
        quietly replace arm`j' = (`j' == `k')
    }
    quietly predict double q`k', xb
}
keep q1-q7
tempfile qq
save `qq'
restore
merge 1:1 _n using `qq', nogenerate
quietly predict double qobs, xb
forvalues k = 1/7 {
    gen double A`k' = trk == `k'
    quietly logit A`k' `names'
    quietly predict double g`k', pr
    * Arm 5: delta_momage = 0 predicts A5 = 0 perfectly; Stata drops those 18 rows
    * from the logit and leaves g missing. R's glm (and sp.logit with
    * perfect_prediction="keep") keep them with a
    * fitted g near 0, which the TMLE bounds to 0.025: do the same.
    replace g`k' = 0 if missing(g`k')
    tmle_ate whz A`k' qobs q`k' g`k', ey1 gen(ic`k')
    pbse ex7_3 TSM_`k' r(psi) r(se)
    local tsm`k' = r(psi)
}
file write pfile "ex7_3,_N," %21.0g (_N) "," _n
gen double dic = ic4 - ic1
quietly summarize dic
pbse ex7_3_ate ATE `tsm4'-`tsm1' r(sd)/sqrt(r(N)) r(N)

* 7.1 TMLE of the ATE, Nutrition + WSH (arm 4) vs Control (arm 1), GLM fits
keep if inlist(trk, 1, 4)
gen double A = trk == 4
quietly regress whz A `names'
gen double Asave = A
quietly replace A = 1
quietly predict double Q1, xb
quietly replace A = 0
quietly predict double Q0, xb
quietly replace A = Asave
quietly logit A `names'
quietly predict double g, pr
tmle_ate whz A Q0 Q1 g
pbse ex7_1 ATE r(psi) r(se) r(N)

* 7.2 AIPW with the same GLMs
teffects aipw (whz `names') (A `names', logit)
pbse ex7_2 ATE _b[ATE:r1vs0.A] _se[ATE:r1vs0.A] e(N)

* 7.4 the exercise: cpp, parity01 -> haz01 (binary outcome)
import delimited using "$tl/cpp.csv", clear asdouble varnames(1) case(preserve)
local W "apgar1 apgar5 gagebrth mage meducyrs sexn delta_apgar1 delta_apgar5 delta_meducyrs"
quietly logit haz01 parity01 `W'
gen double Asave = parity01
quietly replace parity01 = 1
quietly predict double Q1, pr
quietly replace parity01 = 0
quietly predict double Q0, pr
quietly replace parity01 = Asave
quietly logit parity01 `W'
quietly predict double g, pr
tmle_ate haz01 parity01 Q0 Q1 g, binary
pbse ex7_4 ATE r(psi) r(se) r(N)
parity_close
