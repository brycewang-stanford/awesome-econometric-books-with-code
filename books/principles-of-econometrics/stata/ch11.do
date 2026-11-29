* Principles of Econometrics (5th ed.), Chapter 11: simultaneous equations
* models -- Stata reference run of chap11.do (Adkins and Hill). endoglast
* reposts e(b) in StatsPAI's order (exogenous, instrumented, constant).
clear all
do poe_setup.do
parity_open ch11

* Example 11.1  Supply and demand for truffles
use "$poe/truffles", clear
reg q ps di pf
pex ex11_1_rf_q
reg p ps di pf
pex ex11_1_rf_p
predict phat
reg q phat ps di
pex ex11_1_2sls_hand
ivregress 2sls q (p=pf) ps di
endoglast
pex ex11_1_demand
ivregress 2sls q (p=pf) ps di, small
estat firststage
matrix F = r(singleresults)
psc ex11_1_demand_f F[1,4]
endoglast
pex ex11_1_demand_small
ivregress 2sls q (p=ps di) pf, small
estat firststage
matrix F = r(singleresults)
psc ex11_1_supply_f F[1,4]
endoglast
pex ex11_1_supply
reg3 (q p ps di) (q p pf), endog(q p) 2sls
pall ex11_1_reg3

* Example 11.2  The Fulton fish market
use "$poe/fultonfish", clear
reg lquan mon tue wed thu stormy
pex ex11_2_rf_q
reg lprice mon tue wed thu stormy
pex ex11_2_rf_p
test mon tue wed thu
psc ex11_2_f r(F)
ivregress 2sls lquan (lprice=stormy) mon tue wed thu, small
estat firststage
matrix F = r(singleresults)
psc ex11_2_fs_f F[1,4]
endoglast
pex ex11_2_iv

* Example 11.4  LIML estimates of the labor supply equation
use "$poe/mroz", clear
drop if lfp == 0
gen nwifeinc = (faminc-wage*hours)/1000
gen exper2 = exper^2
ivregress liml hours kidsl6 nwifeinc (mtr educ = mothereduc fathereduc exper)
psc ex11_4_liml0_kappa e(kappa)
endoglast
pex ex11_4_liml0
local k = 0
foreach spec in "(mtr = exper) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2 largecity) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2 largecity unemployment) educ kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc) kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc exper) kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc exper exper2) kidsl6 nwifeinc" {
    local ++k
    ivregress liml hours `spec', small
    psc ex11_4_liml`k'_kappa e(kappa)
    endoglast
    pex ex11_4_liml`k'
}
* k-class by hand: 2SLS with mtr - kappa*vhat as the instrument
quietly ivregress liml hours (mtr = exper exper2) educ kidsl6 nwifeinc, small
scalar kvalue = e(kappa)
reg mtr exper exper2 educ kidsl6 nwifeinc
predict vhat, r
gen emtr = mtr - kvalue*vhat
ivregress 2sls hours (mtr = emtr) educ kidsl6 nwifeinc, small
endoglast
pex ex11_4_kclass

* Example 11.5  Fuller's modified LIML, alpha = 1
local k = 0
foreach spec in "(mtr educ = mothereduc fathereduc exper) kidsl6 nwifeinc" ///
    "(mtr = exper) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2 largecity) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2 largecity unemployment) educ kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc) kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc exper exper2) kidsl6 nwifeinc" {
    local ++k
    ivreg2 hours `spec', fuller(1) small
    psc ex11_5_fuller`k'_kclass e(kclass)
    endoglast
    pex ex11_5_fuller`k'
}

* Appendix 11  Monte Carlo: pi = 0.5, rho = 0.8 (the draws of Chapter 10)
capture program drop kone
program define kone, rclass
    syntax [if] [in]
    marksample touse
    quietly {
        ivregress 2sls y (x=z1 z2 z3) if `touse', small
        return scalar b2sls = _b[x]
        return scalar se2sls = _se[x]
        return scalar r2sls = abs((_b[x]-1)/_se[x]) > invttail(e(N)-2, .025)
        ivregress liml y (x=z1 z2 z3) if `touse', small
        return scalar bliml = _b[x]
        return scalar seliml = _se[x]
        return scalar rliml = abs((_b[x]-1)/_se[x]) > invttail(e(N)-2, .025)
        foreach a in 1 4 {
            ivreg2 y (x=z1 z2 z3) if `touse', small fuller(`a')
            return scalar bfull`a' = _b[x]
            return scalar sefull`a' = _se[x]
            return scalar rfull`a' = abs((_b[x]-1)/_se[x]) > invttail(e(N)-2, .025)
        }
    }
end
import delimited using "$poe/mc_ch10_iv.csv", clear asdouble
gen double e = a
gen double v = 0.8*a + sqrt(1 - 0.8^2)*b
gen double x = 0.5*z1 + 0.5*z2 + 0.5*z3 + v
gen double y = x + e
sort rep i
mcrun kone, reps(1000) n(100) stats(b2sls se2sls r2sls bliml seliml rliml bfull1 sefull1 rfull1 bfull4 sefull4 rfull4)
foreach m in 2sls liml full1 full4 {
    gen mse`m' = (b`m'-1)^2
}
foreach v in b2sls se2sls r2sls mse2sls bliml seliml rliml mseliml bfull1 sefull1 rfull1 msefull1 ///
    bfull4 sefull4 rfull4 msefull4 {
    summarize `v'
    file write pfile "ex11a_1_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}
parity_close
