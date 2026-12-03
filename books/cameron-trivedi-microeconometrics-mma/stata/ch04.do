* Cameron and Trivedi, Chapter 4 -- linear models: robust standard errors,
* quantile regression and instrumental variables (mma04p1wls.do,
* mma04p2qreg.do, mma04p3iv.do, mma04p4ivweak.do).
clear all
do mma_setup.do
parity_open ch04

* ---- 4.5.3 Table 4.3: OLS, WLS and GLS (the book's generated data) ----
infile y x e u using "$mma/mma04p1wls.asc", clear
summarize y x e u
regress y x
pex ex4_3_ols
regress y x, robust
pex ex4_3_ols_robust
gen absx = abs(x)
regress y x [aweight=1/absx]
pex ex4_3_wls
regress y x [aweight=1/absx], robust
pex ex4_3_wls_robust
gen xsq = x*x
regress y x [aweight=1/xsq]
pex ex4_3_gls
regress y x [aweight=1/xsq], robust
pex ex4_3_gls_robust
gen try = y/x
gen trint = 1/x
gen trx = x/x
regress try trx trint, noconstant
pex ex4_3_gls_transformed

* ---- 4.6.4 quantile regression (Vietnam medical expenditure) ----
use "$mma/qreg0902.dta", clear
drop if lhhex12m == .
gen lntotal = lhhexp1
gen lnmed = lhhex12m
regress lnmed lntotal
pex sec4_6_ols
regress lnmed lntotal, robust
pex sec4_6_ols_robust
foreach q in 10 50 90 {
    qreg lnmed lntotal, quantile(.`q')
    pex sec4_6_q`q'
}
* Figure 4.1: sqreg with 200 bootstrap replications. The resamples are the
* shared draws of mma_sim.py: each quantile is refitted on every resample
* and the standard error is the standard deviation over the replications.
if "$mma_quick" == "" {
pbootw ch04_sqreg
local qs 5 10 15 20 25 30 35 40 45 50 55 60 65 70 75 80 85 90 95
tempname B
matrix `B' = J(200, 19, .)
forvalues r = 1/200 {
    local j = 0
    foreach q of local qs {
        local ++j
        quietly qreg lnmed lntotal [fweight=w`r'], quantile(`=`q'/100')
        matrix `B'[`r', `j'] = _b[lntotal]
    }
}
preserve
clear
svmat `B', names(b)
local j = 0
foreach q of local qs {
    local ++j
    quietly summarize b`j'
    local sd`q' = r(sd)
}
* the Wald test of [q25]lntotal = [q75]lntotal with the bootstrap covariance
gen d = b5 - b15
quietly summarize d
local sdd = r(sd)
restore
local j = 0
foreach q of local qs {
    local ++j
    quietly qreg lnmed lntotal, quantile(`=`q'/100')
    file write pfile "sec4_6_fig41_slopes,q`q'," %21.0g (_b[lntotal]) "," %21.0g (`sd`q'') _n
    if `q' == 25 local b25 = _b[lntotal]
    if `q' == 75 local b75 = _b[lntotal]
}
psc sec4_6_fig41_test_q25_q75 ((`b25' - `b75')/`sdd')^2
}

* ---- 4.8.8 Table 4.4: IV on generated data ----
infile y x z u v using "$mma/mma04p3iv.asc", clear
gen zcube = z*z*z
regress y x, robust
pex ex4_4_ols
ivregress 2sls y (x = z), small
pex ex4_4_iv_default
ivregress 2sls y (x = z), robust small
pex ex4_4_iv
regress y z
local byz = _b[z]
regress x z
psc ex4_4_iv_ratio `byz'/_b[z]
predict xhat, xb
regress y xhat, robust
pex ex4_4_twosls_by_hand
ivregress 2sls y (x = zcube), robust small
pex ex4_4_iv_zcube

* ---- 4.9.6 weak instruments: Card (1995) NLS young men ----
infile using "$mma/DATA66.dct", using("$mma/DATA66.dat") clear
keep if wage76 != . & grade76 != . & nlsflt == 1
global exog black south76 smsa76 reg2-reg9 smsa66 momdad14 sinmom14 nodaded nomomed daded momed famed1-famed8
regress wage76 grade76 exp76 expsq76 $exog
pex sec4_9_ols
estat hettest
psc sec4_9_hettest r(chi2)
regress wage76 grade76 exp76 expsq76 $exog, robust
pex sec4_9_ols_robust
* age76 = exp76 + grade76 + 6: ivregress (Stata 10 and later) drops age76 as
* collinear with the regressors and stops (not identified); the book's ivreg
* keeps it, and the instruments are not collinear among themselves.
version 8: ivreg wage76 $exog (grade76 exp76 expsq76 = col4 age76 agesq76 $exog)
pex sec4_9_iv
version 8: ivreg wage76 $exog (grade76 exp76 expsq76 = col4 age76 agesq76 $exog), robust
pex sec4_9_iv_robust
* first-stage R-squared and F tests of the excluded instruments
regress grade76 col4 age76 agesq76 $exog
psc sec4_9_r2_grade e(r2)
test col4 age76 agesq76
psc sec4_9_F_grade r(F)
regress grade76 $exog
psc sec4_9_r2_grade_noexcl e(r2)
regress exp76 col4 age76 agesq76 $exog
psc sec4_9_r2_exp e(r2)
test col4 age76 agesq76
psc sec4_9_F_exp r(F)
regress expsq76 col4 age76 agesq76 $exog
psc sec4_9_r2_expsq e(r2)
test col4 age76 agesq76
psc sec4_9_F_expsq r(F)
* Shea's partial R-squared for grade76
regress grade76 exp76 expsq76 $exog
predict x1res, resid
regress grade76 col4 age76 agesq76 $exog
predict grade76hat, xb
regress exp76 col4 age76 agesq76 $exog
predict exp76hat, xb
regress expsq76 col4 age76 agesq76 $exog
predict expsq76hat, xb
regress grade76hat exp76hat expsq76hat $exog
predict x1hatres, resid
correlate x1res x1hatres
psc sec4_9_shea r(rho)^2

parity_close
