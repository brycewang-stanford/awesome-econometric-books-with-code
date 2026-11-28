* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 4 --
* Stata reference run. Quarter-of-birth IV (Angrist and Krueger 1991, 1980
* census, men born 1930-39) for Figure 4.1.1 and Tables 4.1.1, 4.1.2 and
* 4.6.2; the JTPA experiment (Abadie, Angrist and Imbens 2002, men) for
* Table 4.4.1. Built-in ivregress replaces ivreg2. The dummies are written
* out (as xi would) so that the StatsPAI script can use the same columns.
* Run `python mhe_data.py` first.
version 18
clear all
set more off
set maxvar 5000
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch04

infile double(lwklywge educ yob qob pob) using "$mhe/asciiqob.txt", clear

* Figure 4.1.1  First stage and reduced form by quarter of birth
preserve
gen yqob = yq(1900 + yob, qob)
collapse (mean) educ lwklywge, by(yqob)
psc ex4_1_1_ncells _N
forvalues i = 1/`=_N' {
    psc ex4_1_1_educ_`i' educ[`i']
    psc ex4_1_1_lwage_`i' lwklywge[`i']
}
restore

* dummies: year of birth (base 1930), state of birth (base: lowest code),
* quarter of birth (base Q1), and quarter x year / quarter x state
forvalues y = 31/39 {
    gen byte yob`y' = yob == `y'
}
levelsof pob, local(states)
gettoken base states : states
foreach p of local states {
    gen byte st`p' = pob == `p'
}
forvalues q = 1/4 {
    gen byte qob`q' = qob == `q'
}
forvalues q = 2/4 {
    forvalues y = 31/39 {
        gen byte q`q'y`y' = qob == `q' & yob == `y'
    }
    foreach p of local states {
        gen byte q`q'p`p' = qob == `q' & pob == `p'
    }
}
gen byte qob12 = qob <= 2
* age in quarters on the census date (1980q3). It enters as (age-160)/10 and
* its square: the same model as age and age^2, but ivregress liml loses the
* constant and a year dummy with the raw age in quarters squared (up to
* 40,000) and reports a wrong LIML estimate (see the README).
gen double age = yq(1980, 3) - yq(1900 + yob, qob)
gen double agec = (age - 160)/10
gen double agecsq = agec^2

local yobd "yob31-yob39"
local pobd "st*"
local qxy  "q2y31-q2y39 q3y31-q3y39 q4y31-q4y39"
local qxy_noq4y39 "q2y31-q2y39 q3y31-q3y39 q4y31-q4y38"
local qxp  "q2p* q3p* q4p*"

* Table 4.1.1  2SLS estimates of the economic returns to schooling
*              (robust standard errors)
reg lwklywge educ, robust
pex ex4_1_1_c1
reg lwklywge educ `yobd' `pobd', robust
psc ex4_1_1_c2_b _b[educ]
psc ex4_1_1_c2_se _se[educ]
ivregress 2sls lwklywge (educ = qob1), robust
psc ex4_1_1_c3_b _b[educ]
psc ex4_1_1_c3_se _se[educ]
ivregress 2sls lwklywge `yobd' `pobd' (educ = qob1), robust
psc ex4_1_1_c4_b _b[educ]
psc ex4_1_1_c4_se _se[educ]
ivregress 2sls lwklywge `yobd' `pobd' (educ = qob12), robust
psc ex4_1_1_c5_b _b[educ]
psc ex4_1_1_c5_se _se[educ]
ivregress 2sls lwklywge `yobd' `pobd' (educ = qob2 qob3 qob4), robust
psc ex4_1_1_c6_b _b[educ]
psc ex4_1_1_c6_se _se[educ]
ivregress 2sls lwklywge `yobd' `pobd' (educ = qob2 qob3 qob4 `qxy'), robust
psc ex4_1_1_c7_b _b[educ]
psc ex4_1_1_c7_se _se[educ]
* age and its square are linear in the quarter and year dummies, so qob4 and
* q4y39 are dropped from the instrument list (ivregress would drop them)
ivregress 2sls lwklywge `yobd' `pobd' agec agecsq (educ = qob2 qob3 `qxy_noq4y39'), robust
psc ex4_1_1_c8_b _b[educ]
psc ex4_1_1_c8_se _se[educ]

* Table 4.1.2  Wald estimates: born in the 3rd or 4th quarter vs the 1st or 2nd
gen byte z = qob >= 3
foreach v in lwklywge educ {
    ttest `v', by(z)
    psc ex4_1_2_`v'_m0 r(mu_1)
    psc ex4_1_2_`v'_m1 r(mu_2)
    psc ex4_1_2_`v'_diff r(mu_2) - r(mu_1)
    psc ex4_1_2_`v'_se r(se)
}
sureg (educ z) (lwklywge z)
nlcom [lwklywge]_b[z] / [educ]_b[z]
psc ex4_1_2_wald r(b)[1,1]
psc ex4_1_2_wald_se sqrt(r(V)[1,1])
ivregress 2sls lwklywge (educ = z)
pex ex4_1_2_iv
reg lwklywge educ
pex ex4_1_2_ols

* Table 4.6.2  Alternative IV estimates of the economic returns to schooling:
*              OLS, 2SLS and LIML (conventional standard errors), and the
*              F statistic for the excluded instruments in the first stage
local ctl1 "`yobd'"
local ctl2 "`yobd' agec agecsq"
local ctl3 "`yobd'"
local ctl4 "`yobd' agec agecsq"
local ctl5 "`yobd' `pobd'"
local ctl6 "`yobd' `pobd' agec agecsq"
local iv1 "qob2 qob3 qob4"
local iv2 "qob2 qob3"
local iv3 "qob2 qob3 qob4 `qxy'"
local iv4 "qob2 qob3 `qxy_noq4y39'"
local iv5 "qob2 qob3 qob4 `qxy' `qxp'"
local iv6 "qob2 qob3 `qxy_noq4y39' `qxp'"
forvalues c = 1/6 {
    reg educ `ctl`c'' `iv`c''
    testparm `iv`c''
    psc ex4_6_2_c`c'_F r(F)
    psc ex4_6_2_c`c'_ninst r(df)
    ivregress 2sls lwklywge `ctl`c'' (educ = `iv`c'')
    psc ex4_6_2_c`c'_2sls_b _b[educ]
    psc ex4_6_2_c`c'_2sls_se _se[educ]
    ivregress liml lwklywge `ctl`c'' (educ = `iv`c'')
    psc ex4_6_2_c`c'_liml_b _b[educ]
    psc ex4_6_2_c`c'_liml_se _se[educ]
    psc ex4_6_2_c`c'_kappa e(kappa)
    if inlist(`c', 1, 2, 5, 6) {
        reg lwklywge educ `ctl`c''
        psc ex4_6_2_c`c'_ols_b _b[educ]
        psc ex4_6_2_c`c'_ols_se _se[educ]
    }
}

* Table 4.4.1  Results from the JTPA experiment: OLS and IV estimates of
*              training impacts on the earnings of men (robust standard
*              errors with the small-sample correction)
infile id earnings assignmt training male hsorged black hispanic married ///
    wkless13 afdc age2225 age2629 age3035 age3644 age4554 class_tr ojt_jsa ///
    f2sms using "$mhe/jtpa.raw", clear
keep if male == 1
local x "hsorged black hispanic married wkless13 class_tr ojt_jsa age2225 age2629 age3035 age3644 age4554 f2sms"
reg earnings training, robust
pex ex4_4_1_ols
reg earnings training `x', robust
pex ex4_4_1_ols_x
reg earnings assignmt, robust
pex ex4_4_1_itt
reg earnings assignmt `x', robust
pex ex4_4_1_itt_x
reg training assignmt, robust
pex ex4_4_1_fs
reg training assignmt `x', robust
pex ex4_4_1_fs_x
ivregress 2sls earnings (training = assignmt), robust small
psc ex4_4_1_iv_b _b[training]
psc ex4_4_1_iv_se _se[training]
ivregress 2sls earnings `x' (training = assignmt), robust small
psc ex4_4_1_iv_x_b _b[training]
psc ex4_4_1_iv_x_se _se[training]

parity_close
