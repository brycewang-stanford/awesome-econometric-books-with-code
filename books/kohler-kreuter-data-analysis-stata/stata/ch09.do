* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 9 -- Introduction to linear regression.
* Before this do-file: python ch09_linear_regression.py (writes the random
* draws of the anbeta.do simulation to $dd/csv/anbeta_draws.csv).
clear all
do kk_setup.do
parity_open ch09

* --- Anscombe's quartet (granscomb1.do, granscomb2.do)
use "$dd/anscombe", clear
forvalues i = 1/4 {
    regress y`i' x`i'
    pex sec9_1_anscombe`i'
    pnum sec9_1_anscombe`i'_fit r2 e(r2) rmse e(rmse)
}

* --- simple and multiple regression of rent
use "$dd/data1", clear
regress rent size
pex sec9_2_rent
pnum sec9_2_rent_fit r2 e(r2) rmse e(rmse) F e(F)
regress rent size hhinc
pex sec9_2_rent2
quietly regress rent size hhinc, beta
matrix B = e(beta)
pmat sec9_2_beta B

* diagnostics
quietly regress rent size hhinc
estat hettest
pnum sec9_3_hettest chi2 r(chi2) df r(df) p r(p)
estat hettest, rhs iid
pnum sec9_3_hettest_rhs chi2 r(chi2) df r(df) p r(p)
estat ovtest
pnum sec9_3_ovtest F r(F) df_r r(df_r) p r(p)
estat vif
pnum sec9_3_vif size r(vif_1) hhinc r(vif_2)
predict double cook if e(sample), cooksd
predict double lev if e(sample), leverage
predict double rstu if e(sample), rstudent
predict double dfb_size if e(sample), dfbeta(size)
foreach v in cook lev rstu dfb_size {
    quietly summarize `v'
    pnum sec9_3_influence `v'_mean r(mean) `v'_max r(max) `v'_min r(min)
}
quietly count if cook > 4/e(N) & !missing(cook)
pnum sec9_3_influence n_cook4 r(N)

* robust standard errors
regress rent size hhinc, vce(robust)
pex sec9_3_robust
regress rent size hhinc, vce(hc3)
pex sec9_3_hc3

* nonlinear relations
regress rent c.size##c.size
pex sec9_4_quad
generate double lnrent = ln(rent)
generate double lnsize = ln(size)
regress lnrent lnsize
pex sec9_4_loglog

* --- Sgt. Pepper and the Beatles: leverage and discrepancy (grbeatles.do)
clear
input str11 name flatsize1965 income1965
"Ringo"       50 2000
"George"      60 2300
"John"        70 2800
"Paul"        80 3000
"Sgt. Pepper" 80 2525
end
generate income1967 = income1965
replace income1967 = 3400 in 5
quietly reg flatsize1965 income1967 in 1/4
predict flatsize1967
generate income1971 = income1967
generate flatsize1971 = flatsize1967
replace flatsize1971 = 68 in 5
foreach i in 1965 1967 1971 {
    reg flatsize`i' income`i'
    pex sec9_5_pepper`i'
    predict double cook`i', cooksd
    predict double lev`i', leverage
    forvalues j = 1/5 {
        pnum sec9_5_pepper`i'_infl cook`j' cook`i'[`j'] lev`j' lev`i'[`j']
    }
    reg flatsize`i' income`i' in 1/4
    pex sec9_5_beatles`i'
}

* --- interactions and margins (an2kkh.do), nested models (anincome.do)
use "$dd/data1", clear
mvdecode income, mv(0=.c)
generate men = sex == 1
generate age = 2020 - ybirth
quietly summarize age if !mi(income, emp)
generate c_age = age - r(mean) if !mi(income, emp)
regress income i.emp c.men##c.c_age
pex sec9_6_inter
margins, at(c_age = (-25 0 25) men = (0 1))
pmg sec9_6_margins

use "$dd/data1", clear
generate men = sex == 1
replace emp = . if emp == 5
levelsof emp, local(K)
foreach k of local K {
    generate emp`k' = emp == `k' if !missing(emp)
}
generate age = 2020 - ybirth
mark touse
markout touse men emp yedu age
summarize age if touse, meanonly
replace age = age - r(mean)
summarize yedu if touse, meanonly
replace yedu = yedu - r(mean)
generate menage = men*age
reg income men age if touse
pex sec9_6_nest1
reg income men age emp2 emp4 yedu if touse
pex sec9_6_nest2
reg income men age emp2 emp4 yedu menage if touse
pex sec9_6_nest3
pnum sec9_6_nest3_fit r2 e(r2) r2_a e(r2_a)

* --- WHO data (grscatter.do)
use "$dd/who", clear
gen childmort = (childmort_f + childmort_m)/2
gen literacy = (literacy_f + literacy_m)/2
gen mortality = (mortality_f + mortality_m)/2
local i 1
foreach pair in "lifeexp_f lifeexp_m" "childmort literacy" "mortality hexp" {
    egen valid`i' = rownonmiss(`pair')
    bys valid`i' cntry (year): gen select`i' = _n==_N & valid`i'==2
    local i = `i' + 1
}
keep if year >= 2015
regress lifeexp_f lifeexp_m if select1
pex sec9_7_who1
regress childmort literacy if select2
pex sec9_7_who2
regress mortality hexp if select3
pex sec9_7_who3

* --- median regression
use "$dd/data1", clear
qreg rent size hhinc
pex sec9_8_qreg

* --- panel data: the Beatles' life satisfaction (crbeatles.do)
use "$dd/beatles", clear
regress lsat age
pex sec9_9_pooled
xtset persnr time
xtreg lsat age, fe
pex sec9_9_fe
regress lsat age i.persnr
pex sec9_9_lsdv

* --- panel data: GSOEP 1984-2020 (data2w.dta)
use pid lsat* hhinc* using "$dd/data2w", clear
reshape long lsat hhinc, i(pid) j(wave)
generate double hhinc1000 = hhinc/1000
xtset pid wave
xtreg lsat hhinc1000, fe
pex sec9_9_soep_fe
xtreg lsat hhinc1000, re
pex sec9_9_soep_re

* --- the first step of a regression tree (ml_step1.do): R2 of every binary split
use sex ybirth yedu emp income using "$dd/data1", clear
drop if mi(sex, ybirth, yedu, emp, income)
quietly summarize income
generate double tss = (income - r(mean))^2
summarize tss, meanonly
local tss = r(sum)
generate double rss = .
local i 0
foreach var of varlist sex ybirth yedu emp {
    quietly levelsof `var', local(K)
    foreach k of local K {
        * float(): yedu is stored as float, and 8.8 != float(8.8) (see the notes)
        summarize income if `var' == float(`k'), meanonly
        quietly replace rss = (income - r(mean))^2 if `var' == float(`k')
        summarize income if `var' != float(`k'), meanonly
        quietly replace rss = (income - r(mean))^2 if `var' != float(`k')
        summarize rss, meanonly
        local ++i
        local r2 = (`tss' - r(sum))/`tss'
        pnum sec9_10_splits r2_`i' `r2'
    }
}

* --- standardized coefficients and skewness (anbeta.do), on the draws of the Python script
import delimited using "$dd/csv/anbeta_draws.csv", clear asdouble
summarize x1
local sx1 = r(sd)
generate X2 = .
generate Y = .
forvalues i = 5(10)995 {
    quietly replace X2 = _n <= `i'
    quietly summarize X2, detail
    local sx2 = r(sd)
    local skew = r(skewness)
    quietly replace Y = 2*x1 + 2*X2 + error
    quietly summarize Y
    local sy = r(sd)
    quietly regress Y x1 X2
    pnum sec9_11_beta1 i`i' _b[x1]*`sx1'/`sy'
    pnum sec9_11_beta2 i`i' _b[X2]*`sx2'/`sy'
    pnum sec9_11_skew i`i' `skew'
}

parity_close
