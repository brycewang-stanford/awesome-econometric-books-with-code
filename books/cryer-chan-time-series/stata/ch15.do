* Cryer and Chan (2nd ed.), Chapter 15 -- Threshold models (ch15.do).
clear all
do tsa_setup.do
parity_open ch15

capture program drop keenan
program define keenan, rclass
    * TSA's Keenan.test with order m: no intercepts
    args v m
    tempvar f2 r1 r2
    quietly regress `v' L(1/`m').`v', noconstant
    local n = e(N) + `m'
    quietly predict double `f2', xb
    quietly replace `f2' = `f2'^2
    quietly predict double `r1', residuals
    quietly regress `f2' L(1/`m').`v', noconstant
    quietly predict double `r2', residuals
    quietly regress `r1' `r2', noconstant
    local s = e(F) * (`n' - 2*`m' - 2) / (`n' - `m' - 1)
    return scalar stat = `s'
    return scalar p = Ftail(1, `n' - 2*`m' - 2, `s')
end

* Section 15.2 -- Keenan's test
tsaload spots
generate double y = sqrt(spots)
keenan y 5
pnum sec15_2_keenan_spots stat r(stat) p r(p)

tsaload veilleux
keep if time >= 7 - 1e-9
replace t = _n
tsset t
generate double y = ln(didinium)
keenan y 4
pnum sec15_2_keenan_predator stat r(stat) p r(p)

* Section 15.2 -- Tsay's test: the quadratic terms y_{t-i} y_{t-j}, i <= j,
* added to the AR(m) regression with an intercept; F test of the k terms
capture program drop tsaytest
program define tsaytest, rclass
    args v m
    local prods
    forvalues i = 1/`m' {
        forvalues j = `i'/`m' {
            quietly generate double _q`i'_`j' = L`i'.`v' * L`j'.`v'
            local prods `prods' _q`i'_`j'
        }
    }
    quietly regress `v' L(1/`m').`v' `prods'
    quietly test `prods'
    return scalar stat = r(F)
    return scalar p = r(p)
    drop `prods'
end

tsaload spots
generate double y = sqrt(spots)
tsaytest y 5
pnum sec15_2_tsay_spots stat r(stat) p r(p)

tsaload veilleux
keep if time >= 7 - 1e-9
replace t = _n
tsset t
generate double y = ln(didinium)
tsaytest y 4
pnum sec15_2_tsay_predator stat r(stat) p r(p)

* Exhibit 15.12 -- TAR(2;4,4), delay 3, conditional least squares
* trim(10) and trim(15) are refused ("not enough observations at the
* specified trim level"); the minimum lies well inside (30 of the 53
* observations are below it), so trim(20) finds the same threshold
threshold y, regionvars(L(1/4).y) threshvar(L3.y) trim(20)
pall ex15_12_tar
matrix T = e(thresholds)
psc ex15_12_threshold T[1,2]

* Exhibit 15.12 -- TAR(2;1,4) by conditional least squares: AR(1) at or
* below the threshold, AR(4) above. threshold has no regressors that enter
* one regime only, so the threshold is searched with regress over the sample
* values of Y_{t-3} between its 10% and 90% quantiles (the minimum of the
* residual sum of squares lies well inside)
generate double q = L3.y
generate double y1 = L.y
forvalues j = 1/4 {
    generate double a_L`j' = 0
}
generate byte r1_cons = 0
generate byte r2_cons = 0
generate double r1_L1 = 0
quietly summarize q if !missing(L4.y), detail
local lo = r(p10)
local hi = r(p90)
quietly levelsof q if !missing(L4.y) & q >= `lo' & q <= `hi', local(cands)
local best .
foreach c of local cands {
    quietly replace r1_cons = q <= `c'
    quietly replace r2_cons = q > `c'
    quietly replace r1_L1 = r1_cons * y1
    forvalues j = 1/4 {
        quietly replace a_L`j' = r2_cons * L`j'.y
    }
    quietly regress y r1_cons r1_L1 r2_cons a_L1-a_L4 if !missing(L4.y), noconstant
    if `best' == . | e(rss) < `best' {
        local best = e(rss)
        local thr `c'
    }
}
quietly replace r1_cons = q <= `thr'
quietly replace r2_cons = q > `thr'
quietly replace r1_L1 = r1_cons * y1
forvalues j = 1/4 {
    quietly replace a_L`j' = r2_cons * L`j'.y
}
rename (a_L1 a_L2 a_L3 a_L4) (r2_L1 r2_L2 r2_L3 r2_L4)
regress y r1_cons r1_L1 r2_cons r2_L1-r2_L4 if !missing(L4.y), noconstant
pex ex15_12_tar14
psc ex15_12_tar14_threshold `thr'

parity_close
