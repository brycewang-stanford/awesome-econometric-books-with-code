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

* Exhibit 15.12 -- TAR(2;4,4), delay 3, conditional least squares
* trim(10) and trim(15) are refused ("not enough observations at the
* specified trim level"); the minimum lies well inside (30 of the 53
* observations are below it), so trim(20) finds the same threshold
threshold y, regionvars(L(1/4).y) threshvar(L3.y) trim(20)
pall ex15_12_tar
matrix T = e(thresholds)
psc ex15_12_threshold T[1,2]

parity_close
