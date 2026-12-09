* Gerber and Green, Field Experiments, Chapter 7 (ch07.do).
* Needs leebounds (SSC). Run ../ch07_attrition.py first: it writes the
* simulated data set of Table 7.6.
clear all
do gg_setup.do
parity_open ch07

* Box 7.1
use "$data/Angrist_et_al_AER_2006.dta", clear
keep if age >= 9 & age <= 25 & checkid == 1
replace read = 0 if missing(read)
gen observed = 1 - (read == 0)
gen v_sex = vouch0 * sex_name
gen v_phone = vouch0 * phone
gen v_age = vouch0 * age
logit observed vouch0 sex_name phone age v_sex v_phone v_age
pex ex7_1_logit
predict double p, pr
forvalues g = 0/1 {
    quietly summarize p if vouch0 == `g'
    local min`g' = r(min)
    local mean`g' = r(mean)
    local max`g' = r(max)
}
pnum ex7_1_pscore min0 `min0' mean0 `mean0' max0 `max0' min1 `min1' mean1 `mean1' max1 `max1'
gen double wt = 1 / p
regress read vouch0 if observed == 1
pex ex7_5_naive
regress read vouch0 [aw=wt] if observed == 1
pex ex7_5_ipw
* Table 7.5
gen missing = 1 - observed
regress missing age sex_name phone if vouch0 == 0
pex ex7_5_miss_c
regress missing age sex_name phone if vouch0 == 1
pex ex7_5_miss_t

* Table 7.6: one simulated data set (setting 9)
import delimited using "$sim/ch07_attrition_one.csv", clear asdouble
foreach g in 1 0 {
    local s = cond(`g' == 1, "Tr", "Co")
    quietly count if tr == `g'
    local n = r(N)
    quietly count if tr == `g' & m1 == 0
    local w1 = r(N) / `n'
    quietly count if tr == `g' & m1 == 1 & m2 == 0
    local w2 = r(N) / `n'
    quietly count if tr == `g' & m1 == 1 & m2 == 1
    local w3 = r(N) / `n'
    quietly summarize y if tr == `g' & m1 == 0
    local m1 = r(mean)
    quietly summarize y if tr == `g' & follow == 1 & m2 == 0
    local m2 = cond(r(N) > 0, r(mean), 0)
    local lo_`s' = `w1' * `m1' + `w2' * `m2'
    local hi_`s' = `w1' * `m1' + `w2' * `m2' + `w3'
    local ln_`s' = (`w1' * `m1' + `w2' * `m2') / (`w1' + `w2')
    local nlo_`s' = `m1' * `w1'
    local nhi_`s' = `m1' * `w1' + `w2' + `w3'
}
pnum ex7_6_one lo_Tr `lo_Tr' hi_Tr `hi_Tr' lessnaive_Tr `ln_Tr' naive_lo_Tr `nlo_Tr' naive_hi_Tr `nhi_Tr' lo_Co `lo_Co' hi_Co `hi_Co' lessnaive_Co `ln_Co' naive_lo_Co `nlo_Co' naive_hi_Co `nhi_Co' ate_lo `lo_Tr'-`hi_Co' ate_hi `hi_Tr'-`lo_Co' ate_lessnaive `ln_Tr'-`ln_Co'
* extreme-value (Manski) bounds on the first-round data: sp.attrition_bounds(method="manski")
pnum ex7_6_manski lower `nlo_Tr'-`nhi_Co' upper `nhi_Tr'-`nlo_Co'
gen double y1st = cond(m1 == 0, cond(tr == 1, y1, y0), .)
leebounds y1st tr
matrix b = e(b)
matrix V = e(V)
pbse ex7_6_lee lower b[1,1] sqrt(V[1,1])
pbse ex7_6_lee upper b[1,2] sqrt(V[2,2])

parity_close
