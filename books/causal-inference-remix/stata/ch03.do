* Cunningham, Causal Inference: The Remix (2026), Chapter 3 -- Stata reference run.
* The book's code (perfect_doctor.do, bad_doctor.do, giffen.do, ri.do, the KS
* test and thornton_ri.do) plus the export lines. The doctor simulations read
* the NumPy draws that rmx_data.py writes to $remix/csv.
* Packages: percom (ssc install percom) for -combin-.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
parity_open ch03

* 3.3 The perfect doctor and the bad doctor
foreach doc in perfect bad {
    import delimited using "$remix/csv/doctor.csv", clear asdouble
    gen delta = y1 - y0
    gen vents = 0
    if "`doc'" == "perfect" replace vents = 1 if delta > 0
    else replace vents = 1 in 1/50000
    egen ate0 = mean(delta)
    egen att0 = mean(delta) if vents == 1
    egen atu0 = mean(delta) if vents == 0
    egen ate = max(ate0)
    egen att = max(att0)
    egen atu = max(atu0)
    gen y = vents*y1 + (1-vents)*y0
    egen ey0_y1 = mean(y0) if vents == 1
    egen ey0_y0 = mean(y0) if vents == 0
    egen ey01 = max(ey0_y1)
    egen ey00 = max(ey0_y0)
    gen selection_bias = ey01 - ey00
    egen pi = mean(vents)
    gen sdo = ate + selection_bias + (1-pi)*(att-atu)
    pnum sec3_3_`doc'_params ate ate[1] att att[1] atu atu[1] selection_bias selection_bias[1] pi pi[1] sdo sdo[1]
    reg y vents, robust
    pex sec3_3_`doc'_reg
}

* 3.6 Jensen and Miller (2008), Table 3, Hunan, rice (giffen.do)
use "$remix/Giffen.dta", clear
local x pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people
areg pct_ch_hh_rice `x' if province=="Hunan" & person_id==min_p, absorb(county_time) cluster(hhid)
pex sec3_6_giffen_c1
areg pct_ch_hh_rice `x' if province=="Hunan" & person_id==min_p & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)
pex sec3_6_giffen_c2
areg pct_ch_hh_rice `x' if province=="Hunan" & person_id==min_p & hh_staple_calorie_share_1>.8, absorb(county_time) cluster(hhid)
pex sec3_6_giffen_c3
areg pct_ch_hh_rice `x' if province=="Hunan" & person_id==min_p & hh_staple_calorie_share_1>=.6 & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)
pex sec3_6_giffen_c4

* 3.7 Exact randomization inference (ri.do)
use "$remix/ri.dta", clear
tempfile ri
gen id = _n
save "`ri'", replace
combin id, k(4)
gen permutation = _n
forvalue i = 1/4 {
    ren id_`i' treated`i'
}
destring treated*, replace
cross using `ri'
sort permutation name
replace d = 1 if id == treated1 | id == treated2 | id == treated3 | id == treated4
replace d = 0 if ~(id == treated1 | id == treated2 | id == treated3 | id == treated4)
egen te1 = mean(y) if d == 1, by(permutation)
egen te0 = mean(y) if d == 0, by(permutation)
collapse (mean) te1 te0, by(permutation)
gen ate = te1 - te0
keep ate permutation
* the observed assignment is permutation 1; unambiguous exact p-values: the
* share of assignments with a statistic at least as large (in absolute value)
quietly count if ate >= ate[1] - 1e-12
local p1 = r(N)/_N
quietly count if abs(ate) >= abs(ate[1]) - 1e-12
local p2 = r(N)/_N
pnum sec3_7_ri ate ate[1] p_one `p1' p_two `p2' n_assign _N
* the book's rank-based p-value (depends on how gsort orders the ties)
sort ate
gen rank = _n
su rank if permutation == 1
gen pvalue = (`r(mean)'/70)
list pvalue if permutation == 1

* Kolmogorov-Smirnov test
clear
input d y
0 0.22
0 -0.87
0 -2.39
0 -1.79
0 0.37
0 -1.54
0 1.28
0 -0.31
0 -0.74
0 1.72
0 0.38
0 -0.17
0 -0.62
0 -1.10
0 0.30
0 0.15
0 2.30
0 0.19
0 -0.50
0 -0.09
1 -5.13
1 -2.19
1 -2.43
1 -3.83
1 0.50
1 -3.25
1 4.32
1 1.63
1 5.18
1 -0.43
1 7.11
1 4.87
1 -3.10
1 -5.81
1 3.76
1 6.31
1 2.58
1 0.07
1 5.76
1 3.50
end
ksmirnov y, by(d) exact
return list
pnum sec3_7_ks D r(D) p r(p)
pnum sec3_7_ks_exact p r(p_exact)

* Thornton (2008): the SDO and 999 random re-assignments (thornton_ri.do)
use "$remix/thornton_hiv.dta", clear
drop if missing(got) | missing(any)
tempfile hiv
save "`hiv'", replace
egen te1 = mean(got) if any == 1
egen te0 = mean(got) if any == 0
collapse (mean) te1 te0
gen ate = te1 - te0
psc sec3_7_thornton_sdo ate[1]
keep ate
gen iteration = 1
tempfile permute1
save "`permute1'", replace
forvalues i = 2/1000 {
    quietly {
        use "`hiv'", clear
        drop any
        set seed `i'
        gen random_`i' = runiform()
        sort random_`i'
        gen one = _n
        drop random*
        sort one
        gen any = 0
        replace any = 1 in 1/2222
        egen te1 = mean(got) if any == 1
        egen te0 = mean(got) if any == 0
        collapse (mean) te1 te0
        gen ate = te1 - te0
        keep ate
        gen iteration = `i'
        tempfile permute`i'
        save "`permute`i''", replace
    }
}
use "`permute1'", clear
forvalues i = 2/1000 {
    quietly append using "`permute`i''"
}
gsort -ate
gen rank = _n
su rank if iteration == 1
psc sec3_7_thornton_p `r(mean)'/1000

parity_close
