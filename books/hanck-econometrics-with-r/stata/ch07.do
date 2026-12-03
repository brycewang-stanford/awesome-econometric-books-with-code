* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 7 -- tests and confidence intervals in multiple regression
* (ch07.do). The parking-lot noise is the draw ch07_hypothesis_tests_mr.py
* writes to $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch07

import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2

* 7.1
regress score STR english, vce(robust)
pex sec7_1_hc1
local t = _b[STR]/_se[STR]
pnum sec7_1_p t `t' p 2*ttail(e(df_r),abs(`t'))
matrix R = e(V)
regress score STR english
matrix T95 = r(table)
regress score STR english, level(90)
matrix T90 = r(table)
local args
foreach lab in 95 90 {
    foreach j in 3 1 2 {
        local args `args' c`lab'_lo_`j' T`lab'[5,`j'] c`lab'_hi_`j' T`lab'[6,`j']
    }
}
foreach lev in 95 90 {
    local q = cond(`lev' == 95, 0.975, 0.95)
    foreach j in 3 1 2 {
        local args `args' r`lev'_lo_`j' T95[1,`j']-invnormal(`q')*sqrt(R[`j',`j']) r`lev'_hi_`j' T95[1,`j']+invnormal(`q')*sqrt(R[`j',`j'])
    }
}
pnum sec7_1_ci `args'

* 7.2
replace expenditure = expenditure/1000
regress score STR english expenditure, vce(robust)
pex sec7_2_hc1
test STR expenditure
scalar Fh = r(F)
scalar ph = r(p)
quietly correlate STR expenditure
psc sec7_2_cor r(rho)

* 7.3
regress score STR english expenditure
pex sec7_3_model
psc sec7_3_fstat e(F)
test STR expenditure
psc sec7_3_F r(F)
psc sec7_3_F_p r(p)
psc sec7_3_F_hc1 Fh
psc sec7_3_F_hc1_p ph
test STR english expenditure
psc sec7_3_F_all r(F)

* 7.5
regress score STR english lunch, vce(robust)
pex sec7_5_lunch
preserve
import delimited "$hk/sim/ch07_pls.csv", varnames(1) asdouble case(preserve) clear
tempfile pls
save `pls'
restore
merge 1:1 _n using `pls', nogenerate
regress score PLS
pex sec7_5_pls
quietly correlate calworks lunch
psc sec7_5_cor r(rho)

* 7.6
quietly correlate score english
scalar c1 = r(rho)
quietly correlate score lunch
scalar c2 = r(rho)
quietly correlate score calworks
pnum sec7_6_cor english c1 lunch c2 calworks r(rho)
local j 0
foreach rhs in "STR" "STR english" "STR english lunch" "STR english calworks" "STR english lunch calworks" {
    local ++j
    regress score `rhs', vce(robust)
    pex sec7_6_spec`j'
}

parity_close
