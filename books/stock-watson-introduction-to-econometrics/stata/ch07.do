* Stock and Watson 4e, Chapter 7 -- equations 7.5, 7.6, 7.15, correlations and
* Table 7.1 (ch7_caschools.do).
clear all
do sw_setup.do
parity_open ch07

use "$sw/caschool.dta", clear
regress testscr str el_pct, r
pex sec7_1_ols
replace expn_stu = expn_stu/1000
regress testscr str expn_stu el_pct, r
pex sec7_2_ols
matrix V = e(V)
pnum sec7_2_vce v_str V[1,1] c_str_expn V[2,1] v_expn V[2,2] c_str_el V[3,1] v_el V[3,3]
test str expn_stu
pnum sec7_2_ftest F r(F) p r(p)
regress testscr el_pct, r
pex sec7_3_ols
correlate testscr str expn_stu el_pct meal_pct calw_pct
matrix C = r(C)
local vars testscr str expn_stu el_pct meal_pct calw_pct
forvalues i = 2/6 {
    forvalues j = 1/`=`i'-1' {
        local a : word `i' of `vars'
        local b : word `j' of `vars'
        pnum sec7_4_corr_`a'_`b' corr C[`i',`j']
    }
}
local c1 str
local c2 str el_pct
local c3 str el_pct meal_pct
local c4 str el_pct calw_pct
local c5 str el_pct meal_pct calw_pct
forvalues k = 1/5 {
    regress testscr `c`k'', r
    pex sec7_5_col`k'
    pnum sec7_5_col`k'_fit r2a e(r2_a) ser e(rmse)
}

parity_close
