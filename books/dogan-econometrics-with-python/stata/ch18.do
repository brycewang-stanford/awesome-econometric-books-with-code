* Doğan and Taşpınar, Introduction to Econometrics with Python -- Chapter 18,
* Nonlinear Regression Functions (Stock and Watson, Chapter 8) (ch18.do).
* The book's cov_type="HC1" is vce(robust); its Model 5 uses HC3.
clear all
do dg_setup.do
parity_open ch18

capture program drop pfit
program define pfit
    args id
    pnum `id' r2 e(r2) r2a e(r2_a)
end

import excel using "$dg/caschool.xlsx", sheet("caschool") firstrow clear
gen double avginc2 = avginc^2
gen double avginc3 = avginc^3
gen double lavginc = ln(avginc)
gen double ltestscr = ln(testscr)

* Polynomials in district income
regress testscr str, vce(robust)
pex sec18_1_str
regress testscr avginc, vce(robust)
pex sec18_1_inc

regress testscr avginc, vce(robust)
pex sec18_2_linear
pfit sec18_2_linear_fit
regress testscr avginc avginc2, vce(robust)
pex sec18_2_quadratic
pfit sec18_2_quadratic_fit
regress testscr avginc avginc2 avginc3, vce(robust)
pex sec18_2_cubic
pfit sec18_2_cubic_fit
test avginc2 avginc3
pnum sec18_2_cubic_F F r(F) p r(p)

* Logarithms
regress testscr lavginc, vce(robust)
pex sec18_3_linlog
pfit sec18_3_linlog_fit
lincom 0.09531017980432493*lavginc
plc sec18_3_linlog_10_11
lincom 0.024692612590371414*lavginc
plc sec18_3_linlog_40_41
regress ltestscr avginc, vce(robust)
pex sec18_3_loglin
pfit sec18_3_loglin_fit
regress ltestscr lavginc, vce(robust)
pex sec18_3_loglog
pfit sec18_3_loglog_fit

* Interactions
gen double histr = str >= 20
gen double hiel = el_pct >= 10
gen double histr_hiel = histr*hiel
regress testscr histr hiel histr_hiel, vce(robust)
pex sec18_4_binbin
pfit sec18_4_binbin_fit

gen double str_hiel = str*hiel
regress testscr str hiel str_hiel, vce(robust)
pex sec18_4_conbin
pfit sec18_4_conbin_fit
lincom str + str_hiel
plc sec18_4_conbin_slope1
test hiel str_hiel
pnum sec18_4_conbin_F F r(F) p r(p)

gen double str_el = str*el_pct
regress testscr str el_pct str_el, vce(robust)
pex sec18_4_concon
pfit sec18_4_concon_fit
quietly summarize el_pct, detail
local m : display %21.0g r(p50)
lincom str + `m'*str_el
plc sec18_4_concon_median

* Nonlinear effects of the student-teacher ratio: Models 1-7
gen double strsq = str^2
gen double strcu = str^3
gen double hiel_strsq = hiel*strsq
gen double hiel_strcu = hiel*strcu
local m1 str el_pct meal_pct
local m2 str el_pct meal_pct lavginc
local m3 str hiel str_hiel
local m4 str hiel str_hiel meal_pct lavginc
local m5 str strsq strcu hiel meal_pct lavginc
local m6 str strsq strcu hiel str_hiel hiel_strsq hiel_strcu meal_pct lavginc
local m7 str strsq strcu el_pct meal_pct lavginc
forvalues k = 1/7 {
    local vce robust
    if `k' == 5 local vce hc3
    regress testscr `m`k'', vce(`vce')
    pex sec18_5_m`k'
    pfit sec18_5_m`k'_fit
    if `k' == 2 {
        lincom -2*str
        plc sec18_5_m2_effect
    }
    if `k' == 5 {
        test strsq strcu
        pnum sec18_5_m5_F F r(F) p r(p)
        lincom -2*str + (-76)*strsq + (-2168)*strcu
        plc sec18_5_m5_effect
    }
    if `k' == 6 {
        test str_hiel hiel_strsq hiel_strcu
        pnum sec18_5_m6_F F r(F) p r(p)
    }
}

parity_close
