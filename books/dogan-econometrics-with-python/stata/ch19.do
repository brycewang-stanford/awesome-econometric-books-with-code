* Doğan and Taşpınar, Introduction to Econometrics with Python -- Chapter 19,
* Assessing Studies Based on Multiple Regression (Stock and Watson, Chapter 9)
* (ch19.do). The simulated data are drawn by ch19_assessing_studies.py
* (the book's seed) into $dg/sim/.
clear all
do dg_setup.do
parity_open ch19

* Misspecification of the functional form
import delimited using "$dg/sim/ch19_functional_form.csv", asdouble clear
gen double x2 = x^2
regress y x
pex sec19_1_linear
regress y x x2
pex sec19_1_quadratic

* Errors-in-variables
import delimited using "$dg/sim/ch19_measurement_error.csv", asdouble clear
regress y x_tilde
pex sec19_2_error
pnum sec19_2_corrected b _b[x_tilde]*(100/12+4)/(100/12)
regress y x
pex sec19_2_true

* Descriptive statistics, California
import excel using "$dg/caschool.xlsx", firstrow clear
psum sec19_3_summ_ca testscr str el_pct meal_pct avginc

* Massachusetts
import excel using "$dg/mcas.xlsx", firstrow clear
psum sec19_3_summ_ma totsc4 tchratio pctel lnch_pct percap

gen double percap2 = percap^2
gen double percap3 = percap^3
gen double lpercap = ln(percap)
regress totsc4 percap
pex sec19_4_linear
regress totsc4 percap percap2 percap3
pex sec19_4_cubic
regress totsc4 lpercap
pex sec19_4_linlog

quietly summarize pctel, detail
gen double hiel = pctel > r(p50)
gen double tch2 = tchratio^2
gen double tch3 = tchratio^3
gen double hiel_tch = hiel*tchratio
local inc3 percap percap2 percap3
local m1 tchratio
local m2 tchratio pctel lnch_pct lpercap
local m3 tchratio pctel lnch_pct `inc3'
local m4 tchratio tch2 tch3 pctel lnch_pct `inc3'
local m5 tchratio hiel hiel_tch lnch_pct `inc3'
local m6 tchratio lnch_pct `inc3'
forvalues k = 1/6 {
    regress totsc4 `m`k'', vce(robust)
    pex sec19_5_m`k'
    pnum sec19_5_m`k'_fit r2 e(r2) r2a e(r2_a)
    if `k' == 3 {
        test percap2 percap3
        pnum sec19_5_m3_F F r(F) p r(p)
    }
    if `k' == 4 {
        test tch2 tch3
        pnum sec19_5_m4_F F r(F) p r(p)
    }
    if `k' == 5 {
        test hiel hiel_tch
        pnum sec19_5_m5_F F r(F) p r(p)
    }
}

parity_close
