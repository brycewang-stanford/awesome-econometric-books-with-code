* Stock and Watson 4e, Chapter 9 -- Massachusetts and California test scores
* (ch9.do). gen creates float variables, as in the authors' program.
clear all
do sw_setup.do
parity_open ch09

use "$sw/mcas.dta", clear
gen str = tchratio
gen testscr = totsc4
gen el_pct = pctel
gen avginc = percap
gen meal_pct = lnch_pct
psum sec9_1_summ testscr str el_pct meal_pct avginc
gen avginc2 = avginc*avginc
gen avginc3 = avginc2*avginc
gen loginc = ln(avginc)
gen hiel = (el_pct > 0)
gen strxhiel = str*hiel
gen sttr2 = str*str
gen sttr3 = sttr2*str
local c1 str
local c2 str el_pct meal_pct loginc
local c3 str el_pct meal_pct avginc avginc2 avginc3
local c4 str sttr2 sttr3 el_pct meal_pct avginc avginc2 avginc3
local c5 str hiel strxhiel meal_pct avginc avginc2 avginc3
local c6 str meal_pct avginc avginc2 avginc3
forvalues k = 1/6 {
    regress testscr `c`k'', r
    pex sec9_2_col`k'
    pnum sec9_2_col`k'_fit r2a e(r2_a) ser e(rmse)
}
regress testscr `c3', r
test avginc2 avginc3
pnum sec9_2_col3_t F r(F) p r(p)
regress testscr `c4', r
test str sttr2 sttr3
pnum sec9_2_col4_t1 F r(F) p r(p)
test sttr2 sttr3
pnum sec9_2_col4_t2 F r(F) p r(p)
test avginc2 avginc3
pnum sec9_2_col4_t3 F r(F) p r(p)
regress testscr `c5', r
test str strxhiel
pnum sec9_2_col5_t1 F r(F) p r(p)
test avginc2 avginc3
pnum sec9_2_col5_t2 F r(F) p r(p)
test hiel strxhiel
pnum sec9_2_col5_t3 F r(F) p r(p)
regress testscr `c6', r
test avginc2 avginc3
pnum sec9_2_col6_t F r(F) p r(p)

use "$sw/caschool.dta", clear
psum sec9_3_summ testscr str el_pct meal_pct avginc
gen loginc = ln(avginc)
gen sttr2 = str*str
gen sttr3 = sttr2*str
regress testscr str el_pct meal_pct loginc, r
pex sec9_4_col2
regress testscr str sttr2 sttr3 el_pct meal_pct loginc, r
pex sec9_4_col7
local k = 0
foreach pair in "20 18" "22 20" {
    local ++k
    tokenize `pair'
    scalar d1 = `2' - `1'
    scalar d2 = `2'^2 - `1'^2
    scalar d3 = `2'^3 - `1'^3
    lincom d1*str + d2*sttr2 + d3*sttr3
    plc sec9_5_diff`k'
    test d1*str + d2*sttr2 + d3*sttr3 = 0
    pnum sec9_5_diff`k'_t F r(F) p r(p)
}

parity_close
