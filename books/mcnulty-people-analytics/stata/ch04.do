* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 4 (ch04.do).
clear all
do hrpa_setup.do
parity_open ch04

import delimited using "$csv/Galton.csv", clear asdouble case(preserve)
gen double midHeight = (Father + Mother)/2
regress Height midHeight
pex ex4_1

import delimited using "$csv/ugtests.csv", clear asdouble case(preserve)
regress Final Yr3 in 1/10
pex ex4_2

regress Final Yr3 Yr2 Yr1
pex ex4_3
pnum ex4_3_fit r2 e(r2) r2_adj e(r2_a) F e(F)

regress Final Yr3 Yr2
pex ex4_4
pnum ex4_4_fit r2 e(r2) r2_adj e(r2_a) F e(F)
estat vif
pnum ex4_6 vif_Yr3 r(vif_1) vif_Yr2 r(vif_2)

* predictions for three new students
local N = _N
set obs `=`N'+3'
replace Yr2 = 67 in `=`N'+1'
replace Yr3 = 144 in `=`N'+1'
replace Yr2 = 23 in `=`N'+2'
replace Yr3 = 100 in `=`N'+2'
replace Yr2 = 88 in `=`N'+3'
replace Yr3 = 166 in `=`N'+3'
predict double xb, xb
predict double sp, stdp
predict double sf, stdf
local t = invttail(e(df_r), 0.025)
local list
forvalues i = 1/3 {
    local j = `N' + `i'
    local list `list' fit`i' xb[`j'] clo`i' xb[`j']-`t'*sp[`j'] chi`i' xb[`j']+`t'*sp[`j'] plo`i' xb[`j']-`t'*sf[`j'] phi`i' xb[`j']+`t'*sf[`j'] 
}
pnum ex4_5 `list'
drop in `=`N'+1'/l
drop xb sp sf

regress Final Yr2 Yr3 c.Yr2#c.Yr3
pex ex4_7
pnum ex4_7_pred fit1 _b[_cons]+_b[Yr2]*150+_b[Yr3]*75+_b[c.Yr2#c.Yr3]*150*75 fit2 _b[_cons]+_b[Yr2]*75+_b[Yr3]*150+_b[c.Yr2#c.Yr3]*75*150

regress Final Yr3 Yr2 Yr1 c.Yr1#c.Yr1
pex ex4_8
psc ex4_8_r2 e(r2)

parity_close
