* Principles of Econometrics (5th ed.), Chapter 7: using indicator variables
* -- Stata reference run of chap07.do (Adkins and Hill). Factor-variable
* products are listed after the main effects, as patsy orders them.
clear all
do poe_setup.do
parity_open ch07

* Example 7.1  University Town house prices
use "$poe/utown", clear
psum ex7_1_data price sqft age utown pool fplace
reg price i.utown sqft age i.pool i.fplace i.utown#c.sqft
pex ex7_1
test 1.utown 1.utown#c.sqft
psc ex7_1_f r(F)
lincom _cons + 1.utown
plc ex7_1_cons_utown
lincom c.sqft + 1.utown#c.sqft
plc ex7_1_sqft_utown
margins, dydx(utown sqft age pool fplace)
pmg ex7_1_ame

* Example 7.2  Race and sex in the wage equation
use "$poe/cps5_small", clear
reg wage educ i.black i.female i.black#i.female
pex ex7_2
lincom 1.black + 1.female + 1.black#1.female
plc ex7_2_bf
test 1.female 1.black 1.black#1.female
psc ex7_2_f r(F)
margins, dydx(educ black female)
pmg ex7_2_ame

* Example 7.3  Regional indicators
reg wage educ i.black i.female i.south i.midwest i.west i.black#i.female
pex ex7_3
test 1.south 1.midwest 1.west
psc ex7_3_f r(F)

* Example 7.4  Does the wage equation differ in the South? (Chow test)
reg wage i.south c.educ i.black i.female i.black#i.female i.south#c.educ ///
    i.south#i.black i.south#i.female i.south#i.black#i.female
pex ex7_4
test 1.south 1.south#c.educ 1.south#1.black 1.south#1.female 1.south#1.black#1.female
psc ex7_4_f r(F)
lincom 1.black + 1.south#1.black
plc ex7_4_black_south
lincom 1.female + 1.south#1.female
plc ex7_4_female_south
reg wage educ i.black i.female i.black#i.female if south == 0
pex ex7_4_nonsouth
reg wage educ i.black i.female i.black#i.female if south == 1
pex ex7_4_south

* Examples 7.5-7.6  Indicator variables in log-linear models
gen lwage = ln(wage)
reg lwage educ i.female
pex ex7_5
nlcom 100*(exp(_b[1.female]) - 1)
pnl ex7_6_female
reg lwage c.educ##c.exper
pex ex7_6
lincom 100*(exper + c.educ#c.exper*16)
plc ex7_6_exper16
nlcom 100*(exp(_b[exper]+_b[c.educ#c.exper]*16) - 1)
pnl ex7_6_exper16_exact

* Example 7.7  A linear probability model of choosing Coke
use "$poe/coke", clear
reg coke pratio disp_coke disp_pepsi
pex ex7_7
predict phat
psum ex7_7_phat phat
count if phat < 0
psc ex7_7_negative r(N)

* Examples 7.8-7.10  Project STAR (no teacher aides)
use "$poe/star", clear
drop if aide == 1
global x1list small
global x2list $x1list tchexper
global x3list $x2list boy freelunch white_asian
global x4list $x3list tchwhite tchmasters schurban schrural
foreach g in regular small {
    preserve
    keep if `g' == 1
    psum ex7_8_`g' totalscore $x4list
    restore
}
forvalues k = 1/4 {
    reg totalscore ${x`k'list}
    pex ex7_9_m`k'
}
forvalues k = 1/4 {
    reg totalscore i.schid ${x`k'list}
    pex ex7_10_fe`k'
}

* Example 7.11  Checking random assignment
reg small boy white_asian tchexper freelunch
pex ex7_11
reg small i.schid boy white_asian tchexper freelunch
pex ex7_11_fe
reg small boy white_asian tchexper freelunch, vce(robust)
pex ex7_11_robust
probit small boy white_asian tchexper freelunch
pex ex7_11_probit

* Examples 7.12-7.13  Difference-in-differences: the New Jersey minimum wage
use "$poe/njmin3", clear
reg fte nj d d_nj
pex ex7_12
lincom _cons + nj
plc ex7_12_nj_before
lincom _cons + d
plc ex7_12_pa_after
lincom _cons + nj + d + d_nj
plc ex7_12_nj_after
reg fte nj d d_nj kfc roys wendys co_owned
pex ex7_12_b
reg fte nj d d_nj kfc roys wendys co_owned southj centralj pa1
pex ex7_12_c
reg fte nj d d_nj if !missing(demp)
pex ex7_13
parity_close
