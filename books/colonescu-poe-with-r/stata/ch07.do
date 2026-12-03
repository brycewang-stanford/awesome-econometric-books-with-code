* Colonescu, Principles of Econometrics with R, Chapter 7 (ch07.do).
clear all
do rp_setup.do
parity_open ch07

use "$rp/utown.dta", clear
regress price utown sqft c.utown#c.sqft age pool fplace
pex sec7_1
lincom 1000*sqft
local e1 = r(estimate)
local s1 = r(se)
lincom 1000*sqft + 1000*c.utown#c.sqft
file write pfile "sec7_1_bsqft,est1," %21.0g (`e1') "," %21.0g (`s1') _n
file write pfile "sec7_1_bsqft,est2," %21.0g (r(estimate)) "," %21.0g (r(se)) _n

use "$rp/cps4_small.dta", clear
regress wage educ black female c.black#c.female
pex sec7_2
lincom black + female + c.black#c.female
plc sec7_2_blfm
test black female c.black#c.female
psc sec7_2_joint r(F)
regress wage educ black female c.black#c.female if south == 0
pex sec7_3_nosouth
regress wage educ black female c.black#c.female if south == 1
pex sec7_3_south
regress wage educ black female c.black#c.female south c.south#c.educ c.south#c.black c.south#c.female c.south#c.black#c.female
pex sec7_3_full
test south c.south#c.educ c.south#c.black c.south#c.female c.south#c.black#c.female
psc sec7_3_chow r(F)
gen lwage = ln(wage)
regress lwage educ female
pex sec7_4
lincom 100*female
local e1 = r(estimate)
local s1 = r(se)
nlcom 100*(exp(_b[female]) - 1)
file write pfile "sec7_4_gap,est1," %21.0g (`e1') "," %21.0g (`s1') _n
file write pfile "sec7_4_gap,est2," %21.0g (r(b)[1,1]) "," %21.0g (sqrt(r(V)[1,1])) _n

use "$rp/coke.dta", clear
regress coke pratio disp_coke disp_pepsi
pex sec7_5

use "$rp/star.dta", clear
psum sec7_6_regular totalscore tchexper boy freelunch white_asian tchwhite tchmasters schurban schrural if small == 0
psum sec7_6_small totalscore tchexper boy freelunch white_asian tchwhite tchmasters schurban schrural if small == 1
regress totalscore small
pex sec7_6_diff
regress totalscore small tchexper
pex sec7_6_exper
* StatsPAI lists the C(schid) dummies before small and tchexper: same order here
regress totalscore i.schid small tchexper
pex sec7_6_school
testparm i.schid
psc sec7_6_anova r(F)
regress small boy white_asian tchexper freelunch
pex sec7_6_check
pnum sec7_6_check_f F e(F) p Ftail(e(df_m),e(df_r),e(F))

use "$rp/njmin3.dta", clear
regress fte nj d c.nj#c.d
pex sec7_7_1
psc sec7_7_tdelta _b[c.nj#c.d]/_se[c.nj#c.d]
local k = 0
foreach ex in "_cons" "_cons + nj" "_cons + d" "_cons + nj + d + c.nj#c.d" "_cons + d + nj" {
    local ++k
    quietly lincom `ex'
    file write pfile "sec7_7_points,est`k'," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
}
regress fte nj d c.nj#c.d kfc roys wendys co_owned
pex sec7_7_2
regress fte nj d c.nj#c.d kfc roys wendys co_owned southj centralj pa1
pex sec7_7_3
regress demp nj
pex sec7_8

parity_close
