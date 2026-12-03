* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 4 --
* Stata reference run (ch04.do).
clear all
do hr_setup.do
parity_open ch04

pnum ex4_1_cv t5 invttail(522,0.05) t1 invttail(522,0.01) n5 invnormal(0.95) n1 invnormal(0.99)
pnum ex4_3_cv t5 invttail(137,0.025) t1 invttail(137,0.005) n5 invnormal(0.975) n1 invnormal(0.995)

use "$hd/wage1.dta", clear
generate double ln_wage = log(wage)
regress ln_wage educ exper tenure
pex ex4_1

use "$hd/gpa1.dta", clear
regress colGPA hsGPA ACT skipped
local t
local p
local j = 0
foreach v in _cons hsGPA ACT skipped {
    local ++j
    local tv = _b[`v']/_se[`v']
    local t `t' t`j' `tv'
    local p `p' p`j' 2*ttail(137,abs(`tv'))
}
pex ex4_3
pnum ex4_3_t `t'
pnum ex4_3_p `p'

use "$hd/rdchem.dta", clear
generate double ln_rd = log(rd)
generate double ln_sales = log(sales)
foreach lev in 95 99 {
    regress ln_rd ln_sales profmarg, level(`lev')
    matrix T = r(table)
    pnum ex4_8_ci`lev' ci1 T[5,3] ci2 T[6,3] ci3 T[5,1] ci4 T[6,1] ci5 T[5,2] ci6 T[6,2]
}
pex ex4_8

use "$hd/mlb1.dta", clear
generate double ln_salary = log(salary)
regress ln_salary years gamesyr
local r2r = e(r2)
regress ln_salary years gamesyr bavg hrunsyr rbisyr
local r2u = e(r2)
local F = (`r2u'-`r2r')/(1-`r2u')*(e(N)-6)/3
pnum sec4_1_ftest r2_ur `r2u' r2_r `r2r' fstat `F' cv invFtail(3,347,0.01) fpval Ftail(3,347,`F')
test bavg hrunsyr rbisyr
psc sec4_2_ftest_auto r(F)
psc sec4_2_fpval r(p)
test (bavg = 0) (hrunsyr = 2*rbisyr)
psc sec4_3_ftest_auto2 r(F)
psc sec4_3_fpval r(p)
test gamesyr hrunsyr rbisyr
psc sec4_4_ftest_auto3 r(F)
psc sec4_4_fpval r(p)

use "$hd/meap93.dta", clear
generate double b_s = benefits/salary
generate double ln_salary = log(salary)
generate double ln_enroll = log(enroll)
generate double ln_staff = log(staff)
regress ln_salary b_s
pex ex4_10_m1
regress ln_salary b_s ln_enroll ln_staff
pex ex4_10_m2
regress ln_salary b_s ln_enroll ln_staff droprate gradrate
pex ex4_10_m3

parity_close
