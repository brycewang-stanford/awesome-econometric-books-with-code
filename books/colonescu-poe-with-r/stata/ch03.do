* Colonescu, Principles of Econometrics with R, Chapter 3 (ch03.do).
clear all
do rp_setup.do
parity_open ch03

use "$rp/food.dta", clear
regress food_exp income
matrix T = r(table)
pnum sec3_3_ci lowb_b1 T[5,2] upb_b1 T[6,2] lowb_b2 T[5,1] upb_b2 T[6,1]
local df = e(df_r)

lincom income
local t0 = r(t)
local p0 = r(p)
lincom income - 5.5
local t55 = r(t)
lincom income - 15
local t15 = r(t)
pnum sec3_5 t_0 `t0' p_0 `p0' tcr2 invttail(`df',0.025) t_55 `t55' p_55 ttail(`df',`t55') tcr_right invttail(`df',0.05) ///
     t_15 `t15' p_15 1-ttail(`df',`t15') tcr_left -invttail(`df',0.05)

lincom _cons + 20*income
plc sec3_7
local lo = r(lb)
local hi = r(ub)
lincom _cons + 20*income - 250
pnum sec3_7_test lowbL `lo' upbL `hi' t r(t) p_value r(p)

use "$rp/table2_2.dta", clear
forvalues i = 1/10 {
    quietly regress y`i' x
    matrix T = r(table)
    local l1_`i' = T[5,2]
    local u1_`i' = T[6,2]
    local l2_`i' = T[5,1]
    local u2_`i' = T[6,1]
}
local args
forvalues i = 1/10 {
    local args `args' lowb1_`i' `l1_`i'' upb1_`i' `u1_`i'' lowb2_`i' `l2_`i'' upb2_`i' `u2_`i''
}
pnum sec3_4 `args'

parity_close
