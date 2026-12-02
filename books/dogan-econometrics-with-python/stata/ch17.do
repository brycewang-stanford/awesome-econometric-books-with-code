* Doğan and Taşpınar, Chapter 17 -- tests and confidence intervals in
* multiple regression (ch17.do).
clear all
do dg_setup.do
parity_open ch17

import excel "$dg/caschool.xlsx", sheet("caschool") firstrow clear
gen double expn = expn_stu/1000
regress testscr str expn el_pct
pex sec17_1_homo
regress testscr str expn el_pct, vce(robust)
pex sec17_1_hc1
local t = _b[str]/_se[str]
pnum sec17_1_p p_normal 2*normal(-abs(`t')) p_t 2*ttail(e(df_r),abs(`t'))
local z = invnormal(0.975)
local out
foreach v in str expn el_pct {
    local out `out' lo_`v' _b[`v']-`z'*_se[`v']
}
local out `out' lo_Intercept _b[_cons]-`z'*_se[_cons]
foreach v in str expn el_pct {
    local out `out' hi_`v' _b[`v']+`z'*_se[`v']
}
local out `out' hi_Intercept _b[_cons]+`z'*_se[_cons]
pnum sec17_1_ci_normal `out'

pnum sec17_2_fcrit crit invFtail(5,10,0.05)

local Fall = e(F)
local pall = Ftail(e(df_m), e(df_r), e(F))
test str expn
pnum sec17_3_joint F r(F) p r(p) p_chi2 chi2tail(2,2*r(F)) crit invchi2tail(2,0.05)/2
pnum sec17_3_overall F `Fall' p `pall'
test str expn el_pct
pnum sec17_3_all F r(F) p r(p)
test str = expn
pnum sec17_3_eq F r(F) p r(p)

local out
foreach a in 0.10 0.05 0.01 {
    foreach q in 2 3 4 {
        local out `out' a`=round(100*`a')'_q`q' invnormal(1-`a'/(2*`q'))
    }
}
pnum sec17_4_bonferroni `out'

* Confidence set: robust F statistics on the book's 30 x 30 grid
* (np.linspace(b - h, b + h, 30): start + i*step, the last point exactly b + h)
local bs = _b[str]
local be = _b[expn]
forvalues i = 1/30 {
    if `i' == 30 local e = `be' + 5
    else local e = (`be' - 5) + (`i' - 1)*((10)/29)
    forvalues j = 1/30 {
        if `j' == 30 local s = `bs' + 2
        else local s = (`bs' - 2) + (`j' - 1)*((4)/29)
        quietly test (str = `s') (expn = `e')
        file write pfile "sec17_4_confset,f_`i'_`j'," %21.0g (r(F)) ",0" _n
    }
}

local c1 str
local c2 str el_pct
local c3 str el_pct meal_pct
local c4 str el_pct calw_pct
local c5 str el_pct meal_pct calw_pct
local out
forvalues k = 1/5 {
    regress testscr `c`k'', vce(robust)
    pex sec17_5_m`k'
    local out `out' ser`k' `e(rmse)'
}
pnum sec17_5_ser `out'

parity_close
