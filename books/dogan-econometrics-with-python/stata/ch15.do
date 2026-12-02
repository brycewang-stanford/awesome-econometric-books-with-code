* Doğan and Taşpınar, Chapter 15 -- tests and confidence intervals with a
* single regressor (ch15.do).
clear all
do dg_setup.do
parity_open ch15

pnum sec15_1_crit left invnormal(0.025) right invnormal(0.975)
pnum sec15_1_p p 2*normal(-abs(-2.5))

import excel "$dg/caschool.xlsx", firstrow clear
regress testscr str
pex sec15_2_ols
local t = _b[str]/_se[str]
local tc = _b[_cons]/_se[_cons]
pnum sec15_2_tests t_cons `tc' t_str `t' p_normal 2*normal(-abs(`t')) p_t_str 2*ttail(e(df_r),abs(`t')) p_t_cons 2*ttail(e(df_r),abs(`tc'))
local z = invnormal(0.975)
pnum sec15_3_ci_normal lo _b[str]-`z'*_se[str] hi _b[str]+`z'*_se[str]
matrix T = r(table)
pnum sec15_3_ci_t lo_str T[5,1] hi_str T[6,1] lo_cons T[5,2] hi_cons T[6,2]

gen D = str < 20
regress testscr D
pex sec15_4_dummy
regress testscr str, vce(robust)
pex sec15_5_hc1

parity_close
