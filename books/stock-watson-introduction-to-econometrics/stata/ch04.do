* Stock and Watson 4e, Chapter 4 -- Table 4.1 and equation 4.11 (SW_4E_ch4.do).
clear all
do sw_setup.do
parity_open ch04

use "$sw/caschool.dta", clear
psum sec4_1_summ str testscr
pctile pct_tsc = testscr, nq(20)
pctile pct_str = str, nq(20)
forvalues i = 1/19 {
    pnum sec4_1_pct`i' testscr pct_tsc[`i'] str pct_str[`i']
}
correlate str testscr
pnum sec4_1_corr corr r(rho)
regress testscr str, r
pex sec4_2_ols
pnum sec4_2_fit r2 e(r2) ser e(rmse)

parity_close
