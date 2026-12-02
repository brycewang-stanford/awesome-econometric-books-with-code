* Doğan and Taşpınar, Chapter 16 -- linear regression with multiple
* regressors (ch16.do). The simulation reads the samples that
* ch16_multiple_regression.py writes to $dg/sim.
clear all
do dg_setup.do
parity_open ch16

import excel "$dg/caschool.xlsx", firstrow clear
psum sec16_1_summ str el_pct testscr
correlate str el_pct testscr
matrix C = r(C)
pnum sec16_1_corr str_el C[2,1] str_testscr C[3,1] el_testscr C[3,2]
regress testscr str
pex sec16_2_m1
local ser1 = e(rmse)
regress testscr str el_pct
pex sec16_2_m2
pnum sec16_3_ser ser1 `ser1' ser2 e(rmse)
pnum sec16_3_fit ser e(rmse) rmse sqrt(e(rss)/e(N)) r2 e(r2) r2a e(r2_a)

* Frisch-Waugh
regress str el_pct
predict double r_str, resid
regress testscr el_pct
predict double r_testscr, resid
regress r_testscr r_str, noconstant
pex sec16_2_fwl

* Simulation: 10,000 samples of n = 100
import delimited "$dg/sim/ch16_samples.csv", clear asdouble case(preserve)
program define ols2, rclass
    syntax [in]
    quietly regress Y X1 X2 `in'
    return scalar b0 = _b[_cons]
    return scalar b1 = _b[X1]
    return scalar b2 = _b[X2]
end
mcrun14 ols2, reps(10000) n(100) stats(b0 b1 b2) chunk(500)
local out
forvalues j = 0/2 {
    quietly summarize b`j'
    local out `out' mean_b`j' `r(mean)' sd_b`j' `r(sd)'
}
pnum sec16_4_sim `out'

* The dummy variable trap
import excel "$dg/ch8_cps.xlsx", firstrow clear
psum sec16_5_summ ahe yrseduc female age northeast midwest south west
regress ahe yrseduc female northeast midwest south
pex sec16_5_ols
* Stata omits midwest (StatsPAI: west); compare what does not depend on the base
regress ahe yrseduc female northeast midwest south west
pnum sec16_6_trap yrseduc _b[yrseduc] female _b[female] ne_minus_south _b[northeast]-_b[south] r2 e(r2) ser e(rmse)

parity_close
