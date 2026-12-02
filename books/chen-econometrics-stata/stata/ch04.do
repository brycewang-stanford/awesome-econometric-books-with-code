* 陈强《计量经济学及Stata应用》2e, Chapter 4 -- Simple regression
* (Chapter_04.do): OLS of lnw on s (4.7), stored results (4.8) and a
* simulated regression (4.9). The draws of 4.9 come from cq_sim.py
* (sim_ch04_ols.csv): Stata's and NumPy's random numbers differ.
* Dropped: list, the graphs (twoway scatter/lfit/function).
clear all
do cq_setup.do
parity_open ch04

* 4.7
use "$cq/grilic.dta", clear
reg lnw s
pex sec4_7_ols
reg lnw s,noc
pex sec4_7_noc

* 4.8
use "$cq/grilic.dta", clear
sum s
return list
display r(sd)/r(mean)
pnum sec4_8_sum N r(N) mean r(mean) Var r(Var) sd r(sd) min r(min) max r(max) sum r(sum) cv r(sd)/r(mean)

reg lnw s
ereturn list
pnum sec4_8_ereturn N e(N) df_m e(df_m) df_r e(df_r) F e(F) r2 e(r2) rmse e(rmse) mss e(mss) rss e(rss) ///
    r2_a e(r2_a) ll e(ll) ll_0 e(ll_0) rank e(rank)

* 4.9
clear
* set obs 20; set seed 10101; gen x = rnormal(3,4); gen e = rnormal(0,9)
import delimited "$cq/sim_ch04_ols.csv", asdouble clear
gen y = 1 + 2*x + e
reg y x
pex sec4_9_ols

parity_close
