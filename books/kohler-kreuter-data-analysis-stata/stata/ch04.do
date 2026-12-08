* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 4 -- General comments on the statistical commands: r() and e()
* results, factor variables, predictions.
clear all
do kk_setup.do
parity_open ch04

use "$dd/data1", clear
mvdecode income, mv(0=.c)

* using r(): standardize income with the results of summarize
summarize income
generate double z_income = (income - r(mean))/r(sd)
psumm sec4_1_z z_income

* using e(): the results a regression leaves behind
regress income yedu
pex sec4_2_reg
pnum sec4_2_e N e(N) df_m e(df_m) df_r e(df_r) F e(F) r2 e(r2) r2_a e(r2_a) rmse e(rmse) mss e(mss) rss e(rss) ll e(ll)
predict double yhat
predict double resid, residuals
psumm sec4_2_pred yhat if e(sample)
* the residuals' mean is zero up to rounding: compare their sd, min and max
quietly summarize resid if e(sample)
pnum sec4_2_resid sd r(sd) min r(min) max r(max)

* factor variables
regress income c.yedu##i.sex
pex sec4_3_fv
regress income i.sex ib4.edu c.yedu
pex sec4_3_ib

parity_close
