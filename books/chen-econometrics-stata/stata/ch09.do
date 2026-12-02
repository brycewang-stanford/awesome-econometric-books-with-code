* 陈强《计量经济学及Stata应用》(2nd ed.), Chapter 9 -- specification and data
* problems: information criteria, RESET, VIF, leverage, the Chow test and
* interpolation (Chapter_09.do, sections 9.4-9.10).
clear all
do cq_setup.do
parity_open ch09

* 9.4 information criteria for the number of lags
use "$cq/icecream.dta", clear
tsset time
quietly reg consumption temp price income
estat ic
pnum sec9_4_ic0 N el(r(S),1,1) ll el(r(S),1,3) df el(r(S),1,4) aic el(r(S),1,5) bic el(r(S),1,6)
qui reg consumption temp L.temp price income
estat ic
pnum sec9_4_ic1 N el(r(S),1,1) ll el(r(S),1,3) df el(r(S),1,4) aic el(r(S),1,5) bic el(r(S),1,6)
qui reg consumption temp L.temp L2.temp price income
estat ic
pnum sec9_4_ic2 N el(r(S),1,1) ll el(r(S),1,3) df el(r(S),1,4) aic el(r(S),1,5) bic el(r(S),1,6)
reg consumption temp L.temp L2.temp price income
pex sec9_4_lag2
reg consumption temp L.temp price income
pex sec9_4_lag1

* 9.5 RESET
use "$cq/grilic.dta", clear
qui reg lnw s expr tenure smsa rns
pex sec9_5_ols
estat ovtest
pnum sec9_5_reset F r(F) df_r r(df_r)
estat ovtest, rhs
pnum sec9_5_reset_rhs F r(F) df r(df) df_r r(df_r)
gen expr2 = expr^2
reg lnw s expr expr2 tenure smsa rns
pex sec9_5_expr2
estat ovtest, rhs
pnum sec9_5_expr2_reset_rhs F r(F) df r(df) df_r r(df_r)

* 9.6 multicollinearity: VIF
use "$cq/grilic.dta", clear
qui reg lnw s expr tenure smsa rns
estat vif
pvif sec9_6_vif
gen s2 = s^2
reg lnw s s2 expr tenure smsa rns
pex sec9_6_s2
estat vif
pvif sec9_6_s2_vif
reg s2 s
pex sec9_6_s2_on_s
psc sec9_6_s2_on_s_r2 e(r2)
sum s
scalar sd_s = r(sd)
pnum sec9_6_sum_s mean r(mean) sd r(sd)
gen sd = (s-r(mean))/r(sd)
gen sd2 = sd^2
reg lnw sd sd2 expr tenure smsa rns
pex sec9_6_sd2
estat vif
pvif sec9_6_sd2_vif
reg sd2 sd
pex sec9_6_sd2_on_sd
psc sec9_6_sd2_on_sd_r2 e(r2)
reg lnw sd expr tenure smsa rns
pex sec9_6_sd
* the book's dis .2290816/2.231828: the coefficient of sd over the sd of s
psc sec9_6_ratio _b[sd]/sd_s
reg lnw s expr tenure smsa rns
pex sec9_6_ols

* 9.7 an outlier and leverage
use "$cq/nerlove.dta", clear
reg lntc lnq lnpl lnpk lnpf
pex sec9_7_ols
replace lnq = lnq*100 if _n==1
reg lntc lnq lnpl lnpk lnpf
pex sec9_7_outlier
reg lntc lnq lnpl lnpk lnpf if _n>1
pex sec9_7_drop1

use "$cq/nerlove.dta", clear
qui reg lntc lnq lnpl lnpk lnpf
predict lev, leverage
sum lev
pnum sec9_7_lev mean r(mean) max r(max) ratio r(max)/r(mean)
gsort -lev
pnum sec9_7_lev_top lev1 lev[1] lev2 lev[2] lev3 lev[3]
replace lnq = lnq*100 if _n==1
qui reg lntc lnq lnpl lnpk lnpf
predict lev1, lev
sum lev1
pnum sec9_7_lev1 mean r(mean) max r(max) ratio r(max)/r(mean)

* 9.9 the Chow test
use "$cq/consumption.dta", clear
reg c y
pex sec9_9_pooled
scalar ssr = e(rss)
reg c y if year<1992
pex sec9_9_before
scalar ssr1 = e(rss)
reg c y if year>=1992
pex sec9_9_after
scalar ssr2 = e(rss)
psc sec9_9_chow ((ssr-ssr1-ssr2)/2)/((ssr1+ssr2)/40)
pnum sec9_9_ssr ssr ssr ssr1 ssr1 ssr2 ssr2
* the same statistic with the 36 - 4 = 32 degrees of freedom of these data
psc sec9_9_chow32 ((ssr-ssr1-ssr2)/2)/((ssr1+ssr2)/32)

gen d = (year>1991)
gen yd = y*d
reg c y d yd
pex sec9_9_dummies
test d yd
pnum sec9_9_dummies_test F r(F) df r(df) df_r r(df_r)

qui reg c y
estat imtest, white
pnum sec9_9_white chi2 r(chi2) df r(df)
tsset year
estat bgodfrey
pnum sec9_9_bg chi2 el(r(chi2),1,1) df el(r(df),1,1)
newey c y d yd, lag(3)
pex sec9_9_newey
test d yd
pnum sec9_9_newey_test F r(F) df r(df) df_r r(df_r)

* 9.10 linear interpolation of missing values
use "$cq/consumption.dta", clear
gen y1 = y
replace y1 = . if year==1980 | year==1990 | year==2000 | year==2010
ipolate y1 year, gen(y2)
gen lny1 = log(y1)
ipolate lny1 year, gen(lny3)
gen y3 = exp(lny3)
foreach yr in 1980 1990 2000 2010 {
    qui sum y2 if year==`yr'
    scalar a = r(mean)
    qui sum y3 if year==`yr'
    pnum sec9_10_ipolate y2_`yr' a y3_`yr' r(mean)
}

parity_close
