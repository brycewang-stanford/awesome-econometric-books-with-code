* Chapter 16: corner solution outcomes and censored regression.
clear all
do wcs_setup.do
parity_open ch16

* Example 16.3  Annual hours of married women
use "$wcs/mroz", clear
global xh nwifeinc educ exper expersq age kidslt6 kidsge6
reg hours $xh
pex ex16_3_ols
psc ex16_3_ols_r2 e(r2)
tobit hours $xh, ll(0)
pex ex16_3_tobit, eq(hours)
psc ex16_3_sigma sqrt(_b[/var(e.hours)])
psc ex16_3_ll e(ll)
local se = sqrt(_b[/var(e.hours)])
predict double xb, xb
gen double yhat = normal(xb/`se')*xb + `se'*normalden(xb/`se')
reg hours yhat
pex ex16_3_fit
psc ex16_3_tobit_r2 e(r2)
tobit hours $xh unem city, ll(0)
pex ex16_3_more, eq(hours)
psc ex16_3_more_ll e(ll)

parity_close
