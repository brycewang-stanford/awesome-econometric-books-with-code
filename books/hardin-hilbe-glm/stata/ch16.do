* Hardin and Hilbe (2018), Chapter 16 -- the ordered-response family (ordered.do).
* Needs gologit2 (SSC).
clear all
do hh_setup.do
parity_open ch16

* 16.5 synthetic data (drawn in Python)
import delimited using "$sim/ordered.csv", clear asdouble
ologit ys x1 x2, nolog
pall ex16_5_ologit
oprobit ys x1 x2, nolog
pall ex16_5_oprobit
gologit2 ys x1 x2, nolog
pall ex16_5_gologit
test [1=2], notest
test [1=3], accumulate
pnum ex16_5_gologit_test chi2 r(chi2) df r(df)

* 16.6 automobile data
use "$hh/auto", clear
replace rep78=3 if rep78<=3
drop if rep78==.
ologit rep78 foreign length displacement, nolog
pall ex16_6_ologit
oprobit rep78 foreign length displacement, nolog
pall ex16_6_oprobit
gologit2 rep78 foreign length displacement
pall ex16_6_gologit
test [3=4]
pnum ex16_6_gologit_test chi2 r(chi2) df r(df)
gologit2 rep78 foreign length displacement, link(probit) nolog
pall ex16_6_goprobit

* 16.7 partial proportional-odds models
use "$hh/auto", clear
generate headsize = int(headroom+.5)
replace headsize = 4 if headsize==5
ologit headsize foreign mpg price displacement, nolog
pall ex16_7_ologit
gologit2 headsize foreign mpg price displacement
pall ex16_7_gologit
gologit2 headsize foreign mpg price displacement, npl(foreign)
pall ex16_7_ppo

* 16.8 education and religiosity: the ordered logit
use "$hh/edreligion", clear
ologit educlevel religious kids age male, nolog
pall ex16_8_ologit
estat ic
matrix S = r(S)
pnum ex16_8_ic ll S[1,3] aic S[1,5] bic S[1,6]

parity_close
