* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 16 --
* Stata reference run (ch16.do).
clear all
do hr_setup.do
parity_open ch16

use "$hd/mroz.dta", clear
drop if missing(lwage)
generate double logwage = log(wage)
generate double ex_sq = exper^2
ivregress 2sls hours (logwage = exper ex_sq) educ age kidslt6 nwifeinc, small
pex ex16_5_iv1
ivregress 2sls logwage (hours = age kidslt6 nwifeinc) educ exper ex_sq, small
pex ex16_5_iv2

reg3 (hours educ age kidslt6 nwifeinc logwage) (logwage educ exper ex_sq hours)
pex ex16_5_3sls_hours, eq(hours)
pex ex16_5_3sls_wage, eq(logwage)
* the book's systemfit divides the error covariance by sqrt((N-K1)(N-K2)): reg3, dfk
reg3 (hours educ age kidslt6 nwifeinc logwage) (logwage educ exper ex_sq hours), dfk
pex ex16_5_3sls_dfk_hours, eq(hours)
pex ex16_5_3sls_dfk_wage, eq(logwage)

parity_close
