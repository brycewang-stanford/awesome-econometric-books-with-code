* Mitchell (2021), Chapter 6 -- continuous by continuous by continuous interactions.
clear all
do ivrm_setup.do
parity_open ch06
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

regress realrinc c.educ##c.age##c.yrint72 i.female
pex sec6_2_ols
testparm c.educ#c.age#c.yrint72
ptest sec6_2_test
margins, dydx(educ) at(age=(30 50 70) yrint72=(0 10 20 30 38))
pmg sec6_2_educ_slopes
margins, at(educ=(12 16) age=(30 50 70) yrint72=(0 38))
pmg sec6_2_margins
quietly regress realrinc c.educ##c.age##c.yrint72 i.female
plcs sec6_2_diffs "40*c.educ#c.age" "40*c.educ#c.age + 40*38*c.educ#c.age#c.yrint72"

parity_close
