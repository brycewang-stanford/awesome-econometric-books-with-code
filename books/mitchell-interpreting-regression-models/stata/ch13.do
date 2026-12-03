* Mitchell (2021), Chapter 13 -- continuous by continuous by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch13
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

regress realrinc i.female##c.educ##c.age
pex sec13_2_ols
testparm i.female#c.educ#c.age
ptest sec13_2_test
margins, dydx(educ) at(female=(0 1) age=(30(10)70))
pmg sec13_2_slopes
margins, at(female=(0 1) educ=(12 16) age=(30(10)70))
pmg sec13_2_margins
plcs sec13_2_rates "c.educ#c.age" "c.educ#c.age + 1.female#c.educ#c.age"

parity_close
