* Mitchell (2021), Chapter 14 -- continuous by categorical by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch14
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)

regress realrinc c.educ##i.female##i.race age
pex sec14_2_ols
testparm c.educ#i.female#i.race
ptest sec14_2_test
margins female#race, dydx(educ)
pmg sec14_2_slopes
plcs sec14_2_gender_diff "c.educ#1.female" "c.educ#1.female + c.educ#1.female#2.race" ///
    "c.educ#1.female + c.educ#1.female#3.race"

parity_close
