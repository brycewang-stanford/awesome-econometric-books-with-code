* Mitchell (2021), Chapter 12 -- piecewise by categorical interactions.
clear all
do ivrm_setup.do
parity_open ch12
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ)
mkspline ed1 12 ed2 = educ

* 12.2 one knot
regress realrinc i.female##(c.ed1 c.ed2) age
pex sec12_2_ols
plcs sec12_2_slopes "ed1" "ed2" "ed1 + 1.female#c.ed1" "ed2 + 1.female#c.ed2"
testparm i.female#c.ed1 i.female#c.ed2
ptest sec12_2_test
plcs sec12_2_gaps "1.female + 8*1.female#c.ed1" "1.female + 12*1.female#c.ed1" ///
    "1.female + 12*1.female#c.ed1 + 4*1.female#c.ed2" "1.female + 12*1.female#c.ed1 + 8*1.female#c.ed2"

* 12.3 knot and jump
regress realrinc i.female##(c.educ c.hsgrad c.ed2) age
pex sec12_3_ols
plcs sec12_3_women "educ + 1.female#c.educ" "hsgrad + 1.female#c.hsgrad" ///
    "educ + ed2 + 1.female#c.educ + 1.female#c.ed2"
testparm i.female#c.educ i.female#c.hsgrad i.female#c.ed2
ptest sec12_3_test

parity_close
