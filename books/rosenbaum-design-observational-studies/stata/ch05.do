* Rosenbaum, Design of Observational Studies, Chapter 5 (Tables 5.3, 5.5).
* Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch05

* Table 5.3: math scores, pairs oriented (z = 0) minus (z = 1), as cohere(..., 1-z, ...)
import delimited using "$csv/angristlavy.csv", clear asdouble
sort pair z
gen t = 1 - z
pairdiff avgmath t dmath
rbounds dmath, gamma(1 1.65)
prb ex5_3_math

import delimited using "$csv/teeth.csv", clear asdouble
pairdiff either4up smoker dup
rbounds dup, gamma(1 2)
prb ex5_3_teeth_up

* Table 5.5
import delimited using "$csv/pinto.csv", clear asdouble
gen t = group == "painter"
gen long k = sum(t == 1) if t == 1
replace k = sum(t == 0) if t == 0
keep mn t k longex
reshape wide mn longex, i(k) j(t)
gen double d = mn1 - mn0
rbounds d, gamma(1 2 3.3)
prb ex5_5_pinto
keep if longex1 == 1
rbounds d, gamma(1 3.3)
prb ex5_5_pinto_long
parity_close
