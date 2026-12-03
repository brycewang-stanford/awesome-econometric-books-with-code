* Facure, Chapter 8 -- Instrumental Variables (ch08.do).
* Reads the simulated instruments written by ch08_instrumental_variables.py.
clear all
do fb_setup.do
parity_open ch08

fbcsv ak91.csv
forvalues q = 1/4 {
    gen q`q' = quarter_of_birth == `q'
}
regress years_of_schooling i.year_of_birth i.state_of_birth q4
pex ex8_1
local fs = _b[q4]
predict years_of_schooling_fitted
regress log_wage i.year_of_birth i.state_of_birth q4
pex ex8_2
pnum ex8_3 wald _b[q4]/`fs'
regress log_wage i.year_of_birth i.state_of_birth years_of_schooling_fitted
pex ex8_4

ivregress 2sls log_wage i.year_of_birth i.state_of_birth (years_of_schooling = q4), vce(robust)
endoglast
pex ex8_5
ivregress 2sls log_wage i.year_of_birth i.state_of_birth (years_of_schooling = q1 q2 q3), vce(robust)
endoglast
pex ex8_6
* the formula's factor terms come first in StatsPAI (as in patsy), then years_of_schooling
regress log_wage i.state_of_birth i.year_of_birth i.quarter_of_birth years_of_schooling, vce(robust)
hc0
pex ex8_7

fbcsv ch08_weak_iv.csv sim
local out
forvalues z = 0/49 {
    quietly correlate T Z_`z'
    local r = r(rho)
    local out `out' z`z' `r'
    quietly ivregress 2sls Y X (T = Z_`z'), vce(robust)
    file write pfile "ex8_8,z`z'," %21.0g (_b[T]) "," %21.0g (_se[T]) _n
}
pnum ex8_8_corr `out'

parity_close
