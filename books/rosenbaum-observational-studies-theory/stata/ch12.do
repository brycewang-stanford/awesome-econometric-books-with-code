* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* Chapter 12: mercury, an unaffected outcome (ch12.do).
clear all
do itos_setup.do
parity_open ch12

import delimited using "$csv/aHDL.csv", clear asdouble case(preserve)
foreach g in Daily Never PastBinge Rarely {
    quietly count if missing(mmercury) & grp == "`g'"
    pnum ex12_1_mercury miss_`g' r(N)
    quietly count if !missing(mmercury) & grp == "`g'"
    pnum ex12_1_mercury obs_`g' r(N)
}

parity_close
