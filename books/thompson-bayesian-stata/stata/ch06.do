* Thompson, Bayesian Analysis with Stata, Chapter 6 (ch06.do).
clear all
do bas_setup.do
parity_open ch06

import delimited using "$csv/ch06_ordinal.csv", clear asdouble
gen g2 = group == 2
gen g3 = group == 3
ologit y g2 g3
pex sec6_2_ologit
pnum sec6_2_cuts cut1 _b[/cut1] cut2 _b[/cut2] cut3 _b[/cut3] ///
    se_cut1 _se[/cut1] se_cut2 _se[/cut2] se_cut3 _se[/cut3]

parity_close
