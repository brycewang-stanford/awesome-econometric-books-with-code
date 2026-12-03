* Brooks, Chapter 6 -- multiple hypothesis tests (ch06.do)
clear all
do bf_setup.do
parity_open ch06
use "$bf/capm.dta", clear
gen double ersandp = 100*ln(sandp/sandp[_n-1]) - ustb3m/12
gen double erford = 100*ln(ford/ford[_n-1]) - ustb3m/12
regress erford ersandp
test (ersandp = 1) (_cons = 1)
psc sec6_1_joint_F r(F)
parity_close
