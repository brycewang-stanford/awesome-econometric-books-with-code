* Brooks, Chapter 5 -- the CAPM (ch05.do)
clear all
do bf_setup.do
parity_open ch05
use "$bf/capm.dta", clear
gen double ersandp = 100*ln(sandp/sandp[_n-1]) - ustb3m/12
gen double erford = 100*ln(ford/ford[_n-1]) - ustb3m/12
regress erford ersandp
pex sec5_1_capm
test ersandp = 1
psc sec5_2_beta1_F r(F)
parity_close
