* Brooks, Chapter 8 -- quantile regression (ch08.do)
clear all
do bf_setup.do
parity_open ch08
use "$bf/capm.dta", clear
gen double ersandp = 100*ln(sandp/sandp[_n-1]) - ustb3m/12
gen double erford = 100*ln(ford/ford[_n-1]) - ustb3m/12
drop if missing(ersandp, erford)
qreg erford ersandp, quantile(0.5)
pex sec8_1_median
forvalues k = 1/9 {
    qreg erford ersandp, quantile(0.`k')
    pex sec8_2_q`k'0
}
parity_close
