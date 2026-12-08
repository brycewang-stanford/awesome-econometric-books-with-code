* Cameron, Analysis of Economics Data (2022)
* Chapter 7 -- statistical inference for bivariate regression (aed_ch07.do).
clear all
do aed_setup.do
parity_open ch07

* --- 7.1 Table 7.1
use "$dd/AED_HOUSE.DTA", clear
regress price size
pex sec7_1_reg
pci sec7_1_ci
pfit sec7_1_fit

* --- 7.5 test size = 90
test size = 90
ptest sec7_5_test F
regress price size
pnum sec7_5_t t (_b[size]-90)/_se[size]

* --- 7.6 the do-file's ttest size = 90 (mean of size, not the slope)
ttest size = 90
ptt sec7_6_ttest

* --- 7.7 robust standard errors
regress price size, vce(robust)
pex sec7_7_robust
pci sec7_7_ci
pfit sec7_7_fit

* --- 7.3 five artificial observations
clear
input x y
 1 1
 2 2
 3 2
 4 2
 5 3
end
regress y x
pex sec7_3_reg
pci sec7_3_ci

parity_close
