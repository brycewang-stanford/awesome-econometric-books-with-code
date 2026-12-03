* Ding, Appendix A2 (chapter 31 here) -- Stata reference run.
clear all
do dn_setup.do
parity_open ch31
use "$dd/BostonHousing.dta", clear
generate double chas1 = chas == "1"
local xs crim zn indus chas1 nox rm age dis rad tax ptratio b lstat
regress medv `xs'
pex sec31_1_ols
regress medv `xs', vce(robust)
pex sec31_1_hc1
hc0
pex sec31_1_hc0
regress medv `xs', vce(hc2)
pex sec31_1_hc2
regress medv `xs', vce(hc3)
pex sec31_1_hc3
use "$dd/lalonde.dta", clear
generate double re78pos = re78 > 0
logit re78pos age educ black hisp married nodegr re74 re75 u74 u75 treat
pex sec31_2_logit
parity_close
