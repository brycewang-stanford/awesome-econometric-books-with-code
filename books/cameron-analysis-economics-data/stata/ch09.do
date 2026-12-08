* Cameron, Analysis of Economics Data (2022)
* Chapter 9 -- models with natural logarithms (aed_ch09.do).
clear all
do aed_setup.do
parity_open ch09

* --- 9.3 Table 9.2
use "$dd/AED_EARNINGS.DTA", clear
generate double lnearn = ln(earnings)
generate double lneduc = ln(education)
psumm sec9_3_summ earnings lnearn education lneduc
regress earnings education
pex sec9_3_linlin
pfit sec9_3_linlin_fit
regress earnings education, vce(robust)
pex sec9_3_linlin_rob
regress lnearn education
pex sec9_3_loglin
pfit sec9_3_loglin_fit
regress lnearn lneduc
pex sec9_3_loglog
pfit sec9_3_loglog_fit
regress earnings lneduc
pex sec9_3_linlog
pfit sec9_3_linlog_fit

* --- 9.5 S&P 500
use "$dd/AED_SP500INDEX.DTA", clear
psumm sec9_5_summ year sp500 lnsp500
regress lnsp500 year
pex sec9_5_growth
predict double plnsp500
generate double psp500 = exp(plnsp500)*exp(e(rmse)^2/2)
psumm sec9_5_pred plnsp500 psp500

parity_close
