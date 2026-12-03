* Colonescu, Principles of Econometrics with R, Chapter 11 (ch11.do).
clear all
do rp_setup.do
parity_open ch11

use "$rp/truffles.dta", clear
ivregress 2sls q (p = pf) ps di, small
endoglast
pex sec11_1_demand
ivregress 2sls q (p = ps di) pf, small
endoglast
pex sec11_1_supply
regress q ps di pf
pex sec11_1_qred
regress p ps di pf
pex sec11_1_pred

use "$rp/fultonfish.dta", clear
regress lquan mon tue wed thu stormy
pex sec11_2_qred
regress lprice mon tue wed thu stormy
pex sec11_2_pred
ivregress 2sls lquan (lprice = stormy) mon tue wed thu, small
endoglast
pex sec11_2_demand
ivregress 2sls lquan (lprice = mon tue wed thu) stormy, small
endoglast
pex sec11_2_supply

parity_close
