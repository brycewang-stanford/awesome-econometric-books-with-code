* Baltagi, Chapter 8: dynamic panel data models (cigarette demand).
* Needs xtabond2 (ssc install xtabond2).
clear all
do bal_setup.do
parity_open ch08

import delimited using "$csv/cigarettes.csv", clear asdouble
xtset state yr
local d dum3 dum8 dum10-dum29

* Table 8.2: two-step difference GMM, collapsed instruments, Windmeijer SEs
quietly xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') noleveleq robust twostep
pex ex8_2
pnum ex8_2_tests ar1 e(ar1) ar2 e(ar2) sargan e(sargan) hansen e(hansen)
* the one-step version (robust standard errors)
quietly xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') noleveleq robust
pex ex8_2_onestep
pnum ex8_2_onestep_tests ar1 e(ar1) ar2 e(ar2) sargan e(sargan)

* Table 8.3: two-step system GMM
quietly xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') robust twostep
pex ex8_3
pnum ex8_3_tests ar1 e(ar1) ar2 e(ar2) sargan e(sargan) hansen e(hansen)
quietly xtabond2 lnc L.lnc lnrp lnrpn lnrdi `d', gmm(L.lnc, collapse) iv(lnrp lnrpn lnrdi `d') robust
pex ex8_3_onestep
pnum ex8_3_onestep_tests ar1 e(ar1) ar2 e(ar2) sargan e(sargan)

parity_close
