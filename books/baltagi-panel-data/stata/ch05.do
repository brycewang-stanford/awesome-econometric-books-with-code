* Baltagi, Chapter 5: heteroskedasticity and serial correlation (Grunfeld).
* Needs xtserial (ssc install xtserial).
clear all
do bal_setup.do
parity_open ch05

import delimited using "$csv/grunfeld.csv", clear asdouble
xtset firm year

* Table 5.1: random effects with AR(1) remainder disturbances
quietly xtregar invest value cap, re lbi
pex ex5_1
pnum ex5_1_ar rho_ar e(rho_ar) sigma_u e(sigma_u) sigma_e e(sigma_e) rho_fov e(rho_fov) theta e(thta_50) dw e(d1) lbi e(LBI)

* Table 5.2: unequally spaced panel (1951 and 1952 left out)
quietly xtregar invest value cap if year != 1951 & year != 1952, re lbi
pex ex5_2
pnum ex5_2_ar rho_ar e(rho_ar) sigma_u e(sigma_u) sigma_e e(sigma_e) rho_fov e(rho_fov) theta e(thta_50) dw e(d1) lbi e(LBI)

* Tables 5.5-5.7: FGLS with AR(1) disturbances
quietly xtgls invest value cap, corr(ar1) panels(heteroskedastic)
pex ex5_5
quietly xtgls invest value cap, corr(psar1) panels(heteroskedastic)
pex ex5_6
quietly xtgls invest value cap, corr(psar1) panels(correlated)
pex ex5_7
* the same without the AR(1) part (heteroskedastic / correlated panels)
quietly xtgls invest value cap, panels(heteroskedastic)
pex ex5_5_het
quietly xtgls invest value cap, panels(correlated)
pex ex5_7_corr

* Table 5.9: Wooldridge test for serial correlation
quietly xtserial invest value cap
psc ex5_9 r(F)
psc ex5_9_rho r(corr)
parity_close
