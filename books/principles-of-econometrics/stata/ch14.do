* Principles of Econometrics (5th ed.), Chapter 14: time-varying volatility and
* ARCH models -- Stata reference run of chap14.do (Adkins and Hill).
* arch's default variance of the estimates is OPG.
clear all
do poe_setup.do
parity_open ch14

* Example 14.1  Monthly stock returns
use "$poe/returns5", clear
psum ex14_1 nasdaq allords ftse nikkei

* Example 14.2  Simulated data with and without ARCH errors (draws from poe_data.py)
import delimited using "$poe/sim_ch14_arch.csv", clear asdouble
tsset time
gen double e_arch = 0
replace e_arch = e*(1 + .8*(L1.e_arch)^2)^.5 if time >= 2
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch e, arch(1)
pall ex14_2_noarch
tsfine arch e_arch, arch(1)
pall ex14_2_arch

* Example 14.3  Testing for ARCH effects: BrightenYourDay Lighting returns
use "$poe/byd", clear
gen time = _n
tsset time
regress r
predict ehat, residual
gen ehat2 = ehat*ehat
reg ehat2 L.ehat2
pex ex14_3_aux
psc ex14_3_lm e(N)*e(r2)
regress r
estat archlm, lags(1)
psc ex14_3_archlm el(r(arch), 1, 1)

* Examples 14.4-14.8  ARCH(1), GARCH(1,1), T-GARCH, GARCH-in-mean
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch r, arch(1)
pall ex14_4
psc ex14_4_ll e(ll)
predict htarch1, variance
tsfine arch r, arch(1) garch(1)
pall ex14_6
psc ex14_6_ll e(ll)
predict htgarch, variance
tsfine arch r, arch(1) garch(1) tarch(1)
pgjr ex14_7
tsfine arch r, archm arch(1) garch(1) tarch(1)
pgjr ex14_8
predict htmgarch, variance
psum ex14_8_ht htarch1 htgarch htmgarch
parity_close
