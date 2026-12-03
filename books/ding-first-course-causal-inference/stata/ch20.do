* Ding, Chapter 20 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch20

* Figure 20.3: the four simulated designs, on the draws of the Python script
set obs 500
mata: D = dn_draws("ch20_sim", 7, 500)'
getmata (x e1 e2 e3 e4 e5 e6) = D, double
generate double z = x >= 0
generate double zx = z * x
generate double y = .
replace y = cond(z, x + e1 + 5, x + e1)
regress y z x zx
pex sec20_1_sim1
replace y = cond(z, x + e2 + 1, x + e2)
regress y z x zx
pex sec20_1_sim2
replace y = cond(z, 5 + .5 * x + e4, 2 * x + e3)
regress y z x zx
pex sec20_1_sim3
replace y = cond(z, 1 + .5 * x + e6, 2 * x + e5)
regress y z x zx
pex sec20_1_sim4

* 20.2.4 Lee (2008)
use "$dd/house.dta", clear
rdrobust y x
pnum sec20_2_rdrobust est e(tau_cl) est_bc e(tau_bc) se e(se_tau_cl) se_robust e(se_tau_rb) h e(h_l) b e(b_l)
* with R's bandwidths
rdrobust y x, h(0.13562630723485422) b(0.24017201211211725)
pnum sec20_2_rdrobust_fixed_h est e(tau_cl) est_bc e(tau_bc) se e(se_tau_cl) se_robust e(se_tau_rb)
generate double z = x >= 0
generate double zx = z * x
local ae
local as
forvalues k = 1/96 {
    local h = round(0.04 + `k' / 100, 0.01)
    quietly regress y z x zx if abs(x) <= `h'
    local ae `ae' h`k' `=_b[z]'
    local as `as' h`k' `=_se[z]'
}
pnum sec20_2_local_est `ae'
pnum sec20_2_local_se `as'
parity_close
