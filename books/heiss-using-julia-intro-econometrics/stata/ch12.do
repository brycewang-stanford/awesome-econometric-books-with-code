* Heiss and Brunner, Using Julia for Introductory Econometrics, Chapter 12 --
* Stata reference run (ch12.do). HC0-type rescaling of newey by (n - k)/n: hc0.ado.
clear all
do hj_setup.do
parity_open ch12

use "$hd/phillips.dta", clear
keep if year <= 1996
tsset year
regress inf unem
estat dwatson
psc sec12_1_dw_static r(dw)
predict double u, residuals
regress u L.u
pex ex12_2_static
regress D.inf unem
estat dwatson
psc sec12_1_dw_expaug r(dw)
predict double e, residuals
regress e L.e
pex ex12_2_expaug

use "$hd/barium.dta", clear
generate t2 = _n
tsset t2
foreach v in chnimp chempi gas rtwex {
    generate double ln_`v' = log(`v')
}
local x ln_chempi ln_gas ln_rtwex befile6 affile6 afdec6
regress ln_chnimp `x'
pex ex12_4
predict double u, residuals
* manual: the first three months dropped
regress u L.u L2.u L3.u `x'
pex ex12_4_manual
test L.u L2.u L3.u
psc ex12_4_bg_manual r(F)
psc ex12_4_bg_manual_pval r(p)
prais ln_chnimp `x', corc
pex ex12_5

use "$hd/prminwge.dta", clear
generate double time = year - 1949
tsset year
foreach v in prepop mincov prgnp usgnp {
    generate double ln_`v' = log(`v')
}
regress ln_prepop ln_mincov ln_prgnp ln_usgnp time
pex ex12_1
newey ln_prepop ln_mincov ln_prgnp ln_usgnp time, lag(2)
hc0
pex ex12_1_hac

use "$hd/nyse.dta", clear
tsset t
regress return L.return
predict double u, residuals
generate double u2 = u^2
regress u2 L.u2
pex ex12_9

parity_close
