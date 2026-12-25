* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 5 (ch05.do).
clear all
do nts_setup.do
parity_open ch05

* SPY daily returns in percent
ldcsv spy
gen double y = 100 * spy

* GARCH(1,1), normal errors
arch y, arch(1) garch(1) $tight
parch ex5_4_garch_norm
psc ex5_4_garch_norm_ll e(ll)

* GARCH(1,1), Student-t errors
arch y, arch(1) garch(1) distribution(t) $tight
parch ex5_4_garch_t
psc ex5_4_garch_t_ll e(ll)

* EGARCH(1,1), normal errors: BHHH steps first, then Newton-Raphson
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch y, earch(1) egarch(1) technique(bhhh 20 nr 200) difficult nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parch ex5_4_egarch
psc ex5_4_egarch_ll e(ll)

parity_close
