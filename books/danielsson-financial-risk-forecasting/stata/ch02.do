* Daníelsson, Financial Risk Forecasting, Chapter 2 (ch02.do).
clear all
do frf_setup.do
parity_open ch02

import delimited using "$csv/index.csv", clear asdouble
gen double y = 100*(ln(index) - ln(index[_n-1]))
drop in 1
quietly summarize y
replace y = y - r(mean)
gen t = _n
tsset t

* Listing 2.1: GARCH(1,1), ARCH(1), GARCH(1,1) with t errors, no mean
arch y, noconstant arch(1) garch(1) $tight
parch ex2_1_garch
psc ex2_1_garch_ll e(ll)
arch y, noconstant arch(1) $tight
parch ex2_1_arch
psc ex2_1_arch_ll e(ll)
arch y, noconstant arch(1) garch(1) distribution(t) $tight
parch ex2_1_garch_t
psc ex2_1_garch_t_ll e(ll)

* Listing 2.3: APARCH(1,1) with delta = 2, i.e. GJR (Stata's tarch term is
* e^2 1[e>0]; pgjr converts to sp.garch's alpha + gamma 1[e<0])
arch y, noconstant arch(1) tarch(1) garch(1) $tight
pgjr ex2_3_gjr
scalar ag = _b[ARCH:L.arch] + _b[ARCH:L.tarch]
scalar gg = -_b[ARCH:L.tarch]
scalar sa = (sqrt(ag+gg) + sqrt(ag))/2
pnum ex2_3_aparch_d2 a_aparch sa^2 g_aparch (sqrt(ag+gg)-sqrt(ag))/(sqrt(ag+gg)+sqrt(ag)) ll e(ll)

* Listing 2.3, APARCH with delta estimated: shown, not compared. The log
* likelihood arch reports (-6969.857) is not the sum of the normal log densities
* at its own predicted variances (-6970.0118), so it is no reference for
* sp.garch(model="aparch")
capture noisily arch y, noconstant aparch(1) pgarch(1) technique(bhhh 20 nr 200) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) vce(oim)

parity_close
