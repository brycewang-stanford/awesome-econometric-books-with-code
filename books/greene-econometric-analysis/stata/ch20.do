* Greene, Econometric Analysis (8th ed.), Chapter 20 (ch20.do).
clear all
do gr_setup.do
parity_open ch20

* 20.1 consumption function, DW and BG
grload F5.2
generate t = _n
tsset t
generate double lnC = ln(REALCONS)
generate double lnY = ln(REALDPI)
regress lnC lnY
pex sec20_1
estat dwatson
local dw = r(dw)
estat bgodfrey, lags(4)
matrix c = r(chi2)
pnum sec20_1_tests dw `dw' bg4 c[1,1]

* 20.2 Prais-Winsten, Cochrane-Orcutt
prais lnC lnY
pex sec20_2_prais
prais lnC lnY, corc twostep
pex sec20_2_corc

* 20.3 Newey-West
newey lnC lnY, lag(4)
pex sec20_3

* 20.4 GARCH(1,1)
grload F20.1
generate t = _n
tsset t
arch Y, arch(1) garch(1) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
pall sec20_4
psc sec20_4_ll e(ll)

parity_close
