* Verbeek, A Guide to Modern Econometrics, Chapter 4 (ch04.do).
clear all
do vb_setup.do
parity_open ch04

* Tables 4.1-4.7: labour demand
use "$dta/labour2.dta", clear
regress labor wage output capital
pex ex4_1
estat hettest, rhs iid
psc ex4_2_bp r(chi2)
predict double u, residuals
generate double u2 = u^2
regress u2 wage output capital
pex ex4_2

foreach v in labor wage output capital {
    generate double ln`v' = ln(`v')
}
regress lnlabor lnwage lnoutput lncapital
pex ex4_3
estat imtest, white
psc ex4_4_white r(chi2_h)
predict double uh, residuals
generate double uh2 = uh^2
generate double lnwage2 = lnwage^2
generate double lnoutput2 = lnoutput^2
generate double lncapital2 = lncapital^2
generate double wo = lnwage*lnoutput
generate double wc = lnwage*lncapital
generate double oc = lnoutput*lncapital
regress uh2 lnwage lnoutput lncapital lnwage2 lnoutput2 lncapital2 wo wc oc
pex ex4_4
regress lnlabor lnwage lnoutput lncapital, vce(robust)
pex ex4_5
generate double lnuh2 = ln(uh2)
regress lnuh2 lnwage lnoutput lncapital
pex ex4_6
predict double xb, xb
generate double w = 1/exp(xb)
regress lnlabor lnwage lnoutput lncapital [aweight=w]
pex ex4_7

* Figure 4.2, Tables 4.9-4.11: ice cream
use "$dta/icecream.dta", clear
tsset time
regress cons income price
pex ex4_8
regress cons income price temp
pex ex4_9
estat dwatson
psc ex4_9_dw r(dw)
prais cons income price temp, corc
pex ex4_10
psc ex4_10_rho e(rho)
regress cons income price temp L.temp
pex ex4_11

* Tables 4.12-4.13: forward discount regressions
use "$dta/forward2c.dta", clear
generate t = _n
tsset t
foreach c in BP EUR {
    local f1 = cond("`c'" == "BP", "F1USB", "F1USEUR")
    generate double s = ln(EXUS`c')
    generate double lf1 = ln(`f1')
    generate double lf3 = ln(F3US`c')
    local lc = lower("`c'")
    generate double y1_`lc' = s - L.lf1
    generate double x1_`lc' = L.s - L.lf1
    generate double y3_`lc' = s - L3.lf3
    generate double x3_`lc' = L3.s - L3.lf3
    drop s lf1 lf3
}
regress y1_bp x1_bp
pex ex4_12_bp
regress y1_eur x1_eur
pex ex4_12_eur
regress y3_bp x3_bp
pex ex4_13_bp
regress y3_eur x3_eur
pex ex4_13_eur
regress y3_bp x3_bp, vce(robust)
pex ex4_13_bp_hc1
regress y3_eur x3_eur, vce(robust)
pex ex4_13_eur_hc1

parity_close
