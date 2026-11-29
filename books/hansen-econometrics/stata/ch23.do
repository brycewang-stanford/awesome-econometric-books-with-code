* Hansen, Econometrics, Chapter 23: nonlinear least squares -- Stata
* reference run of chapter23.do.
clear all
do hansen_setup.do
parity_open ch23

use "$h/AJR2001", clear
gen double x = exp(logmort0)
nl (risk = {b0} + {b1}*((x^{lambda}) - 1)/{lambda}), initial(b0 0 b1 1 lambda 1) r
pall sec23_6_boxcox

use "$h/PSS2017", clear
gen double y = ln(EG_total)
gen double x1 = EC_c
gen double x2 = EC_d
nl (y = {beta} + ({nu}/{rho})*ln({alpha}*(x1^{rho}) + (1-{alpha})*(x2^{rho}))), ///
    initial(beta 0 nu 1 rho .4 alpha .5) vce(cluster country)
pall sec23_7_ces

use "$h/RR2010", clear
tsset year
gen double gdp1 = L.gdp
gen double debt1 = L.debt
drop if year == 1791
nl (gdp = {b1}*(debt1-{c})*(debt1<{c}) + {b2}*(debt1-{c})*(debt1>{c}) + {b3}*gdp1 + {b4}), ///
    initial(b1 .03 b2 -.07 b3 .28 b4 3.8 c 43) r
pall sec23_8_kink

parity_close
