* Chapter 6: additional single-equation topics.
clear all
do wcs_setup.do
parity_open ch06

* Example 6.1  Testing for endogeneity of education (control function)
use "$wcs/mroz", clear
reg educ exper expersq motheduc fatheduc huseduc if lwage < .
predict double resids, res
reg lwage exper expersq educ resids
pex ex6_1

* Example 6.2  Endogeneity of education and black x education
use "$wcs/card", clear
gen black_educ = black*educ
global xc exper expersq smsa smsa66 south reg661 reg662 reg663 reg664 reg665 reg666 reg667 reg668
reg lwage educ black_educ black $xc
pex ex6_2_ols
gen black_nearc4 = black*nearc4
reg educ exper expersq black smsa smsa66 south reg661 reg662 reg663 reg664 reg665 reg666 reg667 ///
    reg668 nearc4 black_nearc4
predict double er, res
reg black_educ exper expersq black smsa smsa66 south reg661 reg662 reg663 reg664 reg665 reg666 ///
    reg667 reg668 nearc4 black_nearc4
predict double br, res
reg lwage educ black_educ black $xc er br
pex ex6_2_cf
test er br
psc ex6_2_f r(F)
ivregress 2sls lwage (educ black_educ = nearc4 black_nearc4) black $xc, small
endoglast
pex ex6_2_iv

* Example 6.3  Overidentification tests (ivreg2)
use "$wcs/mroz", clear
ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc)
endoglast
pex ex6_3_iv
qui ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc)
psc ex6_3_sargan e(sargan)
ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc), robust
endoglast
pex ex6_3_robust
qui ivreg2 lwage exper expersq (educ = motheduc fatheduc huseduc), robust
psc ex6_3_hansen e(j)

* Example 6.4  RESET as an LM test
use "$wcs/nls80", clear
reg lwage exper tenure married south urban black educ
predict double resid, res
predict double yhat
gen double y2 = yhat^2
gen double y3 = yhat^3
reg resid exper tenure married south urban black educ y2 y3
psc ex6_4_lm e(N)*e(r2)
psc ex6_4_p chi2tail(2, e(N)*e(r2))

* Example 6.5  Workers' compensation and duration on benefits
use "$wcs/injury", clear
gen afchnge_highearn = afchnge*highearn
reg ldurat afchnge highearn afchnge_highearn if ky == 1
pex ex6_5

parity_close
