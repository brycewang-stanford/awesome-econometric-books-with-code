* Chapter 5: instrumental variables estimation of single-equation models.
* ivreg (UCLA) is written as ivregress 2sls, small, which is identical.
clear all
do wcs_setup.do
parity_open ch05

* Example 5.3  Return to education for working women
use "$wcs/mroz", clear
reg educ exper expersq motheduc fatheduc huseduc if lwage < .
pex ex5_3_first
test motheduc fatheduc huseduc
psc ex5_3_firstF r(F)
ivregress 2sls lwage exper expersq (educ = fatheduc huseduc motheduc), small
endoglast
pex ex5_3_iv
reg lwage exper expersq educ
pex ex5_3_ols

* Example 5.4  Testing the exclusion of two instruments
ivregress 2sls lwage exper expersq kidslt6 kidsge6 (educ = fatheduc huseduc motheduc), small
test kidslt6 kidsge6
psc ex5_4_f r(F)
endoglast
pex ex5_4_iv

* Example 5.5  Multiple indicators: KWW as instrument for IQ
use "$wcs/nls80", clear
ivregress 2sls lwage exper tenure married south urban black educ (iq = kww), small
endoglast
pex ex5_5

parity_close
