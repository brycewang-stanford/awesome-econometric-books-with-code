* Chapter 11: more topics in linear unobserved effects models.
clear all
do wcs_setup.do
parity_open ch11

* Example 11.3  First-difference IV with a lagged dependent variable
use "$wcs/cornwell", clear
tsset county year
gen double dy = d.lcrmrte
gen double dly = d.l.lcrmrte
gen double l2y = l2.lcrmrte
gen double l3y = l3.lcrmrte
ivregress 2sls dy (dly = l2y l3y) if year == 87 | year == 88, small
pex ex11_3_iv
reg dly l2y l3y if year == 87 | year == 88
pex ex11_3_first
test l2y l3y
psc ex11_3_firstF r(F)

parity_close
