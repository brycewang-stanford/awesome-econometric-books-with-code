* Chapter 10: basic linear unobserved effects panel data models. The robust
* (clustered) fits and the Hausman test continue the examples of the book,
* which UCLA's Stata 8 code could not compute.
clear all
do wcs_setup.do
parity_open ch10

* Example 10.4  Random effects
use "$wcs/jtrain1", clear
xtset fcode year
xtreg lscrap d88 d89 union grant grant_1, re
pex ex10_4
test grant grant_1
psc ex10_4_chi2 r(chi2)
psc ex10_4_sigma_u e(sigma_u)
psc ex10_4_sigma_e e(sigma_e)
xtreg lscrap d88 d89 union grant grant_1, re vce(cluster fcode)
pex ex10_4_cluster

* Example 10.5  Fixed effects
xtreg lscrap d88 d89 union grant grant_1, fe
pex ex10_5
test grant grant_1
psc ex10_5_f r(F)
qui xtreg lscrap d88 d89 union grant grant_1, fe
psc ex10_5_F_u e(F_f)
estimates store fe
xtreg lscrap d88 d89 union grant grant_1, fe vce(cluster fcode)
pex ex10_5_cluster
test grant grant_1
psc ex10_5_cluster_f r(F)
qui xtreg lscrap d88 d89 union grant grant_1, re
estimates store re
hausman fe re
psc ex10_5_hausman r(chi2)

* Example 10.6  First differencing
tsset fcode year
reg d.lscrap d89 d.grant d.grant_1
pex ex10_6
test d.grant d.grant_1
psc ex10_6_f r(F)
predict double u, res
reg u l.u
pex ex10_6_ar1

parity_close
