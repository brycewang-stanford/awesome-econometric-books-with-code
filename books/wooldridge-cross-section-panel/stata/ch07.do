* Chapter 7: estimating systems of equations by OLS and GLS.
clear all
do wcs_setup.do
parity_open ch07

* Example 7.3  Wages and fringe benefits as a SUR system
use "$wcs/fringe", clear
global xs educ exper expersq tenure tenuresq union south nrtheast nrthcen married white male
sureg (hrearn $xs) (hrbens $xs)
pex ex7_3_earn, eq(hrearn)
pex ex7_3_bens, eq(hrbens)

* Example 7.7  Pooled OLS and xtgls on the job training data
use "$wcs/jtrain1", clear
reg lscrap d89 d88 grant grant_1
pex ex7_7_pols
xtgls lscrap d89 d88 grant grant_1, i(fcode)
pex ex7_7_gls

* Examples 7.8-7.9  Grade point average panel and serial correlation
use "$wcs/gpa", clear
global xg spring cumgpa crsgpa frstsem season sat verbmath hsperc hssize black female
reg trmgpa $xg
pex ex7_8_pols
xtgls trmgpa $xg, i(id)
pex ex7_8_gls
qui reg trmgpa $xg
predict double res, res
sort id term
by id: gen double res1 = res[_n-1]
reg trmgpa cumgpa crsgpa season sat verbmath hsperc hssize black female res1
pex ex7_9

parity_close
