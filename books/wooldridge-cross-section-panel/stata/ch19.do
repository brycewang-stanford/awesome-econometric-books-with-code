* Chapter 19: count data and related models.
clear all
do wcs_setup.do
parity_open ch19

* Example 19.1  Fertility: linear and Poisson regression
use "$wcs/fertil2", clear
reg children educ age agesq evermarr urban electric tv
pex ex19_1_ols
glm children educ age agesq evermarr urban electric tv, family(poisson) link(log) robust
pex ex19_1_poisson
psc ex19_1_ll e(ll)
predict double mu, mu
gen double res = children - mu
gen double stdressq = res^2/mu
sum stdressq
psc ex19_1_sigma sqrt(r(mean)*r(N)/(r(N) - 7))

* Example 19.2  Endogenous education in the fertility equation
reg educ frsthalf age agesq evermarr urban electric tv
pex ex19_2_first
predict double r, res
glm children educ age agesq evermarr urban electric tv r, family(poisson) link(log) robust
pex ex19_2_cf

parity_close
