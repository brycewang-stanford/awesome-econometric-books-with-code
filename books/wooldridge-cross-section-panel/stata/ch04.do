* Wooldridge, Econometric Analysis of Cross Section and Panel Data,
* Chapter 4: the single-equation linear model and OLS -- Stata reference run
* of the UCLA OARC code (page numbers of the first edition).
clear all
do wcs_setup.do
parity_open ch04

* Example 4.1  A wage equation for married women
use "$wcs/mroz", clear
reg lwage exper expersq educ age kidslt6 kidsge6
pex ex4_1
test age kidslt6 kidsge6
psc ex4_1_f r(F)
reg lwage exper expersq educ age kidslt6 kidsge6, robust
pex ex4_1_robust

* LM test of the excluded variables (N R^2 of restricted residuals)
reg lwage exper expersq educ
predict double res, res
reg res exper expersq educ age kidslt6 kidsge6
psc ex4_1_lm e(N)*e(r2)
psc ex4_1_lm_p chi2tail(3, e(N)*e(r2))

* Heteroskedasticity-robust LM test
reg lwage exper expersq educ
predict double u, res
foreach v in age kidslt6 kidsge6 {
    reg `v' exper expersq educ if lwage < .
    predict double r_`v', res
}
gen double rage = u*r_age
gen double rle6 = u*r_kidslt6
gen double rge6 = u*r_kidsge6
gen one = 1 if u < .
reg one rage rle6 rge6, nocons
psc ex4_1_rlm e(N) - e(rss)
psc ex4_1_rlm_p chi2tail(3, e(N) - e(rss))

* Example 4.3  The omitted ability problem: IQ as a proxy
use "$wcs/nls80", clear
reg lwage exper tenure married south urban black educ
pex ex4_3_noiq
reg lwage exper tenure married south urban black educ iq
pex ex4_3_iq

* Example 4.4  Lagged dependent variable as a proxy
use "$wcs/jtrain1", clear
gen scrap88 = (year == 1988 & scrap < .)
reg lscrap grant if scrap88
pex ex4_4_static
reg lscrap grant lscrap_1 if scrap88
pex ex4_4_lag

* Example 4.5  Interacting IQ with education
use "$wcs/nls80", clear
gen double educ_iq = educ*iq
reg lwage exper tenure married south urban black educ iq educ_iq
pex ex4_5
test iq educ_iq
psc ex4_5_f r(F)

parity_close
