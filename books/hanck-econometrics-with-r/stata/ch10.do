* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 10 -- regression with panel data (ch10.do).
clear all
do hk_setup.do
parity_open ch10

import delimited "$hk/Fatalities.csv", asdouble clear
gen double fatal_rate = fatal/pop*10000
encode state, gen(st)
xtset st year

* 10.1 and 10.2
regress fatal_rate beertax if year == 1982, vce(robust)
pex sec10_1_1982
regress fatal_rate beertax if year == 1988, vce(robust)
pex sec10_1_1988
sort st year
by st: gen double diff_fatal_rate = fatal_rate[_n] - fatal_rate[1] if year == 1988
by st: gen double diff_beertax = beertax[_n] - beertax[1] if year == 1988
regress diff_fatal_rate diff_beertax, vce(robust)
pex sec10_2_diff
quietly summarize fatal_rate
psc sec10_2_mean r(mean)

* 10.3 state fixed effects
* sp.regress lists the C(state) dummies first
regress fatal_rate ibn.st beertax, noconstant
pex sec10_3_lsdv
xtreg fatal_rate beertax, fe vce(cluster st)
pex sec10_3_fe

* 10.4 state and year effects
regress fatal_rate ibn.st i.year beertax, noconstant vce(robust)
pex sec10_4_lsdv
xtreg fatal_rate beertax i.year, fe vce(cluster st)
pex sec10_4_twoway

* 10.6 drunk driving laws
gen double da18 = drinkage >= 18 & drinkage < 19
gen double da19 = drinkage >= 19 & drinkage < 20
gen double da20 = drinkage >= 20 & drinkage < 21
gen double punish = (jail == "yes" | service == "yes") if !(jail == "" & service == "")
gen double log_income = ln(income)
regress fatal_rate beertax, vce(robust)
pex sec10_6_mod1
xtreg fatal_rate beertax, fe vce(cluster st)
pex sec10_6_mod2
xtreg fatal_rate beertax i.year, fe vce(cluster st)
pex sec10_6_mod3
xtreg fatal_rate beertax da18 da19 da20 punish miles unemp log_income i.year, fe vce(cluster st)
pex sec10_6_mod4
test da18 da19 da20
psc sec10_6_F_age r(F)
test log_income unemp
psc sec10_6_F_econ r(F)
xtreg fatal_rate beertax da18 da19 da20 punish miles i.year, fe vce(cluster st)
pex sec10_6_mod5
xtreg fatal_rate beertax drinkage punish miles unemp log_income i.year, fe vce(cluster st)
pex sec10_6_mod6
xtreg fatal_rate beertax da18 da19 da20 punish miles unemp log_income i.year if inlist(year, 1982, 1988), fe vce(cluster st)
pex sec10_6_mod7

parity_close
