* The Effect (2e), Chapter 16: fixed effects -- Stata reference run of the
* chapter's code. Needs reghdfe and ftools.
clear all
do effect_setup.do
parity_open ch16

use "$fx/gapminder.dta", clear
generate logGDPpercap = log(gdppercap)
by country, sort: egen lifeexp_mean = mean(lifeexp)
by country, sort: egen logGDPpercap_mean = mean(logGDPpercap)
generate lifeexp_within = lifeexp - lifeexp_mean
generate logGDPpercap_within = logGDPpercap - logGDPpercap_mean
regress lifeexp_within logGDPpercap_within
pex ex16_1_within

use "$fx/gapminder.dta", clear
generate logGDPpercap = log(gdppercap)
encode country, g(country_number)
regress lifeexp logGDPpercap i.country_number
pkeep ex16_2_lsdv logGDPpercap

reghdfe lifeexp logGDPpercap, a(country year)
pex ex16_3_twoway
psc ex16_3_r2within e(r2_within)

reghdfe lifeexp logGDPpercap, a(country) vce(cluster country)
pex ex16_4_cluster
parity_close
