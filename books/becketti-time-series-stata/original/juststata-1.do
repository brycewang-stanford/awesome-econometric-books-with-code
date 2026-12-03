set more off
capture log close
log using juststata-1, replace
/*
	Action first, explanation later
*/
clear
sysuse auto
describe
list make price mpg foreign in 1/5
summarize
tabulate foreign
table foreign, contents(mean mpg) row
ttest mpg, by(foreign)
table foreign, contents(mean mpg sd mpg) row
ttest mpg, by(foreign) unequal
scatter mpg weight, by(foreign)
graph export JUSTSTATA_mpg.eps, replace
log close
