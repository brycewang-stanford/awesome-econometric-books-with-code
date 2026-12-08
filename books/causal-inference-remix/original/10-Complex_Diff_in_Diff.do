* ---- Triple Differences Event Study Regression Specification
gen     married_women = 0
replace married_women = 1 if worker==2

gen     treated3=0
replace treated3=1 if experimental==1 & married_women==1

reg earnings experimental##married_women year##experimental year##married_women treated3##ib2014.year, cluster(state)

coefplot, keep(1.treated3#*) omitted baselevels cirecast(rcap) ///
    rename(1.treated3#([0-9]+).year = \1, regex) at(_coef) ///
    yline(0, lp(solid)) yline(-5000, lp(dot)) xline(2014.5, lpattern(dash)) ///
    xlab(2010(1)2019)

* ---- Implementing CS with Code
* load the baker dataset
use https://github.com/scunning1975/mixtape/raw/master/baker.dta, clear

* Install packages
net install csdid2, from("https://friosavila.github.io/stpackages")
ssc install csdid, replace
ssc install drdid, replace

csdid2 y, ivar(id) time(year) gvar(treat_date) notyet method(stdipw) long2 cluster(state)
estat attgt, wboot  // list all group-time ATT(g,t) with wild bootstrap
estat simple, wboot     // simple average over all ATT(g,t)
estat group, wboot  // averaging the group-averaged ATT(g)
estat calendar, wboot   // calendar time average, ATT(t), over all group-time ATT(g,t)
estat event, wboot  // relative event time average, ATT(l), over all ATT(g,t)
estat plot      // plot the last aggregation (e.g., event)

* ---- Short Gaps and Long Differences in Event Study Coefficients
csdid2 y, ivar(id) time(year) gvar(treat_date) notyet method(stdipw) long2 cluster(state)
