* Wooldridge, Introductory Econometrics (7e), Chapter 14 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch14.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch14

* Example 14.1
bcuse jtrain, clear nodesc
xtset fcode year
xtreg lscrap d88 d89 grant grant_1, fe
pex ex14_1
xtreg lscrap d88 d89 grant, fe
pex ex14_1_nolag

* Example 14.3: unbalanced panel, controlling for firm size
xtreg lscrap d88 d89 grant grant_1 lsales lemploy, fe
pex ex14_3

* Example 14.2
bcuse wagepan, clear nodesc
xtset nr year
forvalues k = 1/7 {
    gen d8`k'educ = d8`k' * educ
}
xtreg lwage married union d81-d87 d81educ-d87educ, fe
pex ex14_2
testparm d81educ-d87educ
psc ex14_2_ftest r(F)

* Example 14.4: pooled OLS, RE, FE
regress lwage educ black hisp exper expersq married union d81-d87
pex ex14_4_pooled
xtreg lwage educ black hisp exper expersq married union d81-d87, re
pex ex14_4_re
estimates store re
xtreg lwage expersq married union d81-d87, fe
pex ex14_4_fe
estimates store fe
hausman fe re
psc ex14_4_hausman r(chi2)
xtreg lwage expersq married union d81-d87, fe vce(cluster nr)
pex ex14_4_fe_cluster

* Section 14.3: correlated random effects (Mundlak)
foreach v in expersq married union {
    egen mean_`v' = mean(`v'), by(nr)
}
xtreg lwage expersq married union d81-d87 educ black hisp mean_expersq mean_married mean_union, re
pex sec14_3_cre
test mean_expersq mean_married mean_union
psc sec14_3_cre_test r(chi2)

* Section 14.3: airline fares
bcuse airfare, clear nodesc
xtset id year
regress lfare concen ldist ldistsq y98 y99 y00
pex sec14_3_air_pooled
xtreg lfare concen ldist ldistsq y98 y99 y00, re
pex sec14_3_air_re
xtreg lfare concen y98 y99 y00, fe
pex sec14_3_air_fe
egen mean_concen = mean(concen), by(id)
xtreg lfare concen y98 y99 y00 ldist ldistsq mean_concen, re
pex sec14_3_air_cre

parity_close
