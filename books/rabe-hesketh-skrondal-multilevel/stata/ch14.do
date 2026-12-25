* Chapter 14 -- Discrete-time survival (academic promotions, child mortality)
* Reference run for ch14_discrete_time_survival.py; after the book's ch14.do.
do rh_setup
parity_open ch14
use "$ml/promotion", clear

* 14.2.3 Discrete-time hazard by logistic regression on expanded data
expand dur
by id, sort: generate year = _n
generate y = 0
replace y = event if year==dur
logit y i.year
pex sec14_2_logit_year
* 14.2.4 Time-constant covariates
logit y i.year undgrad i.phdmed phdprest
pex sec14_2_logit_cov
* 14.2.5 Time-varying covariates
use "$ml/promotion", clear
reshape long art cit, i(id) j(year)
drop if year>dur
generate y = 0
replace y = event if year==dur
generate prestige = prest1
replace prestige = prest2 if year>=jobtime
logit y i.year undgrad i.phdmed phdprest art cit prestige
pex sec14_2_logit_tv
* 14.2.6 Competing risks
use "$ml/promotion", clear
generate event1 = 0
replace event1 = 1 if dur<jobtime & event==1
generate event2 = 0
replace event2 = 1 if dur>= jobtime
replace dur = jobtime if event2==1
reshape long art cit, i(id) j(year)
drop if year>dur
generate yy = 0
replace yy = 1 if year==dur & event1==1
replace yy = 2 if year==dur & event2==1
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
mlogit yy ib6.year undgrad i.phdmed phdprest art cit prest1, baseoutcome(0) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec14_2_mlogit_1, eq(1)
* no one changed jobs in year 1: that coefficient of equation 2 has no finite estimate
* (this run stops at -16.1, s.e. 590), so every other one is exported
matrix b2 = e(b)
matrix V2 = e(V)
local names : colnames b2
local eqs : coleq b2
forvalues j = 1/`=colsof(b2)' {
    local nm : word `j' of `names'
    local e : word `j' of `eqs'
    if "`e'" != "2" | V2[`j', `j'] == 0 | "`nm'" == "1.year" continue
    file write pfile "sec14_2_mlogit_2,`nm'," %21.0g (b2[1, `j']) "," %21.0g (sqrt(V2[`j', `j'])) _n
}
file write pfile "sec14_2_mlogit_2,_N," %21.0g (e(N)) "," _n
pnum sec14_2_mlogit_ll ll e(ll)

* 14.6 Complementary log-log models: child mortality in Brazil
use "$ml/mortality", clear
egen discrete = cut(time), at(0 1 6 12 24 61) icodes
replace discrete = discrete + 1
expand discrete
by kidid, sort: generate interval = _n
generate y = 0
replace y = death if interval == discrete
cloglog y ibn.interval, noconstant
pex sec14_6_cloglog_base
generate mage2 = mage^2
generate comp12 = 1.nextbirth*4.interval
generate comp24e = 1.nextbirth*5.interval
generate comp24l = 2.nextbirth*5.interval
cloglog y ibn.interval mage mage2 border i.prevbirth i.pdead comp12 comp24e comp24l, noconstant vce(cluster momid)
pex sec14_6_cloglog_cov

* 14.7 Random-intercept cloglog (a constant in place of the first interval dummy)
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
mecloglog y i.interval mage mage2 border i.prevbirth i.pdead comp12 comp24e comp24l || momid:, tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex sec14_7_mecloglog
pnum sec14_7_mecloglog_ll ll e(ll)
nlcom (_b[/var(_cons[momid])])
pmg sec14_7_mecloglog_var

parity_close
