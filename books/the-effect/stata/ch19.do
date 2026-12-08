* The Effect (2e), Chapter 19: instrumental variables -- Stata reference run
* of the chapter's code. The village dummies are listed first, as in the
* Python formula; endoglast.ado moves the instrumented variable last.
clear all
do effect_setup.do
parity_open ch19

use "$fx/social_insure.dta", clear
encode village, g(villid)
ivregress 2sls takeup_survey (pre_takeup_rate = default) i.villid male age agpop ///
    ricearea_2010 literacy intensive risk_averse disaster_prob, cluster(address) first
* StatsPAI 1.48.0 lists the endogenous regressors first, as Stata does: no endoglast
pex ex19_1_iv
* the first stage shown by the first option
regress pre_takeup_rate i.villid male age agpop ricearea_2010 literacy intensive ///
    risk_averse disaster_prob default, vce(cluster address)
pkeep ex19_2_firststage male age agpop ricearea_2010 literacy intensive risk_averse disaster_prob default _cons
qui ivregress 2sls takeup_survey (pre_takeup_rate = default) i.villid male age agpop ///
    ricearea_2010 literacy intensive risk_averse disaster_prob, cluster(address)
estat firststage, forcenonrobust
psc ex19_3_fs_F r(singleresults)[1,4]
parity_close
