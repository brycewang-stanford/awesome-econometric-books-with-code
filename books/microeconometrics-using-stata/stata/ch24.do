* Microeconometrics Using Stata (2nd ed.), Chapter 24: treatment evaluation --
* Stata reference run of mus224treat.do. The psmatch pscore tables,
* tebalance, poparms, the multivalued-treatment examples, quantile treatment
* effects and graphs are left out.
clear all
do mus_setup.do
parity_open ch24

* 24.2  Power for a two-sample comparison of means
power twomeans 21 24, sd(6) n(100)
psc sec24_2_power r(power)
power twomeans 21 24, sd(6) power(.9)
psc sec24_2_n r(N)

* 24.4  The Oregon Health Insurance Experiment
use "$mus/mus224ohiesmallrecode", clear
global outcomes oop dowe ervisits
global y oop
global hh dhhsize2 dhhsize3
global wave dlotdraw* dsurvdraw*
global zlist $hh $wave
global xlist dsmoke hhinc deduc2-deduc4 demploy2-demploy4
psum sec24_4_summ oop dowe ervisits lottery medicaid dhhsize2 dhhsize3
regress lottery $zlist, vce(cluster household_id)
pex sec24_4_first
ttest $y, by(lottery) unequal
psc sec24_4_ttest r(t)
regress $y lottery, vce(robust)
pkeep sec24_4_diff_rob lottery _cons
regress $y lottery, vce(cluster household_id)
pkeep sec24_4_diff_clu lottery _cons
regress $y lottery $zlist, vce(cluster household_id)
pkeep sec24_4_zlist lottery
regress $y lottery $xlist, vce(cluster household_id)
pkeep sec24_4_xlist lottery
regress $y lottery $zlist $xlist, vce(cluster household_id)
pkeep sec24_4_both lottery
testparm $zlist
psc sec24_4_testz r(F)
testparm $xlist
psc sec24_4_testx r(F)

* teffects: regression adjustment, IPW, AIPW, IPWRA
teffects ra ($y $xlist $zlist) (lottery), nolog
pate sec24_6_ra
teffects ra ($y $xlist $zlist) (lottery), pomeans nolog
matrix b = e(b)
matrix V = e(V)
psc sec24_6_po0 b[1,1]
psc sec24_6_po0_se sqrt(V[1,1])
teffects ra ($y $xlist $zlist) (lottery), atet nolog
pate sec24_6_ra_att
teffects ipw ($y) (lottery $zlist), nolog vce(cluster household_id)
pate sec24_6_ipw nopom
qui logit lottery $zlist, vce(cluster household_id)
predict double lothat
psum sec24_6_lothat lothat
teffects aipw ($y $xlist) (lottery $zlist), nolog
pate sec24_6_aipw nopom
teffects ipwra ($y $xlist $zlist) (lottery $zlist), nolog
pate sec24_6_ipwra nopom
teffects psmatch ($y) (lottery $zlist)
pate sec24_6_psmatch nopom
generate dhhbig = dhhsize2 + dhhsize3
teffects nnmatch ($y $wave) (lottery), ematch(dhhbig) metric(mahalanobis)
pate sec24_6_nnm_mahal nopom
teffects nnmatch ($y $zlist) (lottery), ematch(female_list) metric(euclidean)
pate sec24_6_nnm_euclid nopom

parity_close
