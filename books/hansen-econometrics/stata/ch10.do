* Hansen, Econometrics, Chapter 10: resampling methods -- Stata reference run
* of chapter10.do. The bootstrap standard errors and BCa intervals are not
* exported (Stata and NumPy draw different resamples).
clear all
do hansen_setup.do
parity_open ch10

use "$h/cps09mar", clear
gen wage = ln(earnings/(hours*week))
gen experience = age - education - 6
gen exp2 = (experience^2)/100
gen mbf = (race == 2) & (marital <= 2) & (female == 1)
gen mbf12 = (race == 2) & (marital <= 2) & (female == 1) & (experience == 12)

* Table 10.2
reg wage education if mbf12 == 1, vce(hc2)
pex sec10_2_hc2
psc sec10_2_sigma2 e(rss)/e(N)
psc sec10_2_mu exp(16*_b[education] + _b[_cons] + e(rss)/e(N)/2)
reg wage education if mbf12 == 1, vce(jackknife)
pex sec10_2_jack
jackknife s2=(e(rss)/e(N)): reg wage education if mbf12 == 1
pex sec10_2_jack_sigma2
jackknife mu=exp(16*_b[education]+_b[_cons]+e(rss)/e(N)/2): reg wage education if mbf12 == 1
pex sec10_2_jack_mu

* Table 10.3
reg wage education experience exp2 if mbf == 1, vce(hc2)
pex sec10_3_hc2
nlcom -50*_b[experience]/_b[exp2]
pnl sec10_3_delta
jackknife theta=(-50*_b[experience]/_b[exp2]): reg wage education experience exp2 if mbf == 1
pex sec10_3_jack

* Table 10.4
use "$h/DDK2011", clear
egen testscore = std(totalscore)
reg testscore tracking, cluster(schoolid)
pex sec10_4_cluster

parity_close
