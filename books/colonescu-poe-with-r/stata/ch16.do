* Colonescu, Principles of Econometrics with R, Chapter 16 (ch16.do).
clear all
do rp_setup.do
parity_open ch16

* 16.3 transport probit
use "$rp/transport.dta", clear
probit auto dtime
pex sec16_3_probit
margins, dydx(dtime) at(dtime=2)
pmg sec16_3_dpdx2
margins, at(dtime=3)
pmg sec16_3_p3
margins, dydx(dtime)
pmg sec16_3_ame

* 16.4 coke: logit, LPM, probit, prediction table, Wald tests
use "$rp/coke.dta", clear
logit coke pratio disp_coke disp_pepsi
pex sec16_4_logit
predict phat, pr
count if coke == 0 & phat < .5
local n00 = r(N)
count if coke == 0 & phat >= .5
local n01 = r(N)
count if coke == 1 & phat < .5
local n10 = r(N)
count if coke == 1 & phat >= .5
local n11 = r(N)
pnum sec16_4_table true0_pred0 `n00' true0_pred1 `n01' true1_pred0 `n10' true1_pred1 `n11'
test disp_coke + disp_pepsi = 0
psc sec16_4_wald1 r(chi2)
test disp_coke disp_pepsi
psc sec16_4_wald2 r(chi2)
regress coke pratio disp_coke disp_pepsi
pex sec16_4_lpm
probit coke pratio disp_coke disp_pepsi
pex sec16_4_probit

* 16.5 multinomial logit, base outcome 1
use "$rp/nels_small.dta", clear
mlogit psechoice grades, baseoutcome(1)
foreach k in 2 3 {
    file write pfile "sec16_5_mlogit,o`k'_grades," %21.0g (_b[`k':grades]) "," %21.0g (_se[`k':grades]) _n
    file write pfile "sec16_5_mlogit,o`k'_cons," %21.0g (_b[`k':_cons]) "," %21.0g (_se[`k':_cons]) _n
}
file write pfile "sec16_5_mlogit,_N," %21.0g (e(N)) "," _n
* the median and R's type-7 5th percentile of grades
quietly summarize grades, detail
local med = r(p50)
sort grades
local h = (_N - 1)*0.05 + 1
local lo = floor(`h')
local q05 = grades[`lo'] + (`h' - `lo')*(grades[`lo' + 1] - grades[`lo'])
forvalues k = 1/3 {
    margins, at(grades=(`med' `q05')) predict(outcome(`k'))
    pmg sec16_5_pr`k'
}

* 16.7 ordered probit (16.6 follows: it changes the data)
oprobit psechoice grades
pall sec16_7_oprobit
quietly summarize grades
local mean = r(mean)
forvalues k = 1/3 {
    margins, at(grades=(`mean' `q05')) predict(outcome(`k'))
    pmg sec16_7_pr`k'
    margins, dydx(grades) at(grades=(`mean' `q05')) predict(outcome(`k'))
    pmg sec16_7_me`k'
}

* 16.6 conditional logit: Pepsi (1), 7-Up (2), Coke (3, base)
use "$rp/cola.dta", clear
bysort id: gen alt = _n
gen d1 = alt == 1
gen d2 = alt == 2
clogit choice price d1 d2, group(id)
pex sec16_6_clogit
local den (exp(_b[d1]+_b[price]*1)+exp(_b[d2]+_b[price]*1.25)+exp(_b[price]*1.10))
nlcom (exp(_b[d1]+_b[price]*1)/`den') (exp(_b[d2]+_b[price]*1.25)/`den') (exp(_b[price]*1.10)/`den')
pnl sec16_6_probs

* 16.8 Poisson and the AER overdispersion test
use "$rp/olympics.dta", clear
gen lpop = ln(pop)
gen lgdp = ln(gdp)
poisson medaltot lpop lgdp
pex sec16_8_poisson
predict mu if e(sample), n
gen aux = ((medaltot - mu)^2 - medaltot)/mu
quietly summarize aux
scalar z = sqrt(r(N))*r(mean)/r(sd)
pnum sec16_8_disp z z p normal(-z) dispersion 1+r(mean)

* 16.9 tobit
use "$rp/mroz.dta", clear
tobit hours educ exper age kidsl6, ll(0)
pex sec16_9_tobit
scalar sig = sqrt(_b[/var(e.hours)])
scalar xb = _b[_cons] + _b[educ]*12.29 + _b[exper]*10.63 + _b[age]*42.54 + _b[kidsl6]
pnum sec16_9_scale sighat sig dhours_deduc _b[educ]*normal(xb/sig)

* 16.10 Heckit by maximum likelihood
gen kids = kids618 + kidsl6
gen lwage = ln(wage) if wage > 0
heckman lwage educ exper, select(lfp = age educ kids mtr)
pall sec16_10_heckit
pnum sec16_10_rho_sigma r1 e(rho) sighat e(sigma)

parity_close
