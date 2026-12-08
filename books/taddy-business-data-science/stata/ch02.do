* Taddy, Business Data Science (2019), Chapter 2 -- Stata reference run.
* oj.R, spam.R, ozone.R, timespace.R, pickup.R, stocks.R. Run
* ch02_regression.py first: it writes the spam leave-out draw and the
* monthly CAPM returns to $bds/csv.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch02

* 2.1 orange juice
import delimited using "$bds/oj.csv", clear asdouble
gen double lsales = log(sales)
gen double lp = log(price)
gen double mm = brand == "minute.maid"
gen double trop = brand == "tropicana"
foreach b in mm trop {
    gen double lp_`b' = lp*`b'
    gen double `b'_feat = `b'*feat
    gen double lp_`b'_feat = lp*`b'*feat
}
gen double lp_feat = lp*feat
regress lsales lp mm trop
pex sec2_1_reg
pnum sec2_1_predict trop _b[_cons]+_b[lp]*ln(4)+_b[trop] mm _b[_cons]+_b[lp]*ln(4)+_b[mm] dom _b[_cons]+_b[lp]*ln(4)
regress lsales lp mm trop lp_mm lp_trop
pex sec2_1_interact
regress lsales lp mm trop feat lp_mm lp_trop lp_feat mm_feat trop_feat lp_mm_feat lp_trop_feat
pex sec2_1_3way
psc sec2_1_r2 e(r2)
pnum sec2_1_elast dom _b[lp] mm _b[lp]+_b[lp_mm] trop _b[lp]+_b[lp_trop] dom_feat _b[lp]+_b[lp_feat] mm_feat _b[lp]+_b[lp_mm]+_b[lp_feat]+_b[lp_mm_feat] trop_feat _b[lp]+_b[lp_trop]+_b[lp_feat]+_b[lp_trop_feat]

* 2.2 spam: logit on all 57 covariates
import delimited using "$bds/spam.csv", clear asdouble
gen long row = _n
logit spam word_make-capital_run_length_total
pex sec2_2_spam
predict double xb, xb
predict double pr, pr
pnum sec2_2_predict xb1 xb[1] xb4000 xb[4000] p1 pr[1] p4000 pr[4000]
drop xb pr
* out of sample: the 1,000 e-mails drawn by ch02_regression.py
preserve
import delimited using "$bds/csv/spam_leaveout.csv", clear
gen long row = _n
tempfile lo
save `lo'
restore
merge 1:1 row using `lo', nogenerate
logit spam word_make-capital_run_length_total if leaveout == 0
local r2in = e(r2_p)
predict double eta if leaveout == 1, xb
* the deviance from the index: log(1 + exp(-eta)) does not round p to 0 or 1
gen double dev = 2*(spam*(max(-eta,0) + log1p(exp(-abs(eta)))) + (1-spam)*(max(eta,0) + log1p(exp(-abs(eta))))) if leaveout == 1
summarize spam if leaveout == 1
local ybar = r(mean)
gen double dev0 = -2*(spam*ln(`ybar') + (1-spam)*ln(1-`ybar')) if leaveout == 1
summarize dev
local D = r(sum)
summarize dev0
local D0 = r(sum)
pnum sec2_2_oos D `D' D0 `D0' r2_oos 1-`D'/`D0' r2_in `r2in'

* 2.3 ozone: classical and HC3 standard errors
import delimited using "$bds/csv/airquality.csv", clear asdouble
rename solarr solar_r
regress ozone solar_r wind temp month day
pex sec2_3_ozone
regress ozone solar_r wind temp month day, vce(hc3)
pex sec2_3_ozone_hc3

* 2.4 airline passengers: trend + month, then with the lagged log count
import delimited using "$bds/airline.csv", clear asdouble
gen double lpass = log(passengers)
summarize year, meanonly
gen double time = (year - r(min))*12 + month
tsset time
regress lpass i.month time
pex sec2_4_air
predict double e1, resid
ac e1, lags(20) generate(ac_e1) nograph
local args
forvalues k = 1/20 {
    local args `args' ac`k' ac_e1[`k']
}
pnum sec2_4_air_acf `args'
regress lpass i.month time L.lpass
pex sec2_4_air_ar
predict double e2, resid
ac e2, lags(20) generate(ac_e2) nograph
local args
forvalues k = 1/20 {
    local args `args' ac`k' ac_e2[`k']
}
pnum sec2_4_air_ar_acf `args'

* 2.4 Dow Jones: AR(1) of the level and of the returns
import delimited using "$bds/dja.csv", clear asdouble
gen t = _n
tsset t
regress dja L.dja
pex sec2_4_dja
gen double r = (dja - L.dja)/L.dja
regress r L.r
pex sec2_4_returns

* pickup trucks
import delimited using "$bds/pickup.csv", clear asdouble
gen double lprice = log(price)
encode make, gen(makef)
regress lprice i.makef miles year
pex sec2_5_pickup
gen double ford = make == "Ford"
gen double gmc = make == "GMC"
gen double miles_ford = miles*ford
gen double miles_gmc = miles*gmc
regress lprice year miles ford gmc miles_ford miles_gmc
pex sec2_5_pickup_int

* CAPM: one regression per big stock (monthly excess returns from ch02_regression.py)
import delimited using "$bds/csv/capm.csv", clear asdouble case(preserve)
foreach t in AAPL GOOGL MSFT FB AMZN JNJ XOM JPM WMT WFC V BAC PG T GE ORCL CVX DIS BA AMGN CSCO IBM PFE KO PEP {
    regress `t' mkt
    pex sec2_6_capm_`t'
}

parity_close
