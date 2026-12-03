* Facure, Causal Inference in Python, Chapter 11 -- Non-Compliance and
* Instruments (ch11.do).
clear all
do cip_setup.do
parity_open ch11

cipcsv prime_card.csv
regress pv prime_elegible
pex ex11_1
local itt = _b[prime_elegible]
regress pv prime_card
pex ex11_2
regress prime_card prime_elegible
pex ex11_3
local late = `itt'/_b[prime_elegible]
predict double phat
quietly summarize tau
local out true_tau `r(mean)' late `late'
quietly levelsof categ, local(categs)
foreach c of local categs {
    quietly count if categ == "`c'"
    local out `out' share_`c' `=r(N)/_N'
}
foreach c of local categs {
    quietly summarize tau if categ == "`c'"
    local out `out' tau_`c' `r(mean)'
}
pnum ex11_4 `out'

* 2SLS by hand
regress pv phat
pex ex11_5
gen double e_iv = pv - (_b[_cons] + _b[phat]*prime_card)
quietly correlate prime_card prime_elegible, covariance
local compliance = r(cov_12)/r(Var_2)
* numpy std has ddof = 0
quietly summarize e_iv
local sde = r(sd)*sqrt((r(N) - 1)/r(N))
quietly summarize prime_elegible
local sdz = r(sd)*sqrt((r(N) - 1)/r(N))
local se = `sde'/(`compliance'*`sdz'*sqrt(_N))
pnum ex11_6 compliance `compliance' se `se'

* sp.ivreg's default (nonrobust) standard errors use N - K: ivregress ..., small
ivregress 2sls pv (prime_card = prime_elegible), small
pex ex11_7
ivregress 2sls pv (prime_card = prime_elegible credit_score), vce(robust)
pex ex11_8
ivregress 2sls pv income age (prime_card = prime_elegible credit_score), small
pex ex11_9

regress prime_card prime_elegible credit_score income age
local r2 = e(r2)
predict double phat2
preserve
replace prime_card = phat2
regress pv prime_card income age
pex ex11_10
restore

* the matrix version and the book's formula (ddof = 0 everywhere)
quietly ivregress 2sls pv income age (prime_card = prime_elegible credit_score)
local b = _b[prime_card]
gen double e2 = pv - (_b[_cons] + _b[prime_card]*prime_card + _b[income]*income + _b[age]*age)
quietly summarize e2
local v = r(Var)*(r(N) - 1)/r(N)
local sde = sqrt(`v')
* e(V) of ivregress (no small) is sigma2_N * inv(Xhat'Xhat): numpy's var is sigma2_N
local se = _se[prime_card]
quietly regress prime_card income age
predict double tt, resid
quietly summarize tt
local sdt = r(sd)*sqrt((r(N) - 1)/r(N))
local sef = `sde'/(`sdt'*sqrt(_N*`r2'))
pnum ex11_11 b_iv `b' se `se' se_formula `sef'

* fuzzy RDD as IV
cipcsv prime_card_discontinuity.csv
gen double b = balance - 5000
gen byte above = b > 0
regress pv i.above##c.b
pex ex11_12
local itt = _b[1.above]
regress prime_card i.above##c.b
local late = `itt'/_b[1.above]
gen double br = round(balance, 100)
quietly summarize tau if br == 5000 & categ == "complier"
pnum ex11_13 late `late' true r(mean)

parity_close
