* Molak, Causal Inference and Discovery in Python, Chapter 10 (ch10.do).
clear all
do cd_setup.do
parity_open ch10

import delimited using "$sim/ch10_hillstrom.csv", clear asdouble
local X recency history mens womens newbie zip_code__rural zip_code__surburban channel__multichannel channel__phone

* 10.1 descriptive statistics
summarize visit
scalar pv = r(mean)
summarize conversion
scalar pc = r(mean)
forvalues k = 0/2 {
    count if treatment == `k'
    scalar sh`k' = r(N)/_N
}
summarize spend if treatment == 1
scalar v1 = r(Var)
count if spend > 0 & treatment > 0
pnum ex10_1 p_visit pv p_conversion pc share0 sh0 share1 sh1 share2 sh2 var_spend1 v1 conversions r(N)

* 10.2 mean spend by arm, robust SEs
regress spend i.treatment, vce(robust)
pest ex10_2a _b[1.treatment] _se[1.treatment]
pest ex10_2b _b[2.treatment] _se[2.treatment]

* 10.3-10.4 regression adjustment and AIPW, each e-mail against none
foreach k in 1 2 {
    local other = 3 - `k'
    capture drop tk
    gen byte tk = treatment > 0 if treatment != `other'
    teffects ra (spend `X') (tk) if treatment != `other'
    pest ex10_3_arm`k' _b[ATE:r1vs0.tk] _se[ATE:r1vs0.tk]
    teffects aipw (spend `X') (tk `X') if treatment != `other'
    pest ex10_4_arm`k' _b[ATE:r1vs0.tk] _se[ATE:r1vs0.tk]
}

parity_close
