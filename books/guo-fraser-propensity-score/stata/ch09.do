* Guo and Fraser, Propensity Score Analysis, Chapter 9 (Section 9.4).
* Needs psmatch2 (SSC). The bootstrap resamples are drawn by python psa_data.py
* (<cache>/boot/ch9_*.csv): each column is how often each row is drawn.
clear all
do gf_setup.do
parity_open ch09

capture program drop llrboot
program define llrboot
    * llrboot <id> <treat> <outcome> <bw> [<trim>]: ATT and the SD of the ATT over the resamples f1-f50
    args id treat y bw trim
    if "`trim'" != "" local trim trim(`trim')
    quietly psmatch2 `treat', outcome(`y') pscore(logit) llr bw(`bw') `trim'
    local att = r(att)
    tempname m
    matrix `m' = J(50, 1, .)
    forvalues r = 1/50 {
        preserve
        quietly drop if f`r' == 0
        quietly expand f`r'
        quietly psmatch2 `treat', outcome(`y') pscore(logit) llr bw(`bw') `trim'
        matrix `m'[`r', 1] = r(att)
        restore
    }
    preserve
    clear
    quietly svmat double `m', names(a)
    quietly summarize a1
    local se = r(sd)
    restore
    file write pfile "`id',`y'," %21.0g (`att') "," %21.0g (`se') _n
end

* 9.4.1
import delimited using "$psa/boot/ch9_1.csv", clear
gen long row = _n
tempfile b1
save `b1'
use "$psa/ch9/ch9data1", clear
gen long row = _n
merge 1:1 row using `b1', nogenerate
logit aodserv married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam chdage2 chdage3 cgrage1 cgrage2 cgrage3 cra47a mental arrest psh17a sexual provide supervis other ra cidi cgneed
pex sec9_4_1_logit
predict double p
gen double logit=log((1-p)/p)
gen extern=bc3_ept-pbc_ept
gen intern=bc3_ipt-pbc_ipt
gen total=bc3_tpt-pbc_tpt
foreach bw in 06 01 05 8 {
    foreach y in extern intern total {
        llrboot sec9_4_1_bw`bw' aodserv `y' .`bw'
    }
}
foreach k in 2 5 10 {
    foreach y in extern intern total {
        llrboot sec9_4_1_trim`k' aodserv `y' .06 `k'
    }
}

* 9.4.2
import delimited using "$psa/boot/ch9_2.csv", clear
gen long row = _n
tempfile b2
save `b2'
use "$psa/ch9/cds_pcss97", clear
gen long row = _n
merge 1:1 row using `b2', nogenerate
logit kuse male black age97 pcged97 mratio96 pcg_adc
pex sec9_4_2_logit
predict double p
gen double logit=log((1-p)/p)
llrboot sec9_4_2_llr kuse pcss97 .06
parity_close
