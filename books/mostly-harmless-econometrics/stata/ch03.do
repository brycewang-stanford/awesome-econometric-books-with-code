* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 3 --
* Stata reference run. Figures 3.1.2-3.1.3 from the Angrist-Krueger (1991)
* census extract; Tables 3.3.2-3.3.3 from the MHE Data Archive's
* Dehejia-Wahba.do (the LaTeX table writer is replaced by pex/psc exports).
* Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch03

* Figure 3.1.2  Raw data and the CEF of average log weekly wages given
*               schooling: men born 1930-39 in the 1980 census
infile double(lwklywge educ yob qob pob) using "$mhe/asciiqob.txt", clear
reg lwklywge educ
pex ex3_1_2_ols
preserve
collapse (mean) lwklywge (count) n = lwklywge, by(educ)
psc ex3_1_2_ncells _N
forvalues e = 0/20 {
    sum lwklywge if educ == `e'
    if r(N) psc ex3_1_2_cef_`e' r(mean)
}
restore

* Figure 3.1.3  Regression threads the CEF: the regression on the grouped
*               data (weighted by cell size) gives the micro coefficient
reg lwklywge educ
pex ex3_1_3_micro
reg lwklywge educ, robust
pex ex3_1_3_micro_rob
gen count = 1 if e(sample)
collapse (sum) count (mean) lwklywge, by(educ)
reg lwklywge educ [aweight = count]
pex ex3_1_3_grouped
reg lwklywge educ [aweight = count], robust
pex ex3_1_3_grouped_rob

* Table 3.3.2  Covariate means in the NSW and observational control samples
local summary_var "age ed black hisp nodeg married re74 re75"
local pscore_var "age age2 ed black hisp married nodeg re74 re75"
use "$mhe/nswre74", clear
foreach v of local summary_var {
    sum `v' if treat == 1
    psc ex3_3_2_nswt_`v' r(mean)
    sum `v' if treat == 0
    psc ex3_3_2_nswc_`v' r(mean)
}
foreach s in cps1 cps3 {
    use "$mhe/`s're74", clear
    foreach v of local summary_var {
        sum `v' if treat == 0
        psc ex3_3_2_`s'_`v' r(mean)
    }
    probit treat `pscore_var'
    pex ex3_3_2_`s'_probit
    predict p_score, pr
    keep if p_score > 0.1 & p_score < 0.9
    count if treat == 0
    psc ex3_3_2_`s'ps_n r(N)
    foreach v of local summary_var {
        sum `v' if treat == 0
        psc ex3_3_2_`s'ps_`v' r(mean)
    }
}

* Table 3.3.3  Regression estimates of NSW training effects using alternate
*              controls (Dehejia-Wahba.do)
local spec1 ""
local spec2 "age age2 ed black hisp nodeg"
local spec3 "re75"
local spec4 "re75 age age2 ed black hisp nodeg"
local spec5 "re74 re75 age age2 ed black hisp nodeg"
local spec2a "age age2 ed black hisp nodeg married"
local spec4a "re75 age age2 ed black hisp nodeg married"
local spec5a "re74 re75 age age2 ed black hisp nodeg married"

* full samples
foreach set in nswre74 cps1re74 cps3re74 {
    use "$mhe/`set'", clear
    local s = substr("`set'", 1, 4)
    forvalues t = 1/5 {
        reg re78 treat `spec`t''
        pex ex3_3_3_`s'_`t'
        if `t' == 2 | `t' == 4 | `t' == 5 {
            reg re78 treat `spec`t'a'
            pex ex3_3_3_`s'_`t'a
        }
    }
}

* propensity-score screened samples: probit of treatment, keep 0.1 < p < 0.9
foreach set in cps1re74 cps3re74 {
    use "$mhe/`set'", clear
    local s = substr("`set'", 1, 4)
    forvalues t = 2/5 {
        foreach a in "" "a" {
            if "`a'" == "a" & !inlist(`t', 2, 4, 5) continue
            probit treat `spec`t'`a''
            preserve
            predict pscore, pr
            keep if pscore > .1 & pscore < .9
            count if treat == 1
            psc ex3_3_3_`s'ps_`t'`a'_n1 r(N)
            count if treat == 0
            psc ex3_3_3_`s'ps_`t'`a'_n0 r(N)
            * the do-file reports "no obs." when the screen leaves nobody
            if _N > 0 {
                reg re78 treat `spec`t'`a''
                psc ex3_3_3_`s'ps_`t'`a'_b _b[treat]
                psc ex3_3_3_`s'ps_`t'`a'_se _se[treat]
            }
            restore
        }
    }
}

parity_close
