* Taddy, Business Data Science (2019), Chapter 1 -- Stata reference run.
* web-browsers.R (mean, regressions, FDR) and lipids.R (FDR on 2.4 million
* p-values). The bootstraps draw random resamples and are not repeated here.
* Run `python bds_data.py` first (downloads the data, writes lipids_p.csv).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch01

* 1.1 sample mean and its variance
import delimited using "$bds/web-browsers.csv", clear asdouble
summarize spend
pnum sec1_1_mean n r(N) mean r(mean) var_mean r(Var)/r(N)

* 1.2 glm(log(spend) ~ broadband + anychildren)
gen double lspend = log(spend)
regress lspend broadband anychildren
pex sec1_2_reg

* 1.3 glm(log(spend) ~ . - id): race and region as factors (alphabetical base)
encode race, gen(racef)
encode region, gen(regionf)
regress lspend i.racef i.regionf anychildren broadband hispanic
pex sec1_3_spendy
matrix T = r(table)
local names : colnames T
preserve
clear
local k = colsof(T)
quietly set obs `k'
gen double p = .
local i 0
forvalues j = 1/`k' {
    local nm : word `j' of `names'
    if "`nm'" == "_cons" | T[4, `j'] == . continue
    local ++i
    quietly replace p = T[4, `j'] in `i'
}
quietly keep in 1/`i'
bh p, q(0.1)
pnum sec1_3_bh discoveries r(k) cutoff r(cut)
restore

* 1.3 lipids: BH cut-offs at FDR 10%, 1% and 0.1%
import delimited using "$bds/csv/lipids_p.csv", clear asdouble
bh p, q(0.1)
local n10 = r(k)
local c10 = r(cut)
bh p, q(0.01)
local n1 = r(k)
local c1 = r(cut)
bh p, q(0.001)
pnum sec1_3_lipids n10 `n10' cut10 `c10' n1 `n1' cut1 `c1' n01 r(k) cut01 r(cut)

parity_close
