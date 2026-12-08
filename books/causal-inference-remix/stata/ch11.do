* Cunningham, Causal Inference: The Remix (2026), Chapter 11 -- Stata reference run.
* The book's Texas synth code (11.1) and texas_allsynth.do (11.3) plus the export
* lines. The book saves every fit to .dta files under ../data/synth; here the
* results are read from e() instead, which holds the same numbers.
* Packages: synth (ssc); allsynth (net install from justinwiltshire.com/s), distinct,
* elasticregress (ssc).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
capture which synth
if _rc ssc install synth, replace
capture which allsynth
if _rc net install allsynth, from(https://justinwiltshire.com/s) replace
foreach p in distinct elasticregress {
    capture which `p'
    if _rc ssc install `p', replace
}
parity_open ch11

* 11.1 Texas prison construction and black male incarceration (estimation 1)
use "$remix/texas.dta", clear
tsset statefip year
synth bmprison ///
      bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988) ///
      alcohol(1990) aidscapita(1990) aidscapita(1991) ///
      income ur poverty black(1990) black(1991) black(1992) ///
      perc1519(1990), ///
      trunit(48) trperiod(1993) unitnames(state) ///
      mspeperiod(1985(1)1993) resultsperiod(1985(1)2000)
psc sec11_1_rmspe e(RMSPE)[1,1]
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    if W[`i', 2] > 0 {
        local u = W[`i', 1]
        psc sec11_1_w_`u' W[`i', 2]
    }
}
matrix YT = e(Y_treated)
matrix YS = e(Y_synthetic)
forvalues i = 1/16 {
    local y = 1984 + `i'
    psc sec11_1_gap_`y' YT[`i', 1] - YS[`i', 1]
}

* 11.1 Placebo inference: the post/pre RMSPE ratio of every state (inference 1-3)
* As in the book, "pre" is 1985-1993 and "post" 1994-2000.
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 45 46 47 48 49 51 53 55
tempname R
matrix `R' = J(46, 2, .)
local j = 0
foreach i of local statelist {
    local ++j
    quietly synth bmprison bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988) ///
        alcohol(1990) aidscapita(1990) aidscapita(1991) income ur poverty ///
        black(1990) black(1991) black(1992) perc1519(1990), ///
        trunit(`i') trperiod(1993) mspeperiod(1985(1)1993) resultsperiod(1985(1)2000)
    matrix YT = e(Y_treated)
    matrix YS = e(Y_synthetic)
    local pre = 0
    local post = 0
    forvalues t = 1/16 {
        local g2 = (YT[`t', 1] - YS[`t', 1])^2
        if `t' <= 9 local pre = `pre' + `g2'
        else local post = `post' + `g2'
    }
    matrix `R'[`j', 1] = `i'
    matrix `R'[`j', 2] = sqrt(`post'/7) / sqrt(`pre'/9)
    psc sec11_1_ratio_`i' `R'[`j', 2]
    if `i' == 48 psc sec11_1_rmspe_tx sqrt(`pre'/9)
}
preserve
clear
svmat `R', names(c)
rename (c1 c2) (state ratio)
gsort -ratio
gen rank = _n
gen p = rank/46
list state ratio rank p if state == 48
su ratio if state == 48
psc sec11_1_ratio_tx r(mean)
su p if state == 48
psc sec11_1_p r(mean)
restore

* 11.3 Smoking and prisons (texas_allsynth.do). Only the classic synthetic
* control of each fit is exported (weights and gaps); the ridge bias correction
* has no StatsPAI counterpart. The figure options are left out.
* allsynth_export <id> <keep file>: the classic weights from e(W_weights) and the
* classic gaps from the keep() file, _Y_treated - _Y_synthetic (doubles). The gaps
* are not taken from e(Y_synthetic): allsynth builds that series from the rounded
* weights before dividing them by their sum, while the keep() file (the book's
* figures) and e(W_weights) use the weights divided by their sum.
capture program drop allsynth_export
program define allsynth_export
    args id keep
    matrix W = e(W_weights)
    forvalues i = 1/`=rowsof(W)' {
        if W[`i', 2] > 0 {
            local u = W[`i', 1]
            psc `id'_w_`u' W[`i', 2]
        }
    }
    preserve
    use `"`keep'"', clear
    keep if !missing(_time)
    forvalues i = 1/`=_N' {
        local y = _time[`i']
        psc `id'_gap_`y' _Y_treated[`i'] - _Y_synthetic[`i']
    }
    restore
end

use "$remix/synth_smoking.dta", clear
tsset state year
tempfile allsynth_smoking
allsynth cigsale ///
    cigsale(1992) cigsale(1991) cigsale(1990) cigsale(1989) ///
    cigsale(1988) cigsale(1987) cigsale(1986) cigsale(1985) ///
    cigsale(1984) cigsale(1983) cigsale(1982) cigsale(1981) ///
    cigsale(1980) cigsale(1979) cigsale(1978) cigsale(1977) ///
    cigsale(1976) cigsale(1975) cigsale(1974) cigsale(1973) ///
    cigsale(1972) cigsale(1971) cigsale(1970), ///
    trunit(3) trperiod(1988) ///
    bcorrect(merge ridge) ///
    keep(`allsynth_smoking', replace)
allsynth_export sec11_3_smoking `allsynth_smoking'

use "$remix/texas.dta", clear
tsset statefip year
tempfile allsynth_bmprate
allsynth bmprison ///
    bmprison(1992) bmprison(1991) bmprison(1990) bmprison(1989) ///
    bmprison(1988) bmprison(1987) bmprison(1986) bmprison(1985), ///
    trunit(48) trperiod(1993) ///
    bcorrect(merge ridge) ///
    keep(`allsynth_bmprate', replace)
allsynth_export sec11_3_texas `allsynth_bmprate'

parity_close
