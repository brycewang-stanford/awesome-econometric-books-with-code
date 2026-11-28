* Cunningham, Causal Inference: The Mixtape (2021), Chapter 10 -- Stata reference run.
* The book's code (synth_1.do ... synth_7.do, texas_synth.do) plus the export
* lines. The book saves every fit to .dta files under ../data/synth; here the results are
* read from e() instead, which holds the same numbers.
* Packages: synth (ssc install synth).
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
capture which synth
if _rc ssc install synth, replace
parity_open ch10

* 10.1 Texas prison expansion and black male incarceration (synth_1.do)
use "$mixtape/texas.dta", clear
tsset statefip year
synth bmprison ///
      bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988) ///
      alcohol(1990) aidscapita(1990) aidscapita(1991) ///
      income ur poverty black(1990) black(1991) black(1992) ///
      perc1519(1990), ///
      trunit(48) trperiod(1993) unitnames(state) ///
      mspeperiod(1985(1)1993) resultsperiod(1985(1)2000)
psc ex10_1_rmspe e(RMSPE)[1,1]
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    if W[`i', 2] > 0 {
        local u = W[`i', 1]
        psc ex10_1_w_`u' W[`i', 2]
    }
}
matrix YT = e(Y_treated)
matrix YS = e(Y_synthetic)
forvalues i = 1/16 {
    local y = 1984 + `i'
    psc ex10_1_gap_`y' YT[`i', 1] - YS[`i', 1]
}

* 10.2 Placebo inference: the post/pre RMSPE ratio of every state (synth_3.do ... synth_6.do;
* synth_7.do draws the placebo gaps, a figure only)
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
    psc ex10_2_ratio_`i' `R'[`j', 2]
    if `i' == 48 psc ex10_2_rmspe_tx sqrt(`pre'/9)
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
psc ex10_2_ratio_tx r(mean)
su p if state == 48
psc ex10_2_p r(mean)
restore

parity_close
