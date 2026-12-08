* Guo and Fraser, Propensity Score Analysis, Chapter 3 (Sections 3.3-3.4).
* The book's -nnmatch- (st0072) is replaced by -teffects nnmatch-, metric(ivariance).
clear all
do gf_setup.do
parity_open ch03

forvalues k = 1/5 {
    infile y x ww e using "$psa/ch3/sim1_`k'.dat", clear
    regress y ww x
    pex ex3_3_ols_s`k'
    foreach m in 1 4 {
        teffects nnmatch (y x) (ww), atet nneighbor(`m') metric(ivariance)
        peff ex3_3_nn`m'_s`k' ATT
    }
}

* 3.4 stratification (x is stored as float, as -infile- does by default)
local c3 -.5668396 .1633002 .7592185
local c4 -.4711682 .152444 .7611892
local c5 -.502991 .1312795 .7570792
forvalues k = 1/5 {
    infile y x ww e using "$psa/ch3/sim1_`k'.dat", clear
    if `k' <= 2 gen xx = x
    else {
        tokenize `c`k''
        gen xx=0
        replace xx=1 if x < `1'
        replace xx=2 if x > `1' & x < `2'
        replace xx=3 if x > `2' & x < `3'
        replace xx=4 if x > `3'
    }
    levelsof xx, local(gs)
    foreach g of local gs {
        quietly tab ww if xx == `g'
        if r(r) == 2 pttest ex3_4_strat_s`k' y ww _`g' if xx == `g'
    }
}
parity_close
