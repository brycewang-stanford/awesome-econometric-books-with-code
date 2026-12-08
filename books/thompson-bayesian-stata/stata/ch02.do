* Thompson, Bayesian Analysis with Stata, Chapter 2 (ch02.do).
clear all
do bas_setup.do
parity_open ch02

* 2.2 discrete prior x likelihood on a grid
range theta 0 1 1000
gen double Prior = 5*inrange(theta,0.3,0.5)
gen double LogL = 5*log(theta)+5*log(1-theta)
gen double lp = LogL + log(Prior)
quietly summarize lp
gen double w = exp(lp - r(max))
quietly replace w = 0 if missing(w)
quietly summarize w
quietly replace w = w/r(sum)
gen double wt = w*theta
quietly summarize wt
local m = r(sum)
gen double wv = w*(theta-`m')^2
quietly summarize wv
pnum sec2_2_post mean `m' sd sqrt(r(sum))

* 2.4 regression
use "$bas/swiss.dta", clear
drop if missing(sbp,age)
regress sbp age
pex sec2_4_ols

capture program drop gridpost
program define gridpost
    * gridpost <id> <from> <to> <prior mean> <prior sd> [if]: posterior of beta on a grid,
    * alpha = 100 and sigma = 20 fixed (the book's logpost)
    syntax anything [if]
    tokenize `anything'
    local id `1'
    marksample touse
    tempname pf
    tempfile g
    postfile `pf' double(beta logp) using `g'
    forvalues i = `2'/`3' {
        local b = `i'/1000
        tempvar z
        quietly gen double `z' = lnnormalden(sbp, 100+`b'*age, 20) if `touse'
        quietly summarize `z', meanonly
        post `pf' (`b') (r(sum) + lnnormalden(`b', `4', `5'))
        drop `z'
    }
    postclose `pf'
    preserve
    use `g', clear
    quietly summarize logp
    gen double w = exp(logp - r(max))
    quietly summarize w
    quietly replace w = w/r(sum)
    gen double wb = w*beta
    quietly summarize wb
    local m = r(sum)
    gen double wv = w*(beta-`m')^2
    quietly summarize wv
    pnum `id' mean `m' sd sqrt(r(sum))
    restore
end

gridpost sec2_4_grid 400 800 0.55 0.3

bayes, prior({sbp:_cons}, normal(105,100)) prior({sbp:age}, normal(0.55,0.09)) ///
    prior({sigma2}, igamma(0.01,0.01)) rseed(20414) mcmcsize(20000) burnin(5000): regress sbp age
pmcmc sec2_4_bayes

* 2.5 non-hierarchical and hierarchical prior, patients with pain
gridpost sec2_5_nonhier 0 1200 0.55 0.3 if pain == 1
gridpost sec2_5_hier 0 1200 0.85 0.1 if pain == 1
regress sbp age if pain == 1
pex sec2_5_ols

parity_close
