* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 3 -- The grammar of Stata: if, by and the four kinds of weights.
* freqwe.dta and analwe.dta are the book's data for frequency and analytic weights.
clear all
do kk_setup.do
parity_open ch03

use "$dd/data1", clear
* summarize ybirth (unweighted, the population freqwe and analwe come from)
psumm sec3_1_ybirth ybirth
* by sex: summarize ybirth
forvalues s = 1/2 {
    quietly summarize ybirth if sex == `s'
    pnum sec3_1_by N`s' r(N) mean`s' r(mean) sd`s' r(sd)
}
* summarize ybirth if edu == 4 & sex == 2
psumm sec3_1_if ybirth if edu == 4 & sex == 2

* frequency weights: one row per year of birth, n = number of respondents
use "$dd/freqwe", clear
quietly summarize ybirth [fweight = n]
pnum sec3_2_fw N r(N) sum_w r(sum_w) mean r(mean) sd r(sd)
quietly summarize ybirth
pnum sec3_2_unweighted N r(N) mean r(mean) sd r(sd)

* analytic weights: mean year of birth of each state, n = respondents
use "$dd/analwe", clear
quietly summarize ybirth [aweight = n]
pnum sec3_3_aw N r(N) sum_w r(sum_w) mean r(mean) sd r(sd)

* sampling weights
use "$dd/data1", clear
quietly summarize ybirth [aweight = xweights]
pnum sec3_4_aw_x N r(N) mean r(mean) sd r(sd)
mean ybirth [pweight = xweights]
pex sec3_4_pw

parity_close
