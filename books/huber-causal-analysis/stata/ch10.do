* Huber, Causal Analysis (2023), Chapter 10 -- Stata reference run.
* The author's Stata code for R examples 50-51 (original/causal_analysis_stata_code.do)
* plus the export lines. Example 49 has no Stata code: the worst-case bounds
* of experiment::ATEbounds (missing outcomes set to the smallest and the
* largest observed outcome) are computed from means.
* Packages: leebounds, psmatch2, rbounds (SSC).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
parity_open ch10

* 49 worst-case bounds on the ATE under sample selection (JC)
import delimited "$hca/csv/JC.csv", clear asdouble
gen treat = assignment
gen outcome = earny4
gen selection = (pworky4 > 0)
replace outcome = . if selection == 0
summarize outcome
local ymin = r(min)
local ymax = r(max)
forvalues d = 0/1 {
    summarize selection if treat == `d', meanonly
    local p`d' = r(mean)
    summarize outcome if treat == `d', meanonly
    local lo`d' = `p`d''*r(mean) + (1-`p`d'')*`ymin'
    local hi`d' = `p`d''*r(mean) + (1-`p`d'')*`ymax'
}
pnum ex10_49 lower `lo1'-`hi0' upper `hi1'-`lo0'

* 50 Lee bounds (monotone selection)
leebounds outcome treat, select(selection)
pball ex10_50

* 51 pair matching on the probit score without replacement, Rosenbaum bounds
import delimited "$hca/csv/lalonde.csv", clear asdouble
gen D = treat
gen Y = re78
local X age educ nodegr married black hisp re74 re75 u74 u75
set seed 1
psmatch2 D `X', outcome(Y) noreplacement
pest ex10_51_att r(att) r(seatt)
gen diff = Y - _Y if _treated == 1 & _support == 1
rbounds diff, gamma(1(0.25)2)
matrix R = r(outmat)
local cmd ""
forvalues i = 1/`=rowsof(R)' {
    local g = round(100*R[`i',1])
    local cmd `cmd' sigp_`g' R[`i',2] sigm_`g' R[`i',3]
    if `g' != 150 local cmd `cmd' thatp_`g' R[`i',4]
    local cmd `cmd' thatm_`g' R[`i',5] cip_`g' R[`i',6] cim_`g' R[`i',7]
}
pnum ex10_51 `cmd'
* t-hat+ at Gamma = 1.5 is zero up to the line search's accuracy (acc(6))
psc ex10_51_hl150 R[3,4]

parity_close
