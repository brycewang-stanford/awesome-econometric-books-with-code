* Cunningham, Causal Inference: The Remix (2026), Chapter 10 -- Stata reference run.
* The book's Callaway-Sant'Anna code on baker.dta (sections 10.9 and 10.13) plus
* the export lines. The book adds -wboot- to each -estat- (wild-bootstrap standard
* errors, random); the reference run keeps the analytic standard errors.
* Section 10.2 (triple-difference event study) is not run: the book does not
* distribute its data.
* Packages: csdid2 (net install from friosavila.github.io/stpackages), drdid (ssc).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
capture which csdid2
if _rc net install csdid2, from("https://friosavila.github.io/stpackages") replace
capture which drdid
if _rc ssc install drdid, replace

* ptab <id> [skip-names]: export b and se of every column of r(table),
* naming each term eq_name (eq dropped when it is _).
capture program drop ptab
program define ptab
    gettoken id skip : 0
    tempname T
    matrix `T' = r(table)
    local names : colfullnames `T'
    local j = 0
    foreach n of local names {
        local ++j
        local term = subinstr("`n'", ":", "_", .)
        if substr("`term'", 1, 2) == "__" local term = substr("`term'", 3, .)
        if strpos(" `skip' ", " `term' ") continue
        file write pfile "`id',`term'," %21.0g (`T'[1,`j']) "," %21.0g (`T'[2,`j']) _n
    }
end

parity_open ch10

* 10.9 Implementing CS with code (10.13 runs the same estimator)
use "$remix/baker.dta", clear
csdid2 y, ivar(id) time(year) gvar(treat_date) notyet method(stdipw) long2 cluster(state)
estat attgt
ptab sec10_9_attgt
estat simple
ptab sec10_9_simple
estat group
ptab sec10_9_group
estat calendar
ptab sec10_9_calendar
estat event
ptab sec10_9_event Pre_avg

parity_close
