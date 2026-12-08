* Huber, Causal Analysis (2023), Chapter 7 -- Stata reference run.
* The author's Stata code for R examples 38, 40 and 41
* (original/causal_analysis_stata_code.do) plus the export lines.
* Example 39 (causalweight::didweight) has no Stata code and no StatsPAI
* counterpart. Packages: csdid, drdid, cic (SSC).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
parity_open ch07

* 38 difference-in-differences regression, standard errors clustered by distance (kielmc)
import delimited "$hca/csv/kielmc.csv", clear asdouble
gen Y = rprice
gen D = nearinc
gen T = y81
gen interact = D*T
regress Y D T interact, vce(cluster cbd)
pex ex7_38

* 40 Callaway and Sant'Anna, doubly robust, covariate lpop (mpdta)
import delimited "$hca/csv/mpdta.csv", clear asdouble
csdid lemp lpop, time(year) gvar(first_treat) ivar(countyreal)
pball ex7_40 g
estat group
ptab ex7_40_group

* 41 changes-in-changes, quantile treatment effects on the treated (kielmc)
import delimited "$hca/csv/kielmc.csv", clear asdouble
gen T = (year == 1981)
cic continuous rprice nearinc T, at(5(5)95)
matrix b = e(b)
local cmd ""
local names : colfullnames b
local j = 0
foreach n of local names {
    local ++j
    local cmd `cmd' `=strtoname("`n'")' b[1,`j']
}
pnum ex7_41 `cmd'

parity_close
