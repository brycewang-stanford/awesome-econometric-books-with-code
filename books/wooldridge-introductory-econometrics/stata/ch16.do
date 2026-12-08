* Wooldridge, Introductory Econometrics (7e), Chapter 16 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch16.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"

* Load every dataset first: bcuse clears programs defined in memory.
foreach d in mroz openness consump prison {
    tempfile `d'
    bcuse `d', clear nodesc
    save ``d''
}

* ivregress lists the instrumented regressors first; StatsPAI lists them after
* the exogenous ones. endoglast reposts e(b) and e(V) in StatsPAI's order
* (exogenous, instrumented, _cons) so that pex exports matching terms.
capture program drop endoglast
program define endoglast, eclass
    tempname b V P b2 V2
    matrix `b' = e(b)
    matrix `V' = e(V)
    local N = e(N)
    local names : colnames `b'
    local endog `e(instd)'
    local cons _cons
    local exog : list names - endog
    local exog : list exog - cons
    local order `exog' `endog'
    if `: list cons in names' local order `order' _cons
    local k : word count `order'
    matrix `P' = J(`k', `k', 0)
    forvalues j = 1/`k' {
        local nm : word `j' of `order'
        matrix `P'[colnumb(`b', "`nm'"), `j'] = 1
    }
    matrix `b2' = `b' * `P'
    matrix `V2' = `P'' * `V' * `P'
    matrix colnames `b2' = `order'
    matrix colnames `V2' = `order'
    matrix rownames `V2' = `order'
    ereturn post `b2' `V2', obs(`N')
end

parity_open ch16

* Example 16.5: labor supply and wage offer
use `mroz', clear
drop if missing(lwage)
ivregress 2sls hours educ age kidslt6 nwifeinc (lwage = exper expersq), small
endoglast
pex ex16_5_hours
regress hours educ age kidslt6 nwifeinc lwage
pex ex16_5_hours_ols
ivregress 2sls lwage educ exper expersq (hours = age kidslt6 nwifeinc), small
endoglast
pex ex16_5_wage

* Section 16.5: 3SLS
reg3 (hours educ age kidslt6 nwifeinc lwage) (lwage educ exper expersq hours)
pex ex16_5_3sls_hours, eq(hours)
pex ex16_5_3sls_wage, eq(lwage)

* Example 16.6: inflation and openness
use `openness', clear
regress open lpcinc lland
pex ex16_6_fs
ivregress 2sls inf lpcinc (open = lland), small
endoglast
pex ex16_6

* Example 16.7: testing the permanent income hypothesis
use `consump', clear
tsset year
ivregress 2sls gc (gy r3 = L.gc L.gy L.r3), small
test gy r3
psc ex16_7_ftest r(F)
predict uh if e(sample), residuals
endoglast
pex ex16_7
ivregress 2sls gc L.uh (gy r3 = L.gc L.gy L.r3), small
* StatsPAI 1.48.0 lists the endogenous regressors first, as Stata does: no endoglast
pex ex16_7_serial

* Example 16.8: prison population and violent crime
use `prison', clear
local controls gpolpc gincpc cunem cblack cmetro cag0_14 cag15_17 cag18_24 cag25_34 y81-y93
regress gpris `controls' final1 final2
pex ex16_8_fs
test final1 final2
psc ex16_8_fstat r(F)
regress gcriv `controls' gpris
pex ex16_8_ols
ivregress 2sls gcriv `controls' (gpris = final1 final2), small
endoglast
pex ex16_8

parity_close
