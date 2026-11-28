* Wooldridge, Introductory Econometrics (7e), Chapter 15 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch15.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"

* Load every dataset first: bcuse clears programs defined in memory.
foreach d in mroz wage2 bwght card fertil1 jtrain {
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

parity_open ch15

* Example 15.1
use `mroz', clear
drop if missing(lwage)
regress lwage educ
pex ex15_1_ols
regress educ fatheduc
pex ex15_1_fs
ivregress 2sls lwage (educ = fatheduc), small
endoglast
pex ex15_1

* Example 15.2
use `wage2', clear
regress educ sibs
pex ex15_2_fs
ivregress 2sls lwage (educ = sibs), small
endoglast
pex ex15_2

* Example 15.3
use `bwght', clear
regress packs cigprice
pex ex15_3_fs
ivregress 2sls lbwght (packs = cigprice), small
endoglast
pex ex15_3

* Example 15.4
use `card', clear
local controls exper expersq black smsa south smsa66 reg662-reg669
regress educ `controls' nearc4
pex ex15_4_fs
regress lwage `controls' educ
pex ex15_4_ols
ivregress 2sls lwage `controls' (educ = nearc4), small
endoglast
pex ex15_4

* Example 15.5 (+ first stage, robust 2SLS, Examples 15.7 and 15.8)
use `mroz', clear
drop if missing(lwage)
regress educ exper expersq motheduc fatheduc
pex ex15_5_fs
ivregress 2sls lwage exper expersq (educ = motheduc fatheduc), small
estat firststage
matrix fs = r(singleresults)
psc ex15_5_fstat fs[1,4]
psc ex15_5_mineig r(mineig)
estat endogenous
psc ex15_7_wu r(wu)
psc ex15_7_durbin r(durbin)
estat overid
psc ex15_8_sargan r(sargan)
endoglast
pex ex15_5
ivregress 2sls lwage exper expersq (educ = motheduc fatheduc), vce(robust) small
endoglast
pex ex15_5_robust
* Example 15.8: huseduc as a third instrument
ivregress 2sls lwage exper expersq (educ = motheduc fatheduc huseduc), small
estat overid
psc ex15_8_hus_sargan r(sargan)
endoglast
pex ex15_8_hus

* Example 15.6
use `wage2', clear
ivregress 2sls lwage educ exper tenure married south urban black (IQ = KWW), small
endoglast
pex ex15_6

* Example 15.7: control-function test
use `mroz', clear
drop if missing(lwage)
quietly regress educ exper expersq motheduc fatheduc
predict v2hat, residuals
regress lwage educ exper expersq v2hat
pex ex15_7_cf

* Example 15.9
use `fertil1', clear
local controls age agesq black east northcen west farm othrural town smcity y74 y76 y78 y80 y82 y84
regress kids `controls' educ
pex ex15_9_ols
ivregress 2sls kids `controls' (educ = meduc feduc), small
endoglast
pex ex15_9

* Example 15.10
use `jtrain', clear
keep if year == 1988
regress chrsemp cgrant if !missing(clscrap, chrsemp)
pex ex15_10_fs
ivregress 2sls clscrap (chrsemp = cgrant), small
endoglast
pex ex15_10

parity_close
