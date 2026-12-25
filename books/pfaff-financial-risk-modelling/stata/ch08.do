* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 8 (ch08.do).
clear all
do pf_setup.do
parity_open ch08

capture program drop pes
program define pes, rclass
    * after arch ..., arch(1) garch(1) distribution(t): one-step sigma, nu and ESgarch's 99% ES
    tempvar h e
    quietly predict double `h', variance
    quietly predict double `e', residuals
    local T = _N
    tempname s nu q
    scalar `s' = sqrt(_b[ARCH:_cons] + _b[ARCH:L.arch] * `e'[`T']^2 + _b[ARCH:L.garch] * `h'[`T'])
    scalar `nu' = exp(_b[lndfm2:_cons]) + 2
    scalar `q' = invt(`nu', 0.99)
    return scalar sigma = `s'
    return scalar nu = `nu'
    return scalar es = `s' * tden(`nu', `q') / (1 - 0.99) * (`nu' + `q'^2) / (`nu' - 1)
end

* Listing 8.1: NYSE losses, t-GARCH(1,1), full sample
import delimited using "$csv/NYSESW.csv", clear asdouble case(preserve)
gen double loss = -100 * (ln(NYSESW) - ln(NYSESW[_n-1]))
drop in 1
gen t = _n
tsset t
arch loss, arch(1) garch(1) distribution(t) $tight
parch ex8_1_tgarch
pes
pnum ex8_1_es sigma1 r(sigma) nu r(nu) ES99 r(es)

* back test: every 250th of the 3002 windows of 1001 days
matrix S = J(1, 13, .)
matrix N = J(1, 13, .)
matrix E = J(1, 13, .)
local j = 0
forvalues s = 1(250)3001 {
    local ++j
    preserve
    quietly keep in `s'/`=`s' + 1000'
    quietly replace t = _n
    quietly tsset t
    quietly tsfine arch loss, arch(1) garch(1) distribution(t) $tight
    display "window `s': ll = " %15.8f e(ll) "  converged = " e(converged)
    pes
    matrix S[1, `j'] = r(sigma)
    matrix N[1, `j'] = r(nu)
    matrix E[1, `j'] = r(es)
    restore
}
pvec ex8_1_roll_sigma w S
pvec ex8_1_roll_nu w N
pvec ex8_1_roll_es w E

parity_close
