* Targeted Learning in R (tlverse handbook), Chapter 9: shift interventions, the lmtp
* TMLE with logistic nuisance models (lmtp1.ado).
do tl_setup.do
parity_open ch09
import delimited using "$tl/shift_sim.csv", clear asdouble varnames(1) case(preserve)
lmtp1 Y A W1 W2, delta(0.5)
pbse ex9_1 psi r(psi) r(se)
pbse ex9_1 effect r(effect) r(effect_se) r(N)
local k = 0
foreach dl in -1 0 1 {
    local ++k
    lmtp1 Y A W1 W2, delta(`dl')
    pbse ex9_2 d`k' r(psi) r(se)
    local psi`k' = r(psi)
}
pnum ex9_2 _N 400
clear
set obs 3
gen double delta = _n - 2
gen double psi = .
forvalues k = 1/3 {
    replace psi = `psi`k'' in `k'
}
regress psi delta
pnum ex9_2_msm slope _b[delta]
parity_close
