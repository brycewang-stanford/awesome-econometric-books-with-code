* Adams, Learning Microeconometrics with R -- Chapter 10, synthetic controls (ch10.do).
* The simulated panel is the one ch10_synthetic_controls.py writes to $adm/sim.
* Packages: synth (ssc install synth).
clear all
do adm_setup.do
capture which synth
if _rc ssc install synth, replace
parity_open ch10

import delimited "$adm/sim/ch10_ys.csv", asdouble clear
gen int time = _n
mata: Y = st_data(., "y1-y200")
preserve
keep in 1/30
regress y1 y2 y3 y4 y5
pex sec10_2_ols
mata: b = st_matrix("e(b)"); st_matrix("P", (J(5, 1, 1), Y[31..35, 2..5])*(b[5] \ b[1..4]'))
local cmd pnum sec10_2_ols_pred
forvalues k = 1/5 {
    local cmd `cmd' t`=30 + `k'' P[`k',1]
}
`cmd'

local cmd pnum sec10_2_wide
forvalues i = 2/29 {
    quietly regress y1 y2-y`i'
    mata: b = st_matrix("e(b)"); r = Y[31..35, 1] - (J(5, 1, 1), Y[31..35, 2..`i'])*(b[cols(b)] \ b[1..cols(b)-1]'); st_numscalar("r`i'", sqrt(mean(r:^2)))
    local cmd `cmd' i`i' r`i'
}
`cmd'
restore

* 10.3 Abadie: every pre-period outcome a predictor. synth divides each
* predictor by its standard deviation across units before weighting, so
* customV(var_t) gives the book's objective, the unweighted mean squared gap.
local v
forvalues t = 1/30 {
    mata: st_local("vt", strofreal(variance(Y[`t', .]'), "%21.17g"))
    local v `v' `vt'
}
reshape long y, i(time) j(unit)
tsset unit time
local preds
forvalues t = 1/30 {
    local preds `preds' y(`t')
}
synth y `preds', trunit(1) trperiod(31) customV(`v')
matrix S = e(Y_synthetic)
matrix R = e(RMSPE)
pnum sec10_3_sc pre_rmse R[1,1] t31 S[31,1] t32 S[32,1] t33 S[33,1] t34 S[34,1] t35 S[35,1]
* synth rounds the donor weights to three decimals before it forms the
* synthetic outcomes. The same command without that rounding (synth_exact.do):
do synth_exact.do
synth y `preds', trunit(1) trperiod(31) customV(`v')
matrix S = e(Y_synthetic)
matrix R = e(RMSPE)
pnum sec10_3_sc_exact pre_rmse R[1,1] t31 S[31,1] t32 S[32,1] t33 S[33,1] t34 S[34,1] t35 S[35,1]

parity_close
