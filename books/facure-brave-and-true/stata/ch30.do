* Facure, Appendix -- Conformal Inference for Synthetic Control (ch30.do).
* Only the synthetic control is compared: Stata has no conformal inference
* for synthetic control. customV() = the variances of the predictors makes
* synth minimise plain least squares (see ch15.do).
clear all
do fb_setup.do
parity_open ch30

fbcsv smoking.csv
keep state year cigsale
xtset state year
local preds
local v
forvalues y = 1970/1987 {
    quietly summarize cigsale if year == `y'
    local preds `preds' cigsale(`y')
    local v `v' `=r(Var)'
}
synth cigsale `preds', trunit(3) trperiod(1988) customV(`v')
matrix Y1 = e(Y_treated)
matrix Y0 = e(Y_synthetic)
local out
local sum 0
local rows : rownames Y1
local i 0
foreach yr of local rows {
    local ++i
    if `yr' >= 1988 {
        local g = Y1[`i', 1] - Y0[`i', 1]
        local out `out' y`yr' `g'
        local sum = `sum' + `g'
    }
}
pnum ex30_1 att `sum'/13 `out'

parity_close
