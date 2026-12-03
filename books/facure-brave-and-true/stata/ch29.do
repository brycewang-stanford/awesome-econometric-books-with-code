* Facure, Appendix -- Prediction Metrics for Causal Models (ch29.do).
* Reads the simulated data written by ch29_prediction_metrics.py.
clear all
do fb_setup.do
parity_open ch29

program define r2test
    * r2test <y> <yhat>: R2 of yhat for y on the test half (sklearn r2_score)
    args y yhat
    tempvar e2 d2
    quietly summarize `y' if !train
    quietly gen double `e2' = (`y' - `yhat')^2 if !train
    quietly gen double `d2' = (`y' - r(mean))^2 if !train
    quietly summarize `e2'
    local sse = r(sum)
    quietly summarize `d2'
    c_local r2 = 1 - `sse'/r(sum)
end

fbcsv ch29_sim.csv sim
rename T treat
regress Y treat f0-f19 c.treat#c.(f0-f19)
pex ex29_1
predict double yhat1, xb
gen double cate_1 = _b[treat]
forvalues f = 0/19 {
    replace cate_1 = cate_1 + _b[c.treat#c.f`f']*f`f'
}
regress Y treat w0-w9 c.treat#c.(w0-w9)
pex ex29_2
predict double yhat2, xb
gen double cate_2 = _b[treat]
forvalues f = 0/9 {
    replace cate_2 = cate_2 + _b[c.treat#c.w`f']*w`f'
}
r2test Y yhat1
local a = `r2'
r2test Y yhat2
pnum ex29_3 m1 `a' m2 `r2'

preserve
keep if !train
gaincurve ex29_4 Y treat cate_1
gaincurve ex29_5 Y treat cate_2
restore

regress Y w0-w9 f0-f19 if train
pex ex29_6
predict double dn, xb
quietly summarize Y if !train
gen double Y_res = Y - dn + r(mean)
r2test Y_res yhat1
local a = `r2'
r2test Y_res yhat2
pnum ex29_7 m1 `a' m2 `r2'

parity_close
