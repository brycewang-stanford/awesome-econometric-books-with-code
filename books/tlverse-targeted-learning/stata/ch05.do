* Targeted Learning in R (tlverse handbook), Chapter 5: cross-validation (origami).
do tl_setup.do
parity_open ch05

* 5.1 rolling-origin / rolling-window folds: index arithmetic
foreach spec in "ro 50 10 5 20 0" "rw 50 10 5 20 1" "cv 36 24 0 10 0" {
    tokenize `spec'
    local nm `1'
    local first `2'
    local valid `3'
    local gap `4'
    local batch `5'
    local win `6'
    local k = 0
    while 1 {
        local te = `first' + `k' * `batch'
        local vs = `te' + `gap' + 1
        local ve = `vs' + `valid' - 1
        if `ve' > 144 continue, break
        local ++k
        local ts = cond(`win', `te' - `first' + 1, 1)
        pnum ex5_1 `nm'`k'_ta `ts' `nm'`k'_tb `te' `nm'`k'_va `vs' `nm'`k'_vb `ve'
    }
    pnum ex5_1 `nm'_nfolds `k'
}

* 5.2-5.4 lm(whz ~ .) on 500 complete rows, resubstitution and 10-fold CV MSE
import delimited using "$tl/ch05_sample.csv", clear asdouble varnames(1) case(preserve)
file open fn using "$tl/ch05_names.txt", read
file read fn names
file close fn
regress whz `names'
pex ex5_2
predict double r, residuals
gen double r2 = r^2
quietly summarize r2
psc ex5_3 r(mean)
gen double cvse = .
forvalues k = 1/10 {
    quietly regress whz `names' if fold != `k'
    quietly predict double p if fold == `k', xb
    quietly replace cvse = (p - whz)^2 if fold == `k'
    drop p
}
quietly summarize cvse
psc ex5_4 r(mean)

* 5.5 rolling-origin CV of two seasonal ARIMA models on log10(AirPassengers)
import delimited using "$tl/airpassengers.csv", clear asdouble
gen t = _n
tsset t
gen double ly = log10(value)
local opts "noconstant technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(200) difficult"
local msopts "technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(200) difficult"
local s1 = 0
local s2 = 0
forvalues k = 1/9 {
    local T = 36 + (`k' - 1) * 10
    local a = `T' + 1
    local b = `T' + 24
    quietly arima ly if t <= `T', arima(0,1,1) sarima(0,1,1,12) `opts'
    quietly predict double f1, y dynamic(`a')
    gen double e1 = (10^f1 - value)^2 if inrange(t, `a', `b')
    quietly summarize e1
    local m1 = r(mean)
    * ARIMA(5,1,1)(0,1,1): the likelihood has several maxima and arima often
    * stops at a lower one, so arimams.ado also starts it from 20 random points
    * (not Stata's default run). In fold 1 (23 observations, 8 parameters) no
    * run ends at a stationary point: arima's own fit is kept there (the sum
    * of its AR coefficients is 1.006).
    if `k' == 1 quietly arima ly if t <= `T', arima(5,1,1) sarima(0,1,1,12) `opts'
    else arimams ly if t <= `T', spec(arima(5,1,1) sarima(0,1,1,12) noconstant) starts(20) fit(`msopts')
    pnum ex5_5_m2_ll ll_f`k' e(ll)
    quietly predict double f2, y dynamic(`a')
    gen double e2 = (10^f2 - value)^2 if inrange(t, `a', `b')
    quietly summarize e2
    local m2 = r(mean)
    pnum ex5_5 m1_f`k' `m1'
    * fold 1 apart: its likelihood has no maximum inside the stationary region
    local id = cond(`k' == 1, "ex5_5_m2_f1", "ex5_5_m2")
    pnum `id' m2_f`k' `m2'
    local s1 = `s1' + `m1'
    local s2 = `s2' + `m2'
    drop f1 f2 e1 e2
}
pnum ex5_5 m1_mean `s1'/9
pnum ex5_5_m2_f1 m2_mean `s2'/9
parity_close
