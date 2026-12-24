* Common set-up of the reference runs: the parity helpers and the data cache.
* The chapter scripts write the series of every example as CSV files to
* <cache>/csv (fp_data.save); run a chapter script before its do-file.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env FPPPY_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/fpppy-data"
global csv "`cache'/csv"

* arima's default convergence criterion stops short of the maximum of the
* likelihood; Newton-Raphson with tight tolerances reaches it (vce(opg) keeps
* the default standard errors).
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)

* the last step of arimams.ado (arima from many starts, best one kept)
global msfit technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(60) vce(opg)

capture program drop fpload
program define fpload
    * fpload <name>: one of the CSV files of fp_data.save, tsset on t
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    tsset t
end

capture program drop fparima
program define fparima
    * fparima <arima arguments>: two starts -- arima's default optimizer
    * (BHHH) and Newton-Raphson from arima's own starting values -- then
    * Newton-Raphson with tight tolerances from the one with the higher
    * likelihood. At a flat maximum Newton-Raphson only "backs up", so it is
    * capped at 60 steps (non-convergence is then only flagged, r(430)).
    tempname b0 b1
    local ll0 = .
    capture quietly arima `0'
    if !_rc | _rc == 430 {
        matrix `b0' = e(b)
        local ll0 = e(ll)
    }
    capture quietly arima `0' technique(nr) iterate(40)
    if (!_rc | _rc == 430) & (e(ll) > `ll0' | `ll0' == .) & e(ll) < . {
        matrix `b0' = e(b)
    }
    capture noisily arima `0' from(`b0', copy) technique(nr) nrtolerance(1e-12) ///
        tolerance(1e-14) ltolerance(1e-14) iterate(60) vce(opg)
    if _rc & _rc != 430 exit _rc
end

capture program drop pic
program define pic
    * pic <id> [prefix]: log likelihood, AIC, AICc and BIC of the last arima,
    * counting sigma among the parameters and e(N) observations
    args id pre
    local k = colsof(e(b))
    local n = e(N)
    local aic = -2 * e(ll) + 2 * `k'
    pnum `id' `pre'll e(ll) `pre'aic `aic' `pre'aicc `aic'+2*`k'*(`k'+1)/(`n'-`k'-1) `pre'bic -2*e(ll)+`k'*ln(`n')
end
