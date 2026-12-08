* Common set-up of the reference runs: the parity helpers, the book's own
* ado-files (original/) and the data cache (python ml5_data.py downloads the
* book's data and Stata's auto and cancer data there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
adopath + "`c(pwd)'/../original"
local cache : env ML5_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ml5-data"
global data "`cache'"
* tight convergence so that every method stops at the same maximum
global tight tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-9)

capture program drop same
program define same
    * same <tolerance>: assert e(b) equals the matrix B0 to the tolerance
    args tol
    tempname d
    matrix `d' = e(b) - B0
    local k = colsof(`d')
    forvalues j = 1/`k' {
        assert abs(`d'[1,`j']) <= `tol' * max(1, abs(B0[1,`j']))
    }
end
