* Common set-up of the reference runs (Zivot book): the parity helpers, the
* data cache (python zcf_data.py downloads the data and writes CSV copies,
* bootstrap resamples and the simulated sample there) and three helpers:
*   zprices msft sbux ..., [monthly from(1998m1) to(2012m5) dfrom() dto()]
*       the daily prices merged on the date (R's merge()); with -monthly- the
*       last trading day of each month (R's to.monthly(x, OHLC=FALSE)),
*       tsset by month; without it tsset by trading day (t = 1, 2, ...)
*   zret MSFT SBUX ...   simple returns R_<var> = p / L.p - 1 and cc returns
*       r_<var> = ln(1 + R_<var>), rows with a missing return dropped
*   Mata q7(x, p)        R's default quantile (type 7, linear interpolation)
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ZCF_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/zcf-data"
global csv "`cache'/csv"

capture program drop zprices
program define zprices
    syntax namelist [, MONTHly from(string) to(string) dfrom(string) dto(string)]
    tempfile acc
    local k = 0
    foreach n of local namelist {
        import delimited using "$csv/`n'DailyPrices.csv", clear asdouble varnames(1) case(preserve) stringcols(1)
        gen double d = daily(date, "YMD")
        format d %td
        drop date
        if `k' {
            merge 1:1 d using `acc', nogenerate
        }
        sort d
        save `acc', replace
        local ++k
    }
    if "`dfrom'" != "" keep if d >= date("`dfrom'", "YMD") & d <= date("`dto'", "YMD")
    if "`monthly'" != "" {
        gen ym = mofd(d)
        format ym %tm
        bysort ym (d): keep if _n == _N
        if "`from'" != "" keep if ym >= tm(`from') & ym <= tm(`to')
        tsset ym
    }
    else {
        gen t = _n
        tsset t
    }
end

capture program drop zret
program define zret
    syntax varlist
    foreach v of local varlist {
        gen double R_`v' = `v' / L.`v' - 1
        gen double r_`v' = ln(1 + R_`v')
    }
    egen byte _miss = rowmiss(R_*)
    drop if _miss
    drop _miss
end

capture mata: mata drop q7()
mata:
real scalar q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1) * p + 1
    lo = floor(h)
    if (lo >= rows(s)) return(s[rows(s)])
    return(s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
end
