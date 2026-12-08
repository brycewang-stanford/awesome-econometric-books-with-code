* Common set-up of the Henderson-Parmeter reference runs: the parity helpers
* and the data cache. Run `python anp_data.py` first (downloads the data and
* writes CSV copies to <cache>/csv), then the chapter scripts (they write the
* bandwidths and bootstrap draws both sides share to <cache>/derived).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ANP_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/anp-data"
global csv "`cache'/csv"
global der "`cache'/derived"

* hp.data as the authors prepare it: complete cases only
capture program drop hpdata
program define hpdata
    import delimited using "$csv/hp_data.csv", clear asdouble
    foreach v of varlist _all {
        capture confirm numeric variable `v'
        if !_rc quietly drop if missing(`v')
        else quietly drop if `v' == "" | `v' == "NA"
    }
end

* scale a variable by its mean (R: x/mean(x))
capture program drop bymean
program define bymean
    args v
    quietly summarize `v', meanonly
    quietly replace `v' = `v' / r(mean)
end
