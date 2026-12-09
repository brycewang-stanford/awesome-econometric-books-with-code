*! ptacf.ado -- theoretical ACF of the ARMA model in e(b) (book-local parity helper)
* ptacf <id> <lags> [<numlist>]: after arima (here at given parameters,
* iterate(0)), estat acplot's autocorrelations at lags 1..K (or at the lags
* of numlist), terms ac<k>.
program define ptacf
    gettoken id 0 : 0
    gettoken lags 0 : 0
    local keep `0'
    if "`keep'" == "" numlist "1/`lags'"
    else numlist "`keep'"
    local keep `r(numlist)'
    tempfile f
    preserve
    quietly estat acplot, saving(`f') lags(`=`lags'+1')
    quietly use `f', clear
    * the saved rows are lags 0..K
    foreach k of local keep {
        file write pfile "`id',ac`k'," %21.0g (ac[`k'+1]) ",0" _n
    }
    restore
end
