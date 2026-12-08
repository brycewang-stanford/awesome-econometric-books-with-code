*! pccf.ado -- export cross-correlations in R's convention (book-local, from the Shumway-Stoffer port)
* pccf <id> <x> <y> <lags>: R's ccf(x, y) at lag k is cor(x[t+k], y[t]),
* which is xcorr x y at lag -k. Terms m<K>..m1, l0, p1..p<K> for R's lags
* -K..K.
program define pccf
    args id x y lags
    tempvar c
    quietly xcorr `x' `y', lags(`lags') generate(`c')
    forvalues r = `=2*`lags'+1'(-1)1 {
        local k = `lags' + 1 - `r'
        if `k' < 0 local nm m`=-`k''
        else if `k' > 0 local nm p`k'
        else local nm l0
        file write pfile "`id',`nm'," %21.0g (`c'[`r']) ",0" _n
    }
end
