*! plb.ado -- Ljung-Box statistics at several lags (book-local parity helper)
* plb <id> <var> <model df> <lags>: terms q<k> (wntestq's Q) and p<k>, the
* p-value with k - <model df> degrees of freedom (R's Box.test fitdf).
program define plb
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken df 0 : 0
    numlist "`0'"
    foreach k in `r(numlist)' {
        quietly wntestq `v', lags(`k')
        file write pfile "`id',q`k'," %21.0g (r(stat)) ",0" _n
        file write pfile "`id',p`k'," %21.0g (chi2tail(`k' - `df', r(stat))) ",0" _n
    }
end
