*! pxcorr.ado -- export cross-correlations of every pair of variables (book-local)
* pxcorr <id> <lags> <varlist>: terms <a>_<b>_m<l> / _p<l>, l = lag of
* corr(a_t, b_{t-l}), for every pair a <= b in varlist order. Stata's xcorr
* a b reports at lag k the correlation of a_t and b_{t+k}, so the lag
* label is flipped.
program define pxcorr
    gettoken id 0 : 0
    gettoken L 0 : 0
    local vars `0'
    local n : word count `vars'
    forvalues i = 1/`n' {
        forvalues j = `i'/`n' {
            local a : word `i' of `vars'
            local b : word `j' of `vars'
            tempvar xc lg
            quietly xcorr `a' `b', lags(`L') generate(`xc')
            quietly gen `lg' = _n - `L' - 1 in 1/`=2*`L'+1'
            forvalues r = 1/`=2*`L'+1' {
                local k = -`lg'[`r']
                local tag = cond(`k' < 0, "m", "p") + string(abs(`k'))
                file write pfile "`id',`a'_`b'_`tag'," %21.0g (`xc'[`r']) ",0" _n
            }
            drop `xc' `lg'
        }
    }
end
