*! pbartlett.ado -- Bartlett standard errors of the sample ACF (book-local parity helper)
* pbartlett <id> <var> <lags>: terms se1..seK, se_k = sqrt((1 + 2 sum_{j<k} r_j^2) / n)
* from corrgram's autocorrelations: the bands of R's acf(ci.type="ma") and
* of Stata's ac graph.
program define pbartlett
    args id var lags
    quietly corrgram `var', lags(`lags')
    tempname A
    matrix `A' = r(AC)
    quietly count if !missing(`var')
    local n = r(N)
    local s 1
    forvalues k = 1/`lags' {
        file write pfile "`id',se`k'," %21.0g (sqrt(`s' / `n')) ",0" _n
        local s = `s' + 2 * (`A'[1,`k'])^2
    }
end
