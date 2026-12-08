*! pacf.ado -- export autocorrelations (book-local, from the Shumway-Stoffer port)
* pacf <id> <var> <lags> [yw]: terms ac1..acK from corrgram (R's acf), and
* with yw also pac1..pacK, the Yule-Walker partial autocorrelations of
* pac, yw (R's pacf).
program define pacf
    args id var lags yw
    quietly corrgram `var', lags(`lags')
    tempname A
    matrix `A' = r(AC)
    forvalues k = 1/`lags' {
        file write pfile "`id',ac`k'," %21.0g (`A'[1,`k']) ",0" _n
    }
    if "`yw'" != "" {
        tempvar p
        quietly pac `var', yw lags(`lags') generate(`p') nograph
        forvalues k = 1/`lags' {
            file write pfile "`id',pac`k'," %21.0g (`p'[`k']) ",0" _n
        }
    }
end
