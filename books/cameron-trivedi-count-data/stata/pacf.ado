*! pacf.ado -- export the sample autocorrelations of corrgram: terms ac1..acK
* and the Ljung-Box Q at lag K (term qK).
program define pacf
    args id v k
    quietly corrgram `v', lags(`k')
    tempname A Q
    matrix `A' = r(AC)
    matrix `Q' = r(Q)
    forvalues j = 1/`k' {
        file write pfile "`id',ac`j'," %21.0g (`A'[1,`j']) ",0" _n
    }
    file write pfile "`id',q`k'," %21.0g (`Q'[1,`k']) ",0" _n
end
