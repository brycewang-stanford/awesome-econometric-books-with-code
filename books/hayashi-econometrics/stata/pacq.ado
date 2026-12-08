*! pacq.ado -- export corrgram: autocorrelations ac1.. and (unless noq) Ljung-Box q1..
* pacq <id> <var> <lags> [noq]
program define pacq
    args id v k noq
    quietly corrgram `v', lags(`k')
    tempname A Q
    matrix `A' = r(AC)
    matrix `Q' = r(Q)
    forvalues j = 1/`k' {
        file write pfile "`id',ac`j'," %21.0g (`A'[1,`j']) ",0" _n
    }
    if "`noq'" == "" {
        forvalues j = 1/`k' {
            file write pfile "`id',q`j'," %21.0g (`Q'[1,`j']) ",0" _n
        }
    }
end
