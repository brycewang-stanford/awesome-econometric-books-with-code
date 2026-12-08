*! pfc.ado -- export dynamic forecasts after arima (book-local parity helper)
* pfc <id> <var> <start> <h> [nose]: terms f1..f<h>, predict y dynamic(<start>)
* at t = <start> .. <start>+h-1, with sqrt(predict mse) as the standard error
* (nose: 0; after differencing, predict mse is the MSE of the differenced series).
program define pfc
    args id v start h nose
    tempvar f m
    quietly predict double `f', y dynamic(`start')
    if "`nose'" == "" quietly predict double `m', mse dynamic(`start')
    forvalues j = 1/`h' {
        local i = `start' + `j' - 1
        quietly summarize `f' if t == `i', meanonly
        local fv = r(mean)
        local se 0
        if "`nose'" == "" {
            quietly summarize `m' if t == `i', meanonly
            local se = sqrt(r(mean))
        }
        file write pfile "`id',f`j'," %21.0g (`fv') "," %21.0g (`se') _n
    }
end
