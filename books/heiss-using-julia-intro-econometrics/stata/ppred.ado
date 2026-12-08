*! ppred.ado -- export predictions with standard errors and intervals (book-local)
* ppred <id>, first(#) last(#) [level(#) kind(stdp|stdf)]
* After regress: for rows first..last, terms yhat<j>, se<j>, lo<j>, hi<j>
* (stdp: interval for the expected value; stdf: for a new observation).
program define ppred
    syntax name(name=id), first(integer) last(integer) [level(real 95) kind(string)]
    if "`kind'" == "" local kind stdp
    tempvar xb se
    quietly predict double `xb', xb
    quietly predict double `se', `kind'
    local c = invttail(e(df_r), (1 - `level'/100)/2)
    local j = 0
    forvalues i = `first'/`last' {
        local ++j
        file write pfile "`id',yhat`j'," %21.0g (`xb'[`i']) ",0" _n
        file write pfile "`id',se`j'," %21.0g (`se'[`i']) ",0" _n
        file write pfile "`id',lo`j'," %21.0g (`xb'[`i'] - `c'*`se'[`i']) ",0" _n
        file write pfile "`id',hi`j'," %21.0g (`xb'[`i'] + `c'*`se'[`i']) ",0" _n
    }
end
