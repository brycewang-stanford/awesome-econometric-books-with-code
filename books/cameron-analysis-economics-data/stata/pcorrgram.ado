*! pcorrgram.ado -- export corrgram: terms ac1.., pac1.., q1..
* pcorrgram <id> <var> <lags> [nopac]
program define pcorrgram
    args id v k nopac
    quietly corrgram `v', lags(`k')
    tempname A P Q
    matrix `A' = r(AC)
    matrix `P' = r(PAC)
    matrix `Q' = r(Q)
    forvalues j = 1/`k' {
        file write pfile "`id',ac`j'," %21.0g (`A'[1,`j']) ",0" _n
    }
    if "`nopac'" == "" {
        forvalues j = 1/`k' {
            file write pfile "`id',pac`j'," %21.0g (`P'[1,`j']) ",0" _n
        }
    }
    forvalues j = 1/`k' {
        file write pfile "`id',q`j'," %21.0g (`Q'[1,`j']) ",0" _n
    }
end
