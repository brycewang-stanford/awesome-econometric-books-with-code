*! pvif.ado -- export estat vif in the order of e(b) (book-local; from books/shumway-stoffer-time-series/stata/ch02.do)
program define pvif
    args id
    quietly estat vif
    * estat vif sorts by VIF; r(vif_j) and r(name_j) give the variables
    local vars : colnames e(b)
    local j = 0
    foreach v of local vars {
        if "`v'" == "_cons" continue
        local ++j
        forvalues i = 1/`=e(df_m)' {
            if "`r(name_`i')'" == "`v'" file write pfile "`id',vif`j'," %21.0g (r(vif_`i')) ",0" _n
        }
    }
end
