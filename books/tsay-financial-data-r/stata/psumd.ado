*! psumd.ado -- export summarize, detail (book-local parity helper)
* psumd <id> <varlist>: per variable N, mean (sd), variance, skewness, kurtosis, min, max.
program define psumd
    gettoken id 0 : 0
    foreach v of varlist `0' {
        quietly summarize `v', detail
        file write pfile "`id',N_`v'," %21.0g (r(N)) ",0" _n
        file write pfile "`id',mean_`v'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        file write pfile "`id',var_`v'," %21.0g (r(Var)) ",0" _n
        file write pfile "`id',skew_`v'," %21.0g (r(skewness)) ",0" _n
        file write pfile "`id',kurt_`v'," %21.0g (r(kurtosis)) ",0" _n
        file write pfile "`id',min_`v'," %21.0g (r(min)) ",0" _n
        file write pfile "`id',max_`v'," %21.0g (r(max)) ",0" _n
    }
end
