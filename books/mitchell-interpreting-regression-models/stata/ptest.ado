*! ptest.ado -- export the last test: terms stat (F or chi2), df, p
* ptest <id> [F|chi2]
program define ptest
    args id kind
    if "`kind'" == "" {
        local kind = cond(missing(r(F)), "chi2", "F")
    }
    file write pfile "`id',stat," %21.0g (r(`kind')) ",0" _n
    file write pfile "`id',df," %21.0g (r(df)) ",0" _n
    file write pfile "`id',p," %21.0g (r(p)) ",0" _n
end
