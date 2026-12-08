*! pttest.ado -- export the last ttest: t, df, the difference (or mean) and its standard error
* pttest <id> [one]: two-sample (default) or one-sample test
program define pttest
    args id kind
    if "`kind'" == "one" {
        file write pfile "`id',diff," %21.0g (r(mu_1)) ",0" _n
    }
    else {
        file write pfile "`id',diff," %21.0g (r(mu_1)-r(mu_2)) ",0" _n
    }
    file write pfile "`id',se," %21.0g (r(se)) ",0" _n
    file write pfile "`id',t," %21.0g (r(t)) ",0" _n
    file write pfile "`id',df," %21.0g (r(df_t)) ",0" _n
end
