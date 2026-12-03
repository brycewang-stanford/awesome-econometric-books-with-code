*! pt1.ado -- export a one-sample ttest result (book-local parity helper)
* pt1 <id> [<level>]: run right after ttest x == mu; terms est (se), stat, p,
* lo, hi, df, as tcfit.test() orders them. The estimate is the sample mean
* and lo, hi its confidence interval, as sp.ttest(mu=) reports them.
program define pt1
    args id level
    if "`level'" == "" local level 95
    local q = invttail(r(df_t), (1 - `level'/100)/2)
    file write pfile "`id',est," %21.0g (r(mu_1)) "," %21.0g (r(se)) _n
    file write pfile "`id',stat," %21.0g (r(t)) ",0" _n
    file write pfile "`id',p," %21.0g (r(p)) ",0" _n
    file write pfile "`id',lo," %21.0g (r(mu_1) - `q'*r(se)) ",0" _n
    file write pfile "`id',hi," %21.0g (r(mu_1) + `q'*r(se)) ",0" _n
    file write pfile "`id',df," %21.0g (r(df_t)) ",0" _n
end
