*! ptt.ado -- export a ttest result (book-local parity helper)
* ptt <id> [<level>]: run right after ttest; terms est (se), stat, p, lo, hi,
* df, as qssfit.test() orders them. The estimate is t x se (the difference in
* the order ttest reports it).
program define ptt
    args id level
    if "`level'" == "" local level 95
    local est = r(t)*r(se)
    local q = invttail(r(df_t), (1 - `level'/100)/2)
    file write pfile "`id',est," %21.0g (`est') "," %21.0g (r(se)) _n
    file write pfile "`id',stat," %21.0g (r(t)) ",0" _n
    file write pfile "`id',p," %21.0g (r(p)) ",0" _n
    file write pfile "`id',lo," %21.0g (`est' - `q'*r(se)) ",0" _n
    file write pfile "`id',hi," %21.0g (`est' + `q'*r(se)) ",0" _n
    file write pfile "`id',df," %21.0g (r(df_t)) ",0" _n
end
