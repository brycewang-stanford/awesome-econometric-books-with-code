*! pmarg.ado -- export the effects of the last -margins- (r(table)) as m1, m2, ...
* (base levels, which margins reports as 0 with a missing standard error, are skipped)
program define pmarg
    args id
    tempname t
    matrix `t' = r(table)
    local k = colsof(`t')
    local j = 0
    forvalues c = 1/`k' {
        if missing(`t'[2,`c']) & `t'[1,`c'] == 0 continue
        local ++j
        file write pfile "`id',m`j'," %21.0g (`t'[1,`c']) "," %21.0g (`t'[2,`c']) _n
    }
end
