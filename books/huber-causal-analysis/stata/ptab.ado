*! ptab.ado -- export b and se of every column of r(table) as one example
* ptab <id> [skip-names]: each term is named eq_name (eq dropped when it is _)
program define ptab
    gettoken id skip : 0
    tempname T
    matrix `T' = r(table)
    local names : colfullnames `T'
    local j = 0
    foreach n of local names {
        local ++j
        local term = subinstr("`n'", ":", "_", .)
        if substr("`term'", 1, 2) == "__" local term = substr("`term'", 3, .)
        if strpos(" `skip' ", " `term' ") continue
        file write pfile "`id',`term'," %21.0g (`T'[1,`j']) "," %21.0g (`T'[2,`j']) _n
    }
end
