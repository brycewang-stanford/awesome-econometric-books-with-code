*! pball.ado -- export every coefficient of e(b) (all equations) as one example
* pball <id> [<prefix>]: each term is named eq_name, or name when there is no
* equation; with <prefix>, only the terms whose name starts with it
program define pball
    args id prefix
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colfullnames `b'
    local j = 0
    foreach n of local names {
        local ++j
        local term = subinstr("`n'", ":", "_", .)
        if "`prefix'" != "" & substr("`term'", 1, strlen("`prefix'")) != "`prefix'" continue
        file write pfile "`id',`term'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
