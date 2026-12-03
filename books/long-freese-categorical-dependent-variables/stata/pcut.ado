*! pcut.ado -- export the cut points of ologit / oprobit: terms cut1, cut2, ...
program define pcut
    args id
    local k = 1
    while 1 {
        capture local b = _b[/cut`k']
        if _rc continue, break
        local s = _se[/cut`k']
        file write pfile "`id',cut`k'," %21.0g (`b') "," %21.0g (`s') _n
        local ++k
    }
end
