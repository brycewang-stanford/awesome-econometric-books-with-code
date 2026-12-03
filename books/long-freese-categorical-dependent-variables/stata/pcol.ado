*! pcol.ado -- export one column of a matrix: terms m1, m2, ... (row order)
* pcol <id> <matrix> <column name or number> [<column of standard errors>]
* Rows whose value is missing (.z rows of mchange) are skipped.
program define pcol
    args id M col secol
    tempname A
    matrix `A' = `M'
    local c = cond(real("`col'") < ., real("`col'"), colnumb(`A', "`col'"))
    if "`secol'" != "" local s = cond(real("`secol'") < ., real("`secol'"), colnumb(`A', "`secol'"))
    local k = 0
    forvalues i = 1/`=rowsof(`A')' {
        if missing(`A'[`i', `c']) continue
        local ++k
        local se = 0
        if "`secol'" != "" local se = `A'[`i', `s']
        file write pfile "`id',m`k'," %21.0g (`A'[`i', `c']) "," %21.0g (`se') _n
    }
end
