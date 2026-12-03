*! pcol.ado -- export a statistic of y by groups (book-local parity helper)
* pcol <id> <stat> <y> [if], by(varlist) [prefix(str)]: collapse (stat) y by the
* groups (rows with a missing group or a missing y are dropped first), sort by
* the groups and write the values as terms <prefix>1, <prefix>2, ... (default v).
* stat is any collapse statistic (mean, sd, count, min, max, sum, ...) or var.
* Groups whose statistic is missing (the sd of a single value) are skipped.
program define pcol
    gettoken id 0 : 0
    gettoken stat 0 : 0
    syntax varname [if], by(varlist) [prefix(string)]
    if "`prefix'" == "" local prefix v
    preserve
    marksample touse
    markout `touse' `by', strok
    quietly keep if `touse'
    local cs = cond("`stat'" == "var", "sd", "`stat'")
    tempvar out
    quietly collapse (`cs') `out' = `varlist', by(`by')
    if "`stat'" == "var" quietly replace `out' = `out'^2
    sort `by'
    local k = 0
    forvalues j = 1/`=_N' {
        if missing(`out'[`j']) continue
        local ++k
        file write pfile "`id',`prefix'`k'," %21.0g (`out'[`j']) ",0" _n
    }
    restore
end
