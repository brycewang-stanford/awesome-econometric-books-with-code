*! pvar.ado -- export the values of a variable (book-local parity helper)
* pvar <id> <varname> [if] [, prefix(str)]: the non-missing values, in the
* current sort order, as terms <prefix>1, <prefix>2, ... (default v).
program define pvar
    gettoken id 0 : 0
    syntax varname [if] [, prefix(string)]
    if "`prefix'" == "" local prefix v
    marksample touse
    local k = 0
    forvalues j = 1/`=_N' {
        if !`touse'[`j'] continue
        local ++k
        file write pfile "`id',`prefix'`k'," %21.0g (`varlist'[`j']) ",0" _n
    }
end
