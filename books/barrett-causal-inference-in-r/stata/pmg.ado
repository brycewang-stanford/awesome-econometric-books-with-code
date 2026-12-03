*! pmg.ado -- export the rows of r(table) after margins: pmg <id> [first]
* terms est1, est2, ... with b and se; `first' starts the numbering. Base
* levels of factor variables (b = 0, se missing) are skipped.
program define pmg
    args id first
    if "`first'" == "" local first 1
    tempname T
    matrix `T' = r(table)
    local k = colsof(`T')
    local t = `first'
    forvalues j = 1/`k' {
        if missing(`T'[2,`j']) & `T'[1,`j'] == 0 continue
        file write pfile "`id',est`t'," %21.0g (`T'[1,`j']) "," %21.0g (`T'[2,`j']) _n
        local ++t
    }
end
