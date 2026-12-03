*! ptab.ado -- export R's prop.table(table(row, col)) (book-local parity helper)
* ptab <id> <row> [<col>] [if] [, missing]: the joint proportions in row-major
* order, terms p1, p2, ...
program define ptab
    gettoken id 0 : 0
    syntax varlist(min=1 max=2) [if] [, MISSing]
    marksample touse, novarlist
    tempname M
    quietly tabulate `varlist' if `touse', matcell(`M') `missing'
    local tot = r(N)
    local k = 0
    forvalues i = 1/`=rowsof(`M')' {
        forvalues j = 1/`=colsof(`M')' {
            local ++k
            file write pfile "`id',p`k'," %21.0g (`M'[`i',`j']/`tot') ",0" _n
        }
    }
end
