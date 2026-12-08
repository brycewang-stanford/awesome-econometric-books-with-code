*! pchi2.ado -- pchi2 <id> <col> <row vars> [if] [, tag(str)]: Pearson chi2 of tab row col for each row var
* (tables with fewer than two rows or columns have no chi2 and are skipped, as in gffit.chi2_fit)
program define pchi2
    syntax anything [if] [, tag(string)]
    gettoken id anything : anything
    gettoken col anything : anything
    foreach v of local anything {
        quietly tab `v' `col' `if', chi2
        if r(r) >= 2 & r(c) >= 2 file write pfile "`id',chi2_`v'`tag'," %21.0g (r(chi2)) ",0" _n
    }
end
