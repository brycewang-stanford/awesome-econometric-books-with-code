*! pgm.ado -- export R's tapply(y, by, mean) (book-local parity helper)
* pgm <id> <y> <by> [if]: per level of by (sorted), the mean (sd) of y and N,
* terms m1, n1, m2, n2, ... Missing values of y are dropped.
program define pgm
    gettoken id 0 : 0
    gettoken y 0 : 0
    gettoken by 0 : 0
    syntax [if]
    marksample touse, novarlist
    quietly levelsof `by' if `touse' & !missing(`y'), local(levels)
    local j = 0
    foreach lev of local levels {
        local ++j
        capture confirm string variable `by'
        if _rc quietly summarize `y' if `touse' & `by' == `lev'
        else quietly summarize `y' if `touse' & `by' == `"`lev'"'
        file write pfile "`id',m`j'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        file write pfile "`id',n`j'," %21.0g (r(N)) ",0" _n
    }
end
