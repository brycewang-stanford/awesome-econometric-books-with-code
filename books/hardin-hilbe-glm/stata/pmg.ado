*! pmg.ado -- export a margins table (r(b), r(V)) as terms m1, m2, ...
* Base levels (b = 0 with no variance) are skipped.
program define pmg
    args id
    tempname b V
    matrix `b' = r(b)
    matrix `V' = r(V)
    local k = 0
    forvalues j = 1/`=colsof(`b')' {
        if `b'[1, `j'] == 0 & (`V'[`j', `j'] == 0 | missing(`V'[`j', `j'])) continue
        local ++k
        file write pfile "`id',m`k'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
end
