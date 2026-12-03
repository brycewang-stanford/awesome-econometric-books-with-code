*! pall.ado -- export every coefficient of e(b), all equations: terms m1, m2, ...
* Base levels and omitted terms (b = 0 with no variance) are skipped.
program define pall
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local k = 0
    forvalues j = 1/`=colsof(`b')' {
        if `b'[1, `j'] == 0 & (`V'[`j', `j'] == 0 | missing(`V'[`j', `j'])) continue
        local ++k
        file write pfile "`id',m`k'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
end
