*! pnl.ado -- export an nlcom result (r(b), r(V)): terms est1, est2, ...
program define pnl
    args id
    tempname b V
    matrix `b' = r(b)
    matrix `V' = r(V)
    forvalues j = 1/`=colsof(`b')' {
        file write pfile "`id',est`j'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
end
