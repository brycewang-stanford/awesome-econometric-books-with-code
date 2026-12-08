*! pnl.ado -- export an nlcom result: one term "est" with r(b), r(V)
program define pnl
    args id
    tempname b V
    matrix `b' = r(b)
    matrix `V' = r(V)
    file write pfile "`id',est," %21.0g (`b'[1,1]) "," %21.0g (sqrt(`V'[1,1])) _n
end
