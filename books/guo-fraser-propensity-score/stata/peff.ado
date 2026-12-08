*! peff.ado -- export the first coefficient of e(b) as a one-number effect with its SE and e(N)
* peff <id> [name]
program define peff
    args id name
    if "`name'" == "" local name effect
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    file write pfile "`id',`name'," %21.0g (`b'[1,1]) "," %21.0g (sqrt(`V'[1,1])) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
