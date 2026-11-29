*! pate.ado -- export the effect (and control-arm mean, if present) of teffects
* pate <id> [nopom]: terms ATE, POM0 = first two entries of e(b), then N.
program define pate
    args id nopom
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    file write pfile "`id',ATE," %21.0g (`b'[1, 1]) "," %21.0g (sqrt(`V'[1, 1])) _n
    if "`nopom'" == "" file write pfile "`id',POM0," %21.0g (`b'[1, 2]) "," %21.0g (sqrt(`V'[2, 2])) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
