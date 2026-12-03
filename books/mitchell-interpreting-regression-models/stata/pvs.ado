*! pvs.ado -- export the comparisons of the last pwcompare / margins, pwcompare:
* terms m1, m2, ... from r(b_vs) and r(V_vs)
program define pvs
    args id
    tempname b V
    matrix `b' = r(b_vs)
    matrix `V' = r(V_vs)
    forvalues j = 1/`=colsof(`b')' {
        file write pfile "`id',m`j'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
end
