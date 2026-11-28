*! prci.ado -- export the confidence interval of rdrandinf, ci() (book-local parity helper)
program define prci
    args id
    tempname C
    matrix `C' = r(CI)
    file write pfile "`id'_ci_lb,_scalar," %21.0g (`C'[1, 1]) "," _n
    file write pfile "`id'_ci_ub,_scalar," %21.0g (`C'[1, 2]) "," _n
end
