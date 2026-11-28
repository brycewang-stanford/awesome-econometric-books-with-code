*! prmc.ado -- export rdmc / rdms (book-local parity helper)
* Per column of e(coefs): coefficient (robust s.e.), h_l, h_r, N_h
* (missing entries, e.g. the bandwidth of the weighted estimate, as 0).
program define prmc
    args id
    tempname C S H N
    matrix `C' = e(coefs)
    matrix `S' = e(SE_rb)
    matrix `H' = e(H)
    matrix `N' = e(sampsis)
    local names : colnames `C'
    forvalues j = 1/`=colsof(`C')' {
        local se = `S'[1, `j']
        * rdmc keeps the s.e. of the weighted estimate in e(se_weight_rb)
        if "`: word `j' of `names''" == "weighted" & missing(`se') local se = e(se_weight_rb)
        file write pfile "`id',coef`j'," %21.0g (`C'[1, `j']) "," %21.0g (`se') _n
        file write pfile "`id',h_l`j'," %21.0g (cond(missing(`H'[1, `j']), 0, `H'[1, `j'])) ",0" _n
        file write pfile "`id',h_r`j'," %21.0g (cond(missing(`H'[2, `j']), 0, `H'[2, `j'])) ",0" _n
        file write pfile "`id',N_h`j'," %21.0g (`N'[1, `j'] + `N'[2, `j']) ",0" _n
    }
end
