*! pterm.ado -- export chosen terms of the last estimation (b, se) and e(N)
* pterm <id> <term> [<term> ...]: for fits whose other terms are zero up to
* rounding (a constant of 1e-15 that a relative comparison cannot judge).
program define pterm
    gettoken id 0 : 0
    foreach t of local 0 {
        file write pfile "`id',`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
