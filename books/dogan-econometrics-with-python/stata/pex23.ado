*! pex23.ado -- export chosen coefficients of the last estimation (Chapter 23 parity helper)
* pex23 <id> <term> [<term> ...]: _b[term] and _se[term] in the order given, and e(N).
program define pex23
    gettoken id 0 : 0
    foreach t of local 0 {
        file write pfile "`id',`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
