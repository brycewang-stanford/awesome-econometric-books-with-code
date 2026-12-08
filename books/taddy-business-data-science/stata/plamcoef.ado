*! plamcoef.ado -- export the non-zero coefficients of one row of _LB (see lampath.ado)
* plamcoef <id>, row(#): one line per non-zero coefficient, named after its
* variable; the constant is written as "intercept".
program define plamcoef
    syntax name(name=id), row(integer)
    local names : colnames _LB
    local c 0
    foreach v of local names {
        local ++c
        local b = _LB[`row', `c']
        if `b' == 0 continue
        local nm = cond("`v'" == "_cons", "intercept", "`v'")
        file write pfile "`id',`nm'," %21.0g (`b') ",0" _n
    }
end
