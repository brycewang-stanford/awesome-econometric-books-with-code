*! pglm.ado -- export a glm fit: the coefficients of the first equation (as pex),
* then the deviance, the Pearson chi2 and the log likelihood as extra terms.
* Option noll leaves out the log likelihood (grouped binomial: StatsPAI's
* log likelihood omits the binomial coefficients).
program define pglm
    syntax name(name=id) [, noll]
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    local eq : word 1 of `eqs'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if "`e'" != "`eq'" continue
        local bj = `b'[1, `j']
        local sj = sqrt(`V'[`j', `j'])
        if (`bj' == 0 & (`sj' == 0 | missing(`sj'))) continue
        file write pfile "`id',`nm'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',deviance," %21.0g (e(deviance)) ",0" _n
    file write pfile "`id',pearson," %21.0g (e(deviance_p)) ",0" _n
    if "`ll'" == "" & !missing(e(ll)) file write pfile "`id',ll," %21.0g (e(ll)) ",0" _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
