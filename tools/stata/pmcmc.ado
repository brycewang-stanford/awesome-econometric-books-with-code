*! pmcmc.ado -- StatsPAI parity helper (see tools/stata/README)
* pmcmc <id> [, params(<spec>)]: after bayes: or bayesmh, run bayesstats
* summary (all parameters, or the ones in params()) and write one row per
* parameter: b = posterior mean, se = its Monte Carlo standard error (MCSE).
* tools/compare.py reads these rows for the ids listed in PARITY_MCMC.
* A parameter of the first equation, or of no equation, is written by its
* name (x, _cons, sigma2); others as eq:name.
program define pmcmc
    syntax name(name=id) [, PARAMs(string asis)]
    quietly bayesstats summary `params'
    tempname S
    matrix `S' = r(summary)
    local names : rownames `S'
    local eqs   : roweq `S'
    local first : word 1 of `eqs'
    local k = rowsof(`S')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if !("`e'" == "_" | "`e'" == "`first'") local nm "`e':`nm'"
        file write pfile "`id',`nm'," %21.0g (`S'[`j', 1]) "," %21.0g (`S'[`j', 3]) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
