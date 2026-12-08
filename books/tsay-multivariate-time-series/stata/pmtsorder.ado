*! pmtsorder.ado -- the criteria of MTS VARorder after varsoc (book-local)
* pmtsorder <id> <k> <n>: from the LL of r(stats) on the common sample,
* ln|Sigma_p| = -2 LL/Tc - k(1+ln 2pi), AIC = ln|Sigma_p| + 2 p k^2/n,
* BIC = ... + ln(n) p k^2/n, HQ = ... + 2 ln(ln n) p k^2/n.
program define pmtsorder
    args id k n
    tempname S
    matrix `S' = r(stats)
    local R = rowsof(`S')
    local tc = `n' - `S'[`R',1]
    forvalues r = 1/`R' {
        local lag = `S'[`r',1]
        local lnd = -2*`S'[`r',2]/`tc' - `k'*(1+ln(2*_pi))
        local np = `lag'*`k'*`k'
        pnum `id' AIC_`lag' `lnd'+2*`np'/`n' BIC_`lag' `lnd'+ln(`n')*`np'/`n' HQ_`lag' `lnd'+2*ln(ln(`n'))*`np'/`n'
    }
end
