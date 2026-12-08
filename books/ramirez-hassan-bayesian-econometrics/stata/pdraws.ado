*! pdraws.ado -- mean and Monte Carlo s.e. of independent draws, one row per variable
* pdraws <id> <varlist> [, names(<names>)]: the draws are the observations;
* writes b = mean, se = sd / sqrt(N), read by tools/compare.py through PARITY_MCMC.
program define pdraws
    syntax anything(name=args) [, NAMes(string)]
    gettoken id vars : args
    local j 0
    foreach v of varlist `vars' {
        local ++j
        quietly summarize `v'
        local nm : word `j' of `names'
        if "`nm'" == "" local nm `v'
        file write pfile "`id',`nm'," %21.0g (r(mean)) "," %21.0g (r(sd) / sqrt(r(N))) _n
    }
end
