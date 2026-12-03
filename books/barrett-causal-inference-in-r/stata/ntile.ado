*! ntile.ado -- dplyr::ntile: ntile newvar = var, n(#)
* bins of almost equal size by rank (ties in order of the data), larger bins first
program define ntile
    syntax newvarname =exp, n(integer)
    tempvar x r o
    quietly gen double `x' `exp'
    quietly gen long `o' = _n
    sort `x' `o'
    quietly gen long `r' = _n
    local len = _N
    local larger = ceil(`len'/`n')
    local smaller = floor(`len'/`n')
    local nl = mod(`len', `n')
    local thr = `larger'*`nl'
    quietly gen long `varlist' = floor(cond(`r' <= `thr', (`r' + `larger' - 1)/`larger', ///
        (`r' - `thr' + `smaller' - 1)/`smaller' + `nl'))
    sort `o'
end
