*! q7.ado -- R's default (type 7) quantile: q7 varname [if], p(#); r(q)
program define q7, rclass
    syntax varname [if], p(real)
    preserve
    if `"`if'"' != "" quietly keep `if'
    quietly drop if missing(`varlist')
    sort `varlist'
    local n = _N
    local h = (`n' - 1)*`p' + 1
    local lo = floor(`h')
    local hi = min(`lo' + 1, `n')
    return scalar q = `varlist'[`lo'] + (`h' - `lo')*(`varlist'[`hi'] - `varlist'[`lo'])
    restore
end
