*! pq7.ado -- R's default quantile (type 7) of a variable: returns r(q)
* pq7 <var> <p> [if]
program define pq7, rclass
    syntax varname [if], p(real)
    marksample touse
    preserve
    quietly keep if `touse'
    sort `varlist'
    local n = _N
    local h = (`n' - 1) * `p' + 1
    local lo = floor(`h')
    local hi = min(`lo' + 1, `n')
    return scalar q = `varlist'[`lo'] + (`h' - `lo') * (`varlist'[`hi'] - `varlist'[`lo'])
    restore
end
