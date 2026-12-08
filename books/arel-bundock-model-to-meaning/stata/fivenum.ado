*! fivenum.ado -- Tukey's five-number summary, as R's fivenum()
* fivenum <var>: r(f1) ... r(f5) = minimum, lower hinge, median, upper hinge, maximum
program define fivenum, rclass
    syntax varname
    preserve
    quietly keep `varlist'
    quietly drop if missing(`varlist')
    sort `varlist'
    local n = _N
    local n4 = floor((`n' + 3) / 2) / 2
    local d1 = 1
    local d2 = `n4'
    local d3 = (`n' + 1) / 2
    local d4 = `n' + 1 - `n4'
    local d5 = `n'
    forvalues j = 1/5 {
        local lo = floor(`d`j'')
        local hi = ceil(`d`j'')
        return scalar f`j' = 0.5 * (`varlist'[`lo'] + `varlist'[`hi'])
    }
    restore
end
