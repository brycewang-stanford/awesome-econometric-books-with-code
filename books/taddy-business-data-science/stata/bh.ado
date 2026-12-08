*! bh.ado -- Benjamini-Hochberg cut-off of the p-values in a variable
* bh <pvar>, q(#): r(k) discoveries (p <= cut-off) and r(cut), the largest
* p-value with p <= q * rank / N (ranks of ties: the smallest), as the
* book's fdr_cut(); missing p-values are dropped.
program define bh, rclass
    syntax varname(numeric), q(real)
    tempvar r ok
    quietly count if !missing(`varlist')
    local N = r(N)
    quietly egen double `r' = rank(`varlist') if !missing(`varlist'), track
    quietly gen byte `ok' = `varlist' <= `q' * `r' / `N' if !missing(`varlist')
    quietly summarize `varlist' if `ok' == 1, meanonly
    * the cut-off is kept in a scalar: a macro holds it rounded, and the
    * p-value at the cut-off could compare as larger than its own copy
    tempname cut
    scalar `cut' = cond(r(N) > 0, r(max), 0)
    quietly count if `varlist' <= scalar(`cut') & !missing(`varlist')
    if scalar(`cut') == 0 local k 0
    else local k = r(N)
    return scalar k = `k'
    return scalar cut = scalar(`cut')
end
