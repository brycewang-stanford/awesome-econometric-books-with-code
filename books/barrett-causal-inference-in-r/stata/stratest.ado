*! stratest.ado -- the book's stratified estimate: stratest y treat strata, ret
* mean over strata of mean(y | treat = 1) - mean(y | treat = 0); r(est)
program define stratest, rclass
    syntax varlist(min=3)
    gettoken y rest : varlist
    gettoken t strata : rest
    preserve
    quietly collapse (mean) `y', by(`strata' `t')
    quietly reshape wide `y', i(`strata') j(`t')
    quietly gen double diff = `y'1 - `y'0
    quietly summarize diff
    return scalar est = r(mean)
    restore
end
