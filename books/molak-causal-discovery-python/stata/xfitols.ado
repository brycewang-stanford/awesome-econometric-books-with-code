*! xfitols: out-of-fold OLS (or logit) predictions over the folds in variable fold
program define xfitols
    version 18
    * xfitols <newvar> <y> <x...> [if], [logit]
    syntax namelist(min=2) [if] [, logit]
    gettoken out rest : namelist
    gettoken y x : rest
    marksample touse, novarlist
    quietly summarize fold
    local K = r(max)
    quietly gen double `out' = .
    forvalues k = 1/`K' {
        capture drop xf_p
        if "`logit'" == "" {
            quietly regress `y' `x' if fold != `k' & `touse'
            quietly predict double xf_p if fold == `k'
        }
        else {
            quietly logit `y' `x' if fold != `k' & `touse'
            quietly predict double xf_p if fold == `k', pr
        }
        quietly replace `out' = xf_p if fold == `k'
    }
    drop xf_p
end
