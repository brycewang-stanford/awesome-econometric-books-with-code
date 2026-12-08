*! lampath.ado -- lasso path at given penalties in glmnet's scale (see cvlam.ado)
*
* lampath depvar indepvars [if], lambda(matname) [logit free(varlist) unstd]
*     Fits the whole path on the sample and leaves the coefficients in the
*     matrix _LB (one row per penalty; columns: indepvars, then _cons), in
*     the original units of the variables.
*
* cvlam depvar indepvars [if], lambda(matname) fold(varname) [logit free(varlist) unstd]
*     Fits the path on every training set (all folds but one) and evaluates
*     it on the left-out fold: mean squared error (linear) or binomial
*     deviance with probabilities held in [1e-5, 1 - 1e-5] (logit), averaged
*     within fold; cvm is the fold means weighted by fold size, cvsd their
*     weighted standard error, as R's cv.glmnet and sp.glmnet.
*     Returns r(imin), r(i1se) (row of lambda()), r(lmin), r(l1se), r(cvmin),
*     r(cv1se) and the matrices r(cvm), r(cvsd).
*
* lambda(): a column vector of penalties, decreasing, in glmnet's scale:
* (1/2n) RSS + lambda sum_j v_j |b_j| (linear) or -loglik/n + lambda ...
* (logit), on standardized regressors (sd with divisor n).
*   linear: Stata's -lasso linear-, which uses this scale; free() variables
*           are Stata's always-included variables. glmnet rescales the
*           penalty factors to sum to the number of regressors p, so with f
*           free variables the others get p/(p - f): Stata's lambda is
*           multiplied by that. unstd: no standardization (glmnet's
*           standardize = FALSE): penalty weights w_j = 1/sd_j (1 for the
*           free variables), and Stata's lambda is glmnet's times
*           (f + sum of the w_j of the penalized)/(p - f), because Stata
*           rescales the weights to sum to p (times p/pK when only pK of
*           the p regressors vary in the sample and are not exact
*           duplicates of another: Stata's lasso drops those).
*   logit:  lassopack's -lassologit- with -lambdan- (lambda incorporates
*           1/n), whose objective is glmnet's; e(betas) holds the path.
*           Its default tolopt() is kept: tolopt(1e-12) is three times
*           slower and moves the fitted probabilities by less than 1e-4.
program define lampath
    syntax varlist(min=2 numeric) [if], Lambda(name) [LOGIT FREE(varlist numeric) UNSTD]
    marksample touse
    gettoken y x : varlist
    local x : list x - free
    local allx `free' `x'
    local p : word count `allx'
    local f : word count `free'
    local L = rowsof(`lambda')
    tempname B lam W
    matrix `B' = J(`L', `p' + 1, 0)
    matrix colnames `B' = `allx' _cons
    * regressors constant in this sample get coefficient 0 and are not passed
    * on (glmnet leaves them out too, but counts them in p when it rescales
    * the penalty factors)
    local xall `x'
    local x
    foreach v of local xall {
        quietly summarize `v' if `touse'
        if r(sd) > 0 & r(sd) < . local x `x' `v'
    }
    local pS = `f' + `: word count `x''
    if "`logit'" != "" {
        if "`free'`unstd'" != "" {
            di as err "cvlam: free() and unstd are implemented for linear models only"
            exit 198
        }
        local lams
        forvalues j = 1/`L' {
            local lams `lams' `=`lambda'[`j', 1]'
        }
        quietly lassologit `y' `x' if `touse', lambda(`lams') lambdan tolzero(1e-15)
        matrix `lam' = e(betas)
        local names : colnames `lam'
        local c 0
        foreach v of local names {
            local ++c
            local pos : list posof "`v'" in allx
            if "`v'" == "_cons" local pos = `p' + 1
            forvalues j = 1/`L' {
                matrix `B'[`j', `pos'] = `lam'[`j', `c']
            }
        }
        matrix _LB = `B'
        exit
    }
    * linear: Stata's lasso
    local scale = `p' / (`p' - `f')
    local wopt
    if "`unstd'" != "" {
        matrix `W' = J(1, `pS', 1)
        matrix colnames `W' = `free' `x'
        * -lasso- drops regressors that duplicate another one exactly
        * (beer's description words that coincide with a brand dummy);
        * a fit at the largest penalty tells which it keeps
        local fr0
        if `f' > 0 local fr0 (`free')
        quietly lasso linear `y' `fr0' `x' if `touse', selection(none) lambda(`=`lambda'[1, 1]')
        local kept `e(allvars)'
        local sw 0
        local pK `f'
        local j `f'
        foreach v of local x {
            local ++j
            quietly summarize `v' if `touse'
            matrix `W'[1, `j'] = 1 / (r(sd) * sqrt((r(N) - 1) / r(N)))
            if `: list v in kept' {
                local sw = `sw' + `W'[1, `j']
                local ++pK
            }
        }
        * Stata scales the weights of the regressors it keeps (free
        * variables' included, set to 1) to sum to their number
        local scale = `p' / (`p' - `f') * (`f' + `sw') / `pK'
        local wopt penaltywt(`W')
    }
    local lams
    forvalues j = 1/`L' {
        local lams `lams' `=`lambda'[`j', 1] * `scale''
    }
    local fr
    if `f' > 0 local fr (`free')
    quietly lasso linear `y' `fr' `x' if `touse', selection(none) lambda(`lams') stop(0) tolerance(1e-12) `wopt'
    * with nearly collinear regressors (calhomes.R's interactions) the
    * coefficient criterion may not be met within Stata's 100,000 iterations
    * at the smallest penalties, and the path stops early; then refit with
    * the criterion on the relative change in the deviance
    if e(n_lambda) < `L' {
        di as txt "lampath: path stopped at `e(n_lambda)' of `L' penalties; refit with dtolerance(1e-13)"
        quietly lasso linear `y' `fr' `x' if `touse', selection(none) lambda(`lams') stop(0) dtolerance(1e-13) `wopt'
    }
    * if it still stops early (a training set of 13 years and 16 nearly
    * collinear regions in basque.R, where the fit is close to saturated),
    * the remaining penalties get missing coefficients: cvlam then leaves
    * them out of the CV minimum
    local nl = e(n_lambda)
    if `nl' < `L' {
        di as txt "lampath: no fit at penalties `=`nl'+1'-`L' (left missing)"
        forvalues j = `=`nl'+1'/`L' {
            forvalues c = 1/`=`p'+1' {
                matrix `B'[`j', `c'] = .
            }
        }
    }
    forvalues j = 1/`nl' {
        quietly lassoselect id = `j'
        quietly lassocoef, display(coef, penalized) nolegend
        matrix `lam' = r(coef)
        local names : rownames `lam'
        local c 0
        foreach v of local names {
            local ++c
            local pos : list posof "`v'" in allx
            if "`v'" == "_cons" local pos = `p' + 1
            matrix `B'[`j', `pos'] = `lam'[`c', 1]
        }
    }
    matrix _LB = `B'
end

