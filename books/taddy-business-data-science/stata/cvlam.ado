*! cvlam.ado -- lasso on a fixed penalty path in glmnet's scale, with K-fold CV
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
*     r(cv1se) and the matrices r(cvm), r(cvsd). A penalty at which some
*     training set has no fit (see lampath.ado) has missing cvm and is not
*     a candidate for the minimum.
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
*           rescales the weights to sum to p.
*   logit:  lassopack's -lassologit- with -lambdan- (lambda incorporates
*           1/n), whose objective is glmnet's; e(betas) holds the path.
program define cvlam, rclass
    syntax varlist(min=2 numeric) [if], Lambda(name) fold(varname) [LOGIT FREE(varlist numeric) UNSTD]
    marksample touse
    gettoken y x : varlist
    local x : list x - free
    local allx `free' `x'
    local L = rowsof(`lambda')
    quietly levelsof `fold' if `touse', local(folds)
    local K : word count `folds'
    tempname E N
    matrix `E' = J(`K', `L', .)
    matrix `N' = J(`K', 1, .)
    local i 0
    foreach k of local folds {
        local ++i
        quietly count if `touse' & `fold' == `k'
        matrix `N'[`i', 1] = r(N)
        lampath `y' `free' `x' if `touse' & `fold' != `k', lambda(`lambda') `logit' free(`free') `unstd'
        tempvar te
        quietly gen byte `te' = `touse' & `fold' == `k'
        mata: _cvlam_err("`y'", "`allx'", "`te'", "`logit'" != "", `i', "`E'")
        drop `te'
    }
    mata: _cvlam_sum("`E'", "`N'")
    local imin = r(imin)
    local i1se = r(i1se)
    return scalar imin = `imin'
    return scalar i1se = `i1se'
    return scalar lmin = `lambda'[`imin', 1]
    return scalar l1se = `lambda'[`i1se', 1]
    return scalar cvmin = r(cvmin)
    return scalar cv1se = r(cv1se)
    return matrix cvm = _CVM
    return matrix cvsd = _CVSD
end

mata:
void _cvlam_err(string scalar y, string scalar xs, string scalar te, real scalar logit,
                real scalar i, string scalar Ename)
{
    real matrix B, X, eta, E, P
    real colvector yv
    real rowvector err
    B = st_matrix("_LB")
    X = st_data(., tokens(xs), te)
    yv = st_data(., y, te)
    eta = X * B[., 1..cols(B)-1]' :+ B[., cols(B)]'
    if (logit) {
        err = J(1, cols(eta), .)
        for (j = 1; j <= cols(eta); j++) {
            P = 1 :/ (1 :+ exp(-eta[., j]))
            P = P :* (P :>= 1e-5) :+ 1e-5 :* (P :< 1e-5)
            P = P :* (P :<= 1 - 1e-5) :+ (1 - 1e-5) :* (P :> 1 - 1e-5)
            err[j] = -2 * mean(yv :* ln(P) :+ (1 :- yv) :* ln(1 :- P))
        }
    }
    else {
        err = colsum((yv :- eta):^2) / rows(yv)
    }
    for (j = 1; j <= cols(err); j++) if (hasmissing(B[j, .])) err[j] = .
    E = st_matrix(Ename)
    E[i, .] = err
    st_matrix(Ename, E)
}

void _cvlam_sum(string scalar Ename, string scalar Nname)
{
    real matrix E
    real colvector w
    real rowvector cvm, cvsd
    real scalar K, imin, i1se, j
    E = st_matrix(Ename)
    w = st_matrix(Nname)
    w = w / sum(w)
    K = rows(E)
    cvm = w' * E
    cvsd = sqrt((w' * ((E :- cvm):^2)) / (K - 1))
    for (j = 1; j <= cols(cvm); j++) {
        if (colmissing(E[., j]) > 0) {
            cvm[j] = .
            cvsd[j] = .
        }
    }
    imin = 1
    for (j = 2; j <= cols(cvm); j++) if (cvm[j] < cvm[imin]) imin = j
    i1se = imin
    for (j = 1; j <= cols(cvm); j++) {
        if (cvm[j] <= cvm[imin] + cvsd[imin]) {
            i1se = j
            break
        }
    }
    st_rclear()
    st_numscalar("r(imin)", imin)
    st_numscalar("r(i1se)", i1se)
    st_numscalar("r(cvmin)", cvm[imin])
    st_numscalar("r(cv1se)", cvm[i1se])
    st_matrix("_CVM", cvm')
    st_matrix("_CVSD", cvsd')
}
end
