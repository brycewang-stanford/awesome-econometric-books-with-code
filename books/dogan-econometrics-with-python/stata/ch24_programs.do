* Programs of the Chapter 24 reference runs (ch24.do, ch24_vl.do).

capture program drop zin
program define zin
    * zin newvar = expression: standardised with in-sample mean and sd
    gettoken v 0 : 0
    gettoken eq 0 : 0, parse("=")
    quietly gen double `v' = `0'
    quietly summarize `v' if insample
    quietly replace `v' = (`v' - r(mean))/r(sd)
end

capture program drop rmspe
program define rmspe, rclass
    * rmspe <prediction>: in-sample and out-of-sample root MSPE
    tempvar e2
    quietly gen double `e2' = (testscore - `1')^2
    quietly summarize `e2' if insample
    return scalar in = sqrt(r(mean))
    quietly summarize `e2' if !insample
    return scalar oos = sqrt(r(mean))
end

* ---- cross-validation: SSE of the held-out folds, one column per candidate ----
capture program drop cv_ols
program define cv_ols, rclass
    syntax varlist
    tempvar p
    scalar sse = 0
    forvalues k = 1/10 {
        quietly regress testscore `varlist' if insample & fold != `k'
        quietly predict double `p' if fold == `k', xb
        quietly replace `p' = (testscore - `p')^2
        quietly summarize `p' if fold == `k'
        scalar sse = sse + r(sum)
        drop `p'
    }
    return scalar cv = sqrt(sse/1966)
end

capture program drop cv_pcr
program define cv_pcr, rclass
    syntax varlist, pmax(integer)
    matrix S = J(1, `pmax', 0)
    tempvar tr te
    forvalues k = 1/10 {
        quietly gen byte `tr' = insample & fold != `k'
        quietly gen byte `te' = fold == `k'
        mata: st_matrix("S", st_matrix("S") + pcr_sse("`varlist'", "`tr'", "`te'", `pmax'))
        drop `tr' `te'
    }
    matrix S = S/1966
    return matrix mspe = S
end

capture program drop cv_pen
program define cv_pen, rclass
    * cv_pen varlist, grid(matrix of lasso penalties)
    syntax varlist, grid(name)
    local G = colsof(`grid')
    matrix S = J(1, `G', 0)
    forvalues k = 1/10 {
        quietly count if insample & fold != `k'
        local n = r(N)
        * the grid decreases, as Stata's lambda list must; ID j is grid point j
        local lams
        forvalues j = 1/`G' {
            local lams `lams' `=`grid'[1, `j']/(2*sqrt(`n'*(`n' - 1)))'
        }
        quietly lasso linear testscore `varlist' if insample & fold != `k', ///
            selection(none) lambda(`lams') stop(0)
        forvalues j = 1/`G' {
            quietly lassoselect id = `j'
            quietly predict double ph if fold == `k', penalized
            quietly replace ph = (testscore - ph)^2
            quietly summarize ph if fold == `k'
            matrix S[1, `j'] = S[1, `j'] + r(sum)
            drop ph
        }
    }
    matrix S = S/1966
    return matrix mspe = S
end


capture mata: mata drop ridge_sse()
capture mata: mata drop pcr_sse()
mata:
// SSE of the held-out rows (testvar) of ridge fits on the training rows
// (trainvar), one per penalty in P
real rowvector ridge_sse(string scalar xv, string scalar trainvar,
                         string scalar testvar, real rowvector P)
{
    real matrix X, Xt, Z, V
    real rowvector c, s, d, out
    real colvector y, yt, zy, b, e
    real scalar ybar, j
    st_view(X = ., ., xv, trainvar)
    st_view(y = ., ., "testscore", trainvar)
    st_view(Xt = ., ., xv, testvar)
    st_view(yt = ., ., "testscore", testvar)
    c = mean(X)
    s = sqrt(colsum((X :- c):^2) :/ (rows(X) - 1))
    Z = (X :- c) :/ s
    ybar = mean(y)
    symeigensystem(cross(Z, Z), V = ., d = .)
    zy = V' * cross(Z, y :- ybar)
    Z = (Xt :- c) :/ s
    out = J(1, cols(P), .)
    for (j = 1; j <= cols(P); j++) {
        b = V * (zy :/ (d' :+ P[j]))
        e = yt :- ybar :- Z * b
        out[j] = cross(e, e)
    }
    return(out)
}

// SSE of the held-out rows of principal components regressions with
// 1, ..., pmax components of the training rows (the same computation as
// pca, predict ..., score and regress, here once per fold)
real rowvector pcr_sse(string scalar xv, string scalar trainvar,
                       string scalar testvar, real scalar pmax)
{
    real matrix X, Xt, Z, V, T, Tt
    real rowvector c, s, d, g, out
    real colvector y, yt, e
    real scalar ybar, p
    st_view(X = ., ., xv, trainvar)
    st_view(y = ., ., "testscore", trainvar)
    st_view(Xt = ., ., xv, testvar)
    st_view(yt = ., ., "testscore", testvar)
    c = mean(X)
    s = sqrt(colsum((X :- c):^2) :/ (rows(X) - 1))
    Z = (X :- c) :/ s
    ybar = mean(y)
    symeigensystem(cross(Z, Z), V = ., d = .)
    T = Z * V[., 1..pmax]
    g = (cross(T, y :- ybar) :/ colsum(T:^2)')'
    Tt = ((Xt :- c) :/ s) * V[., 1..pmax]
    e = yt :- ybar
    out = J(1, pmax, .)
    for (p = 1; p <= pmax; p++) {
        e = e - Tt[., p] * g[p]
        out[p] = cross(e, e)
    }
    return(out)
}
end

capture program drop cv_ridge
program define cv_ridge, rclass
    syntax varlist, grid(name)
    matrix S = J(1, colsof(`grid'), 0)
    tempvar tr te
    forvalues k = 1/10 {
        quietly gen byte `tr' = insample & fold != `k'
        quietly gen byte `te' = fold == `k'
        mata: st_matrix("S", st_matrix("S") + ridge_sse("`varlist'", "`tr'", "`te'", st_matrix("`grid'")))
        drop `tr' `te'
    }
    matrix S = S/1966
    return matrix mspe = S
end

capture program drop fit_ridge
program define fit_ridge, rclass
    syntax varlist, penalty(real)
    tempvar oos
    quietly gen byte `oos' = !insample
    mata: st_numscalar("r_in", sqrt(ridge_sse("`varlist'", "insample", "insample", `penalty')/1966))
    mata: st_numscalar("r_oos", sqrt(ridge_sse("`varlist'", "insample", "`oos'", `penalty')/1966))
    return scalar in = r_in
    return scalar oos = r_oos
end

capture program drop fit_pen
program define fit_pen, rclass
    * fit_pen varlist, penalty(#): the lasso on the estimation sample
    syntax varlist, penalty(real)
    quietly lasso linear testscore `varlist' if insample, selection(none) ///
        lambda(`=`penalty'/(2*sqrt(1966*1965))') stop(0) tolerance(1e-10)
    quietly lassoselect id = 1
    local nz = colsof(e(b)) - 1
    quietly predict double ph, penalized
    rmspe ph
    return scalar nonzero = `nz'
    return scalar in = r(in)
    return scalar oos = r(oos)
    drop ph
end

capture program drop fit_pcr
program define fit_pcr, rclass
    syntax varlist, p(integer)
    quietly pca `varlist' if insample, components(`p')
    quietly predict double pc1-pc`p', score
    quietly regress testscore pc1-pc`p' if insample
    quietly predict double ph, xb
    rmspe ph
    return scalar in = r(in)
    return scalar oos = r(oos)
    drop ph pc1-pc`p'
end

capture program drop argmin
program define argmin, rclass
    * argmin <row matrix>: position of the smallest element
    local best = 1
    forvalues j = 2/`=colsof(`1')' {
        if `1'[1, `j'] < `1'[1, `best'] local best = `j'
    }
    return scalar j = `best'
end

capture program drop ppath
program define ppath
    * ppath <id> <prefix> <matrix of MSPE> [<offset>]: export the root MSPE
    * path, terms named <prefix><offset + j>
    local off = cond("`4'" == "", 0, 0`4')
    forvalues j = 1/`=colsof(`3')' {
        pnum `1' `2'`=`off' + `j'' sqrt(`3'[1,`j'])
    }
end


capture program drop lasso_grid
program define lasso_grid
    * lasso_grid varlist: matrix LG, the first 75 points of sp.shrinkage's default lasso grid
    syntax varlist
    mata: st_view(Z = ., ., "`varlist'", "insample")
    mata: st_view(y = ., ., "testscore", "insample")
    mata: st_numscalar("top", 2*max(abs((Z :- mean(Z))' * (y :- mean(y)))))
    matrix LG = J(1, 75, .)
    forvalues j = 1/75 {
        matrix LG[1, `j'] = 10^(log10(top) - 3*(`j' - 1)/99)
    }
end
