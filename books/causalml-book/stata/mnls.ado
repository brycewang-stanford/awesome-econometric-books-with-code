*! mnls.ado -- minimum-norm least squares for rank-deficient designs (book-local helper)
* regress drops collinear columns, and with columns that are collinear only up
* to rounding the predictions for new rows (and the "identified" coefficients)
* depend on which ones it drops. The notebooks' learner (scikit-learn's
* LinearRegression) and statsmodels keep every column and take the
* minimum-norm solution b = pinv(X)*y. This does the same: X has the constant
* first, and singular values below max(rows, columns)*epsilon times the largest
* one count as zero.
*
* mnls fit <newvar>, y(<var>) x(<varlist>)   out-of-fold predictions over the
*                                            folds in variable fold
* mnls hc3 <y> <x1> <varlist>                r(b), r(se): coefficient of x1 and
*                                            its HC3 standard error; r(rank)
program define mnls, rclass
    version 18
    gettoken what 0 : 0
    if "`what'" == "fit" {
        syntax name(name=out), y(varname) x(varlist)
        quietly gen double `out' = .
        mata: mnls_fit("`out'", "`y'", "`x'")
    }
    else {
        gettoken y 0 : 0
        mata: mnls_hc3("`y'", st_local("0"))
        return scalar b = b_
        return scalar se = se_
        return scalar rank = rank_
        scalar drop b_ se_ rank_
    }
end

mata:
real matrix mnls_pinv(real matrix X, real scalar rank)
{
    real matrix U, Vt
    real colvector s
    real scalar r

    U = X
    s = Vt = .
    _svd(U, s, Vt)
    r = sum(s :> max((rows(X), cols(X))) * epsilon(1) * max(s))
    rank = r
    return((Vt[|1,1 \ r,.|]' :/ s[|1 \ r|]') * U[|1,1 \ .,r|]')
}

void mnls_fit(string scalar out, string scalar yv, string scalar xv)
{
    real matrix X
    real colvector y, f, p, tr, te
    real scalar k, r

    y = st_data(., yv)
    f = st_data(., "fold")
    X = J(rows(y), 1, 1), st_data(., tokens(xv))
    p = J(rows(y), 1, .)
    r = .
    for (k = 1; k <= max(f); k++) {
        tr = selectindex(f :!= k)
        te = selectindex(f :== k)
        p[te] = X[te, .] * (mnls_pinv(X[tr, .], r) * y[tr])
    }
    st_store(., out, p)
}

void mnls_hc3(string scalar yv, string scalar xv)
{
    real matrix X, P
    real colvector y, b, e, h
    real scalar r

    y = st_data(., yv)
    X = J(rows(y), 1, 1), st_data(., tokens(xv))
    r = .
    P = mnls_pinv(X, r)
    b = P * y
    e = y - X * b
    h = rowsum(X :* P')
    st_numscalar("b_", b[2])
    st_numscalar("se_", sqrt(sum((P[2, .]' :* e :/ (1 :- h)):^2)))
    st_numscalar("rank_", r)
}
end
