*! synthw.ado -- donor weights of synth for a given V, not rounded (book-local helper)
* synth rounds the donor weights to three decimals before it reports them and
* before it builds the synthetic outcome. This solves the same problem with
* synth's own solver (the plug-in synthopt, installed with synth) at a tighter
* tolerance and keeps the full precision.
*
* synthw <treated row> <X> <V>
*   X: units x predictors; V: 1 x predictors, summing to one. As in synth the
*   predictors are divided by their standard deviation over all units.
*   Returns r(w), 1 x (units - 1), donors in the order of the rows of X, and
*   r(loss), the minimized (x1 - X0 w)'V(x1 - X0 w).
program define synthw, rclass
    version 18
    args i X V
    tempname H c A l u w one bd marg maxit sig
    mata: _synthw_setup(`i', "`X'", "`V'", "`H'", "`c'")
    local J = rowsof(`c')
    matrix `A' = J(1, `J', 1)
    matrix `l' = J(`J', 1, 0)
    matrix `u' = J(`J', 1, 1)
    matrix `w' = `l'
    matrix `one' = 1
    matrix `bd' = 10
    matrix `marg' = .00005
    matrix `maxit' = 10000
    matrix `sig' = 12
    quietly plugin call synthopt, `c' `H' `A' `one' `l' `u' `bd' `marg' `maxit' `sig' `w'
    mata: _synthw_loss(`i', "`X'", "`V'", "`w'")
    return scalar loss = _synthw_l
    scalar drop _synthw_l
    matrix `w' = `w''
    return matrix w = `w'
end

program synthopt, plugin

mata:
void _synthw_parts(real scalar i, string scalar Xn, real colvector x1, real matrix X0)
{
    real matrix X
    X = st_matrix(Xn)
    X = X :/ sqrt(diagonal(variance(X)))'
    x1 = X[i, .]'
    X0 = select(X, (1::rows(X)) :!= i)'
}
void _synthw_setup(real scalar i, string scalar Xn, string scalar Vn, string scalar Hn, string scalar cn)
{
    real colvector x1
    real matrix X0, V
    _synthw_parts(i, Xn, x1 = ., X0 = .)
    V = diag(st_matrix(Vn))
    st_matrix(Hn, X0' * V * X0)
    st_matrix(cn, -(x1' * V * X0)')
}
void _synthw_loss(real scalar i, string scalar Xn, string scalar Vn, string scalar wn)
{
    real colvector x1, e
    real matrix X0
    _synthw_parts(i, Xn, x1 = ., X0 = .)
    e = x1 - X0 * st_matrix(wn)
    st_numscalar("_synthw_l", e' * diag(st_matrix(Vn)) * e)
}
end
