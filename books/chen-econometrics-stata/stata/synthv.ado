*! synthv.ado -- synth, nested with a wider search for the predictor weights V (book-local helper)
* synth, nested starts ml from one V (three with allopt) and stops at a local
* minimum of the pre-treatment MSPE. synthv minimizes the same criterion over
* the same V, with synth's own solver (the plug-in synthopt, installed with
* synth) for the donor weights W(V), but starts from many points: it draws
* log10(V) uniformly on [-8, 0] (largest weight 1), keeps the best `keep' of `draws' draws and runs
* Nelder-Mead from each, again from the end point until the MSPE stops falling.
* The weights are not rounded.
*
* synthv <treated row> <X> <Y> [, draws() keep() seed()]
*   X: units x predictors; Y: units x pre-treatment years, same row order.
*   As in synth the predictors are divided by their standard deviation over all
*   units. Returns r(w), 1 x (units - 1); r(v), 1 x predictors, summing to one;
*   r(mspe).
program define synthv, rclass
    version 18
    syntax anything [, draws(integer 1000) keep(integer 12) seed(integer 1)]
    gettoken i rest : anything
    gettoken X Y : rest
    local Y `Y'
    set seed `seed'
    mata: _sv_run(`i', "`X'", "`Y'", `draws', `keep')
    tempname w v
    matrix `w' = _sv_w
    matrix `v' = _sv_v
    return scalar mspe = _sv_mspe
    return scalar evals = _sv_n
    scalar drop _sv_mspe _sv_n
    matrix drop _sv_w _sv_v
    capture matrix drop _sv_H _sv_c _sv_A _sv_one _sv_l _sv_u _sv_bd _sv_marg _sv_maxit _sv_sig _sv_s
    return matrix w = `w'
    return matrix v = `v'
end

* the plug-in is called from a program so that its output stays quiet
program define _sv_solve
    matrix _sv_s = _sv_l
    quietly plugin call synthopt, _sv_c _sv_H _sv_A _sv_one _sv_l _sv_u _sv_bd _sv_marg _sv_maxit _sv_sig _sv_s
end

program synthopt, plugin

mata:
struct sv_data {
    real matrix D0, E
    real colvector d1
    real scalar n, best
    real rowvector bestv
    real colvector bestw
}
real scalar _sv_loss(real rowvector lv, struct sv_data scalar p)
{
    real rowvector v
    real colvector w
    real matrix VD
    real scalar f
    v = lv :- max(lv)
    v = 10:^(v :* (v :> -8) :- 8 :* (v :<= -8))
    v = v / sum(v)
    VD = v' :* p.D0
    st_matrix("_sv_H", makesymmetric(p.D0' * VD))
    st_matrix("_sv_c", -(VD' * p.d1))
    if (_stata("_sv_solve", 1)) return(1e10)
    w = st_matrix("_sv_s")
    p.n = p.n + 1
    if (hasmissing(w)) return(1e10)
    w = w :* (w :> 0)
    w = w / sum(w)
    f = mean((p.E * w):^2)
    if (f < p.best) {
        p.best = f
        p.bestv = v
        p.bestw = w
    }
    return(f)
}
real rowvector _sv_nm(real rowvector x0, real scalar step, real scalar maxit, struct sv_data scalar p)
{
    real scalar K, it, fr, fe, fc, j
    real matrix S
    real colvector f, o
    real rowvector c, xr, xe, xc
    K = cols(x0)
    S = x0 \ (J(K, 1, x0) + step * I(K))
    f = J(K + 1, 1, .)
    for (j = 1; j <= K + 1; j++) f[j] = _sv_loss(S[j, .], p)
    for (it = 1; it <= maxit; it++) {
        o = order(f, 1)
        S = S[o, .]
        f = f[o]
        if (f[K + 1] - f[1] <= 1e-11 * f[1]) break
        c = mean(S[|1, 1 \ K, K|])
        xr = c + (c - S[K + 1, .])
        fr = _sv_loss(xr, p)
        if (fr < f[1]) {
            xe = c + 2 * (c - S[K + 1, .])
            fe = _sv_loss(xe, p)
            if (fe < fr) {
                S[K + 1, .] = xe
                f[K + 1] = fe
            }
            else {
                S[K + 1, .] = xr
                f[K + 1] = fr
            }
        }
        else if (fr < f[K]) {
            S[K + 1, .] = xr
            f[K + 1] = fr
        }
        else {
            xc = (fr < f[K + 1] ? c + (xr - c) / 2 : c + (S[K + 1, .] - c) / 2)
            fc = _sv_loss(xc, p)
            if (fc < min((fr, f[K + 1]))) {
                S[K + 1, .] = xc
                f[K + 1] = fc
            }
            else {
                for (j = 2; j <= K + 1; j++) {
                    S[j, .] = S[1, .] + (S[j, .] - S[1, .]) / 2
                    f[j] = _sv_loss(S[j, .], p)
                }
            }
        }
    }
    o = order(f, 1)
    return((S[o[1], .], f[o[1]]))
}
void _sv_run(real scalar i, string scalar Xn, string scalar Yn, real scalar draws, real scalar keep)
{
    struct sv_data scalar p
    real matrix X, Y, L, others
    real colvector f, o
    real rowvector r, q
    real scalar K, J, k, t
    X = st_matrix(Xn)
    Y = st_matrix(Yn)
    X = X :/ sqrt(diagonal(variance(X)))'
    others = select(1::rows(X), (1::rows(X)) :!= i)
    p.d1 = X[i, .]'
    p.D0 = X[others, .]'
    p.E = Y[others, .]' :- Y[i, .]'
    p.n = 0
    p.best = 1e10
    K = cols(X)
    J = rows(others)
    st_matrix("_sv_A", J(1, J, 1))
    st_matrix("_sv_l", J(J, 1, 0))
    st_matrix("_sv_u", J(J, 1, 1))
    st_matrix("_sv_one", 1)
    st_matrix("_sv_bd", 10)
    st_matrix("_sv_marg", .00005)
    st_matrix("_sv_maxit", 10000)
    st_matrix("_sv_sig", 12)
    L = J(1, K, 0) \ (-8 * runiform(draws, K))
    f = J(rows(L), 1, .)
    for (k = 1; k <= rows(L); k++) f[k] = _sv_loss(L[k, .], p)
    o = order(f, 1)
    for (k = 1; k <= keep; k++) {
        r = _sv_nm(L[o[k], .], 1, 400, p)
        printf("{txt}start %g: %12.8f -> %12.8f\n", k, sqrt(f[o[k]]), sqrt(r[K + 1]))
    }
    for (t = 1; t <= 40; t++) {
        r = (log10(p.bestv), p.best)
        q = _sv_nm(r[|1 \ K|], (1, .3, .1, .03)[mod(t - 1, 4) + 1], 600, p)
        if (mod(t, 4) == 0) {
            if (r[K + 1] - q[K + 1] <= 1e-10 * q[K + 1]) break
        }
    }
    printf("{txt}final: %12.8f after %g solutions\n", sqrt(p.best), p.n)
    st_matrix("_sv_w", p.bestw')
    st_matrix("_sv_v", p.bestv)
    st_numscalar("_sv_mspe", p.best)
    st_numscalar("_sv_n", p.n)
}
end
