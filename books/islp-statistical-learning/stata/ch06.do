* ISLP, lab of Chapter 6 (model selection and regularization) -- Stata
* reference run (ch06.do). Folds and splits come from the chapter script
* ($isl/draws).
clear all
do isl_setup.do
parity_open ch06

capture program drop adddraws
program define adddraws
    args name
    generate long row__ = _n
    preserve
    import delimited using "$isl/draws/`name'.csv", clear
    generate long row__ = _n
    tempfile d
    save `d'
    restore
    merge 1:1 row__ using `d', nogenerate
    drop row__
end

mata:
real scalar h_rss(real matrix X, real colvector y)
{
    real matrix Z
    real colvector b, e
    Z = (J(rows(y), 1, 1), X)
    b = qrsolve(Z, y)
    e = y - Z * b
    return(e' * e)
}
// order in which forward selection adds the columns of X (smallest RSS first)
real rowvector h_forward(real matrix X, real colvector y)
{
    real rowvector chosen, left
    real scalar best, r, rb, j
    chosen = J(1, 0, .)
    left = 1..cols(X)
    while (cols(left) > 0) {
        rb = .
        for (j = 1; j <= cols(left); j++) {
            r = h_rss(X[., (chosen, left[j])], y)
            if (r < rb) {
                rb = r
                best = j
            }
        }
        chosen = (chosen, left[best])
        left = (best > 1 ? left[1..best-1] : J(1, 0, .)), (best < cols(left) ? left[best+1..cols(left)] : J(1, 0, .))
    }
    return(chosen)
}
// predictions on Xt of the forward path fitted on (X, y): one column per step 0..p
real matrix h_path(real matrix X, real colvector y, real matrix Xt)
{
    real rowvector o
    real matrix P, Z
    real colvector b
    real scalar k
    o = h_forward(X, y)
    P = J(rows(Xt), cols(X) + 1, .)
    P[., 1] = J(rows(Xt), 1, mean(y))
    for (k = 1; k <= cols(X); k++) {
        Z = (J(rows(y), 1, 1), X[., o[1..k]])
        b = qrsolve(Z, y)
        P[., k + 1] = (J(rows(Xt), 1, 1), Xt[., o[1..k]]) * b
    }
    return(P)
}
// ridge, RSS/(2n) + lam/2 |b|^2 with an unpenalized intercept: predictions on Xt
real colvector h_ridge_pred(real matrix X, real colvector y, real matrix Xt, real scalar lam, | real colvector bout)
{
    real rowvector mx
    real matrix Xc
    real colvector b
    real scalar n
    n = rows(y)
    mx = mean(X)
    Xc = X :- mx
    b = lusolve(Xc' * Xc / n + lam * I(cols(X)), Xc' * (y :- mean(y)) / n)
    bout = b
    return(mean(y) :+ (Xt :- mx) * b)
}
// PCR with m components: standardize with the training mean and sd (divisor n)
real colvector h_pcr_pred(real matrix X, real colvector y, real matrix Xt, real scalar m)
{
    real rowvector mu, sd, ev
    real matrix A, B, V, Z
    real colvector b, o
    mu = mean(X)
    sd = sqrt(mean((X :- mu):^2))
    A = (X :- mu) :/ sd
    B = (Xt :- mu) :/ sd
    symeigensystem(A' * A, V, ev)
    o = order(-ev', 1)
    V = V[., o[1..m]]
    Z = (J(rows(y), 1, 1), A * V)
    b = qrsolve(Z, y)
    return((J(rows(Xt), 1, 1), B * V) * b)
}
// PLS1 with m components by NIPALS on the predictors standardized with the
// mean and sd (divisor n - 1), as PLSRegression(scale=True) and plsr(scale =
// TRUE): coefficients in the predictors' units (bout) and the intercept (aout)
void h_pls(real matrix X, real colvector y, real scalar m, real colvector bout, real scalar aout)
{
    real rowvector mu, sd
    real matrix E, W, P
    real colvector f, w, t
    real rowvector q
    real scalar a, tt
    mu = mean(X)
    sd = sqrt(diagonal(variance(X)))'
    E = (X :- mu) :/ sd
    f = y :- mean(y)
    W = J(cols(X), m, 0); P = W; q = J(1, m, 0)
    for (a = 1; a <= m; a++) {
        w = E' * f
        w = w / norm(w)
        t = E * w
        tt = t' * t
        W[., a] = w
        P[., a] = E' * t / tt
        q[a] = f' * t / tt
        E = E - t * P[., a]'
        f = f - t * q[a]
    }
    bout = (W * luinv(P' * W) * q') :/ sd'
    aout = mean(y) - mu * bout
}
end

use "$isl/Hitters.dta", clear
drop if missing(Salary)
foreach v in League Division NewLeague {
    replace `v' = `v' == 2
}
local terms AtBat Hits HmRun Runs RBI Walks Years CAtBat CHits CHmRun CRuns CRBI CWalks League Division PutOuts Assists Errors NewLeague
adddraws hitters_kfold
adddraws hitters_half

* --- 6.5.1 forward selection by Cp
mata:
X = st_data(., "`terms'"); y = st_data(., "Salary"); n = rows(y); p = cols(X)
s2 = h_rss(X, y) / (n - p - 1)
o = h_forward(X, y)
cp = J(1, p + 1, .)
for (k = 0; k <= p; k++) cp[k + 1] = ((k == 0 ? sum((y :- mean(y)):^2) : h_rss(X[., o[1..k]], y)) + 2 * (k + 1) * s2) / n
for (k = 0; k < p; k++) if (cp[k + 2] >= cp[k + 1]) break
st_numscalar("kcp", k); st_numscalar("cpk", cp[k + 1])
sel = sort(o[1..k]', 1)'
names = tokens("`terms'")
st_local("sel", invtokens(names[sel]))
P = h_path(X, y, X)
st_matrix("INS", mean((P :- y):^2))
fold = st_data(., "fold")
C = J(5, p + 1, .)
for (k = 1; k <= 5; k++) {
    tr = selectindex(fold :!= k); te = selectindex(fold :== k)
    C[k, .] = mean((h_path(X[tr, .], y[tr], X[te, .]) :- y[te]):^2)
}
st_matrix("CVM", mean(C))
end
regress Salary `sel'
pex sec6_5_1_forward_cp
pnum sec6_5_1_cp n_terms kcp cp cpk
local args
forvalues j = 1/20 {
    local args `args' step`j' INS[1,`j']
}
pnum sec6_5_1_insample_mse `args'
local args
forvalues j = 1/20 {
    local args `args' step`j' CVM[1,`j']
}
pnum sec6_5_1_cv_mse `args'

* --- 6.5.2 ridge (closed form) and lasso
mata:
Xs = (X :- mean(X)) :/ sqrt(mean((X :- mean(X)):^2))
sy = sqrt(mean((y :- mean(y)):^2))
lams = 10 :^ rangen(8, -2, 100)' :/ sy
for (j = 40; j <= 60; j = j + 20) {
    (void) h_ridge_pred(Xs, y, Xs, lams[j], b = .)
    st_matrix("R" + strofreal(j - 1), (b', norm(b)))
}
half = st_data(., "test")
tr = selectindex(half :== 0); te = selectindex(half :== 1)
st_numscalar("v1", mean((y[te] - h_ridge_pred(X[tr, .], y[tr], X[te, .], 0.01)):^2))
st_numscalar("v2", mean((y[te] - h_ridge_pred(X[tr, .], y[tr], X[te, .], 1e10)):^2))
C = J(5, 100, .)
for (k = 1; k <= 5; k++) {
    tr = selectindex(fold :!= k); te = selectindex(fold :== k)
    for (j = 1; j <= 100; j++) C[k, j] = mean((y[te] - h_ridge_pred(Xs[tr, .], y[tr], Xs[te, .], lams[j])):^2)
}
m = mean(C)
minindex(m, 1, i = ., w = .)
st_numscalar("rmin", m[i[1]]); st_numscalar("rlam", lams[i[1]])
st_store(., st_addvar("double", tokens("xs1 xs2 xs3 xs4 xs5 xs6 xs7 xs8 xs9 xs10 xs11 xs12 xs13 xs14 xs15 xs16 xs17 xs18 xs19")), Xs)
end
foreach j in 39 59 {
    local args
    forvalues i = 1/19 {
        local args `args' `: word `i' of `terms'' R`j'[1,`i']
    }
    pnum sec6_5_2_ridge_l`j' `args' norm R`j'[1,20]
}
pnum sec6_5_2_ridge_valid lam_0_01 v1 lam_1e10 v2
pnum sec6_5_2_ridge_cv min_mse rmin lambda_min rlam

* lasso: Stata standardizes the predictors (divisor n) and rescales the penalty
* weights to sum to p, so weights 1/sd and lambda times their mean give the
* lab's penalty lambda * sum |b_j| on the (already standardized) xs
preserve
import delimited using "$isl/draws/hitters_lasso_grid.csv", clear
mkmat lambda, matrix(G)
restore
matrix S = J(1, 100, 0)
forvalues k = 1/5 {
    matrix W = J(1, 19, 1)
    local sw 0
    forvalues j = 1/19 {
        quietly summarize xs`j' if fold != `k'
        matrix W[1, `j'] = 1 / (r(sd) * sqrt((r(N) - 1) / r(N)))
        local sw = `sw' + W[1, `j']
    }
    local lams
    forvalues j = 1/100 {
        local lams `lams' `=G[`j', 1] * `sw' / 19'
    }
    quietly lasso linear Salary xs1-xs19 if fold != `k', selection(none) lambda(`lams') penaltywt(W) stop(0) tolerance(1e-12)
    forvalues j = 1/100 {
        quietly lassoselect id = `j'
        quietly predict double ph if fold == `k', penalized
        quietly replace ph = (Salary - ph)^2
        quietly summarize ph if fold == `k'
        matrix S[1, `j'] = S[1, `j'] + r(mean) / 5
        drop ph
    }
}
mata: m = st_matrix("S"); minindex(m, 1, i = ., w = .); st_numscalar("lmin", m[i[1]]); st_numscalar("llam", st_matrix("G")[i[1], 1])
pnum sec6_5_2_lasso_cv min_mse lmin lambda_min llam
matrix W = J(1, 19, 1)
local sw 0
forvalues j = 1/19 {
    quietly summarize xs`j'
    matrix W[1, `j'] = 1 / (r(sd) * sqrt((r(N) - 1) / r(N)))
    local sw = `sw' + W[1, `j']
}
quietly lasso linear Salary xs1-xs19, selection(none) lambda(`=llam * `sw' / 19') penaltywt(W) stop(0) tolerance(1e-12)
lassoselect id = 1
lassocoef, display(coef, penalized) nolegend
matrix B = e(b)
local args
forvalues i = 1/19 {
    local c = colnumb(B, "xs`i'")
    local v = cond(missing(`c'), 0, B[1, `c'])
    local args `args' `: word `i' of `terms'' `v'
}
pnum sec6_5_2_lasso_coef `args'

* --- 6.5.3 principal components regression
pca xs1-xs19
matrix L = e(L)
matrix Ev = e(Ev)
forvalues j = 1/2 {
    local s = cond(L[1, `j'] < 0, -1, 1)
    generate double z`j' = 0
    forvalues i = 1/19 {
        quietly replace z`j' = z`j' + `s' * L[`i', `j'] * xs`i'
    }
}
regress Salary z1 z2
pnum sec6_5_3_pcr2 z1 _b[z1] z2 _b[z2] evr1 Ev[1,1]/19 evr2 Ev[1,2]/19
mata:
C = J(5, 19, .)
for (k = 1; k <= 5; k++) {
    tr = selectindex(fold :!= k); te = selectindex(fold :== k)
    for (m = 1; m <= 19; m++) C[k, m] = mean((y[te] - h_pcr_pred(X[tr, .], y[tr], X[te, .], m)):^2)
}
st_matrix("PCV", mean(C))
nul = J(5, 1, .)
for (k = 1; k <= 5; k++) nul[k] = mean((y[selectindex(fold :== k)] :- mean(y[selectindex(fold :!= k)])):^2)
st_numscalar("nullcv", mean(nul))
end
local args
forvalues m = 1/19 {
    local args `args' m`m' PCV[1,`m']
}
pnum sec6_5_3_pcr_cv `args'
psc sec6_5_3_null_cv nullcv

* --- 6.5.3 partial least squares (no Stata command: NIPALS in Mata, h_pls)
mata:
b2 = .; a2 = .
h_pls(X, y, 2, b2, a2)
st_matrix("PB", (b2', a2))
C = J(5, 19, .)
for (k = 1; k <= 5; k++) {
    tr = selectindex(fold :!= k); te = selectindex(fold :== k)
    for (m = 1; m <= 19; m++) {
        bm = .; am = .
        h_pls(X[tr, .], y[tr], m, bm, am)
        C[k, m] = mean(((y[te] - X[te, .] * bm) :- am):^2)
    }
}
st_matrix("PLSCV", mean(C))
end
local args
forvalues i = 1/19 {
    local args `args' `: word `i' of `terms'' PB[1,`i']
}
pnum sec6_5_3_pls2 `args' intercept PB[1,20]
local args
forvalues m = 1/19 {
    local args `args' m`m' PLSCV[1,`m']
}
pnum sec6_5_3_pls_cv `args'

parity_close
