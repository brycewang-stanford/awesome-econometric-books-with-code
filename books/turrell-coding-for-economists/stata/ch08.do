* Coding for Economists -- supervised machine learning: penalised regression (ch08.do).
* The book's scikit-learn objectives, solved directly in Mata:
*   lasso:  (1/2n)|y - a - Xb|^2 + 0.1 |b|_1                (intercept free)
*   ridge:  |y - a - Xb|^2 + 0.1 |b|^2                       (intercept free)
*   enet:   (1/2n)|y - Xb|^2 + 0.07 |b|_1 + 0.015 |b|^2      (no intercept)
clear all
do tc_setup.do
parity_open ch08

import delimited using "$tc/ml_sup.csv", varnames(1) asdouble clear

mata:
// coordinate descent for (1/2n)|y - Xb|^2 + l1 |b|_1 + (l2/2) |b|^2
real colvector cd(real matrix X, real colvector y, real scalar l1, real scalar l2)
{
    real scalar n, p, j, it, delta, z, rho, bj
    real colvector b, r
    n = rows(X)
    p = cols(X)
    b = J(p, 1, 0)
    r = y
    for (it = 1; it <= 100000; it++) {
        delta = 0
        for (j = 1; j <= p; j++) {
            z = X[., j]' * X[., j] / n
            rho = X[., j]' * r / n + z * b[j]
            bj = sign(rho) * max((abs(rho) - l1, 0)) / (z + l2)
            r = r - X[., j] * (bj - b[j])
            delta = max((delta, abs(bj - b[j])))
            b[j] = bj
        }
        if (delta < 1e-14) break
    }
    return(b)
}

st_view(D = ., ., ("x0", "x1", "x2", "x3", "x4", "x5", "y", "train"))
tr = select(D, D[., 8] :== 1)
te = select(D, D[., 8] :== 0)
Xt = tr[., 1..6]
yt = tr[., 7]
Xs = te[., 1..6]
ys = te[., 7]
mx = mean(Xt)
my = mean(yt)
Xc = Xt :- mx
yc = yt :- my

// lasso with a free intercept: centre, solve, recover the intercept
bl = cd(Xc, yc, 0.1, 0)
al = my - mx * bl
// ridge with a free intercept: closed form on centred data
br = invsym(Xc' * Xc + 0.1 * I(6)) * Xc' * yc
ar = my - mx * br
// elastic net without an intercept
be = cd(Xt, yt, 0.07, 0.03)

st_matrix("BL", (bl \ al)')
st_matrix("BR", (br \ ar)')
st_matrix("BE", be')
mse = J(1, 6, .)
mse[1] = mean(((yt - Xt * bl) :- al):^2)
mse[2] = mean(((ys - Xs * bl) :- al):^2)
mse[3] = mean(((yt - Xt * br) :- ar):^2)
mse[4] = mean(((ys - Xs * br) :- ar):^2)
mse[5] = mean((yt - Xt * be):^2)
mse[6] = mean((ys - Xs * be):^2)
st_matrix("MSE", mse)
end

foreach m in L R E {
    local id = cond("`m'" == "L", "sec8_1_lasso", cond("`m'" == "R", "sec8_2_ridge", "sec8_3_enet"))
    forvalues j = 0/5 {
        file write pfile "`id',x`j'," %21.0g (B`m'[1, `j' + 1]) ",0" _n
    }
    if "`m'" != "E" file write pfile "`id',_cons," %21.0g (B`m'[1, 7]) ",0" _n
}
local names lasso_in lasso_out ridge_in ridge_out enet_in enet_out
forvalues j = 1/6 {
    local nm : word `j' of `names'
    file write pfile "sec8_4_mse,`nm'," %21.0g (MSE[1, `j']) ",0" _n
}

parity_close
