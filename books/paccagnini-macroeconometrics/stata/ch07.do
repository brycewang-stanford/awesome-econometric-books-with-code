* Paccagnini, Macroeconometrics, Chapter 7 --
* empirical_example_forecasting_comparison.py: recursive RW, VAR(4) and
* BVAR(4) forecasts, 1-4 quarters ahead. VAR point forecasts from
* fcast compute; forecast variances, the book's BVAR and the evaluation
* statistics in Mata.
clear all
do pa_setup.do
parity_open ch07

import delimited using "$pa/fred3.csv", clear asdouble
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(gdpdef) - ln(L.gdpdef))
keep if inrange(q, tq(1970q1), tq(2007q4)) & !missing(gdp_growth, inflation, fedfunds)
tsset q, quarterly
local V gdp_growth inflation fedfunds

mata:
real matrix lagX(real matrix Y, real scalar p)
{
    real matrix X
    real scalar l, T
    T = rows(Y)
    X = J(T-p, 1, 1)
    for (l = 1; l <= p; l++) X = X, Y[(p+1-l)..(T-l), .]
    return(X)
}
// forecast sds for B = [c; B_1; ...; B_p] (book layout) and Sigma
real matrix fsd(real matrix B, real matrix S, real scalar p, real scalar H)
{
    real scalar K, i, j
    real matrix Phi, out, acc
    K = cols(B)
    Phi = J(K*H, K, 0)
    Phi[1..K, .] = I(K)
    for (i = 1; i < H; i++) {
        for (j = 0; j < min((i, p)); j++) {
            Phi[(i*K+1)..((i+1)*K), .] = Phi[(i*K+1)..((i+1)*K), .] + Phi[((i-j-1)*K+1)..((i-j)*K), .] * B[(2+j*K)..(1+(j+1)*K), .]'
        }
    }
    out = J(H, K, 0)
    acc = J(1, K, 0)
    for (i = 1; i <= H; i++) {
        acc = acc + diagonal(Phi[((i-1)*K+1)..(i*K), .] * S * Phi[((i-1)*K+1)..(i*K), .]')'
        out[i, .] = sqrt(acc)
    }
    return(out)
}
real matrix fmean(real matrix Y, real matrix B, real scalar p, real scalar H)
{
    real scalar K, h, j
    real matrix Z, out
    real rowvector y
    K = cols(B)
    Z = Y[(rows(Y)-p+1)..rows(Y), .]
    out = J(H, K, 0)
    for (h = 1; h <= H; h++) {
        y = B[1, .]
        for (j = 1; j <= p; j++) y = y + Z[rows(Z)-j+1, .] * B[(2+(j-1)*K)..(1+j*K), .]
        out[h, .] = y
        Z = Z[2..rows(Z), .] \ y
    }
    return(out)
}
// the book's BVAR: dummy observations, posterior mean and Sigma
void bvar_book(real matrix Y, real scalar p, real matrix B, real matrix S)
{
    real scalar T, K, i, l, row
    real rowvector sig
    real matrix Yd, Xd, X, u, x1, b1, e1
    T = rows(Y); K = cols(Y)
    sig = J(1, K, .)
    for (i = 1; i <= K; i++) {
        x1 = lagX(Y[., i], 1)
        b1 = qrsolve(x1, Y[2..T, i])
        e1 = Y[2..T, i] - x1*b1
        sig[i] = sqrt(variance(e1))
    }
    Yd = J(K*p + K + 1, K, 0); Xd = J(K*p + K + 1, 1 + K*p, 0)
    row = 0
    for (l = 1; l <= p; l++) {
        for (i = 1; i <= K; i++) {
            row++
            Yd[row, i] = sig[i] / (0.2 * l)
            Xd[row, 1 + (l-1)*K + i] = sig[i] / (0.2 * l)
        }
    }
    for (i = 1; i <= K; i++) {
        row++
        Yd[row, i] = sig[i] / 0.2
        for (l = 1; l <= p; l++) Xd[row, 1 + (l-1)*K + i] = sig[i] / 0.2
    }
    Xd[row+1, 1] = 1e-4
    X = lagX(Y, p)
    B = qrsolve(Xd \ X, Yd \ Y[(p+1)..T, .])
    u = Y[(p+1)..T, .] - X*B
    S = u'u / (T - p - K*p - 1)
}
// var's e(b) (per equation: L1..Lp of each variable, _cons) in the book layout
real matrix book_layout(real rowvector b, real scalar K, real scalar p)
{
    real matrix B
    real scalar i, k, l, m
    m = K*p + 1
    B = J(m, K, 0)
    for (i = 1; i <= K; i++) {
        B[1, i] = b[i*m]
        for (k = 1; k <= K; k++) {
            for (l = 1; l <= p; l++) B[1 + (l-1)*K + k, i] = b[(i-1)*m + (k-1)*p + l]
        }
    }
    return(B)
}
// one origin's forecasts into the rows of FC, SD (RW | VAR | BVAR) and ACT
void store(real scalar t, real scalar e, real scalar H, real scalar K, real matrix Ye, real matrix Yall,
           real matrix Fv, real matrix Sv, real matrix Fb, real matrix Sbv, real rowvector srw,
           real matrix FC, real matrix SD, real matrix ACT)
{
    real scalar h
    for (h = 1; h <= H; h++) {
        FC[t, ((h-1)*K+1)..(h*K)] = Ye[e, .]
        SD[t, ((h-1)*K+1)..(h*K)] = srw*sqrt(h)
        FC[t, (H*K+(h-1)*K+1)..(H*K+h*K)] = Fv[h, .]
        SD[t, (H*K+(h-1)*K+1)..(H*K+h*K)] = Sv[h, .]
        FC[t, (2*H*K+(h-1)*K+1)..(2*H*K+h*K)] = Fb[h, .]
        SD[t, (2*H*K+(h-1)*K+1)..(2*H*K+h*K)] = Sbv[h, .]
        ACT[t, ((h-1)*K+1)..(h*K)] = Yall[e+h, .]
    }
}
Yall = st_data(., "gdp_growth inflation fedfunds")
T = rows(Yall); K = 3; p = 4; H = 4
start = 64                       // 1-based row of the last obs of the first window
nfc = T - (start - 1) - H
Bb = .; Sb = .
FC = J(nfc, 3*H*K, .); SD = J(nfc, 3*H*K, .); ACT = J(nfc, H*K, .)
end

forvalues t = 1/85 {
    local end = 63 + `t'
    quietly var `V' in 1/`end', lags(1/4) dfk
    quietly fcast compute f_, step(4) replace
    mata: t = `t'; e = `end'
    mata: B = book_layout(st_matrix("e(b)"), K, p); S = st_matrix("e(Sigma)")
    mata: Fv = st_data((e+1)::(e+4), "f_gdp_growth f_inflation f_fedfunds"); Sv = fsd(B, S, p, H)
    mata: Ye = Yall[1..e, .]
    mata: bvar_book(Ye, p, Bb, Sb); Fb = fmean(Ye, Bb, p, H); Sbv = fsd(Bb, Sb, p, H)
    mata: srw = sqrt(diagonal(variance(Ye[2..e, .] - Ye[1..(e-1), .])))'
    mata: store(t, e, H, K, Ye, Yall, Fv, Sv, Fb, Sbv, srw, FC, SD, ACT)
}

mata:
vn = ("gdp_growth", "inflation", "fedfunds"); mn = ("RW", "VAR", "BVAR")
real scalar col(real scalar m, real scalar h, real scalar i)
{
    return((m-1)*12 + (h-1)*3 + i)
}
void put(string scalar id, string scalar nm, real scalar x)
{
    st_numscalar("x__", x)
    stata(sprintf("pnum %s %s x__", id, nm))
}
for (i = 1; i <= K; i++) {
    for (h = 1; h <= H; h++) {
        a = ACT[., (h-1)*K + i]
        for (m = 1; m <= 3; m++) {
            e = a - FC[., col(m, h, i)]
            put("ex7_1_accuracy_" + vn[i], sprintf("rmse_%s_h%g", mn[m], h), sqrt(mean(e:^2)))
            put("ex7_1_accuracy_" + vn[i], sprintf("mae_%s_h%g", mn[m], h), mean(abs(e)))
        }
    }
}
// Diebold-Mariano, squared-error loss, Bartlett weights 1 - k/h, divisor n
pr = (2, 1 \ 3, 1 \ 3, 2)
for (i = 1; i <= K; i++) {
    for (h = 1; h <= H; h++) {
        a = ACT[., (h-1)*K + i]
        for (q = 1; q <= 3; q++) {
            d = (a - FC[., col(pr[q,1], h, i)]):^2 - (a - FC[., col(pr[q,2], h, i)]):^2
            n = rows(d); dc = d :- mean(d)
            lv = dc'dc / n
            for (k = 1; k < h; k++) lv = lv + 2*(1 - k/h) * (dc[(k+1)..n]' * dc[1..(n-k)]) / n
            dm = mean(d) / sqrt(lv / n)
            put("ex7_2_dm_" + vn[i], sprintf("dm_%s_%s_h%g", mn[pr[q,1]], mn[pr[q,2]], h), dm)
            put("ex7_2_dm_" + vn[i], sprintf("p_%s_%s_h%g", mn[pr[q,1]], mn[pr[q,2]], h), 2*normal(-abs(dm)))
        }
    }
}
// log score and CRPS of the Gaussian predictive densities
for (i = 1; i <= K; i++) {
    for (h = 1; h <= H; h++) {
        a = ACT[., (h-1)*K + i]
        for (m = 1; m <= 3; m++) {
            mu = FC[., col(m, h, i)]; s = SD[., col(m, h, i)]
            z = (a - mu) :/ s
            put("ex7_3_density_" + vn[i], sprintf("ls_%s_h%g", mn[m], h), mean((-0.5*ln(2*pi())) :- ln(s) :- 0.5*(z:^2)))
            put("ex7_3_density_" + vn[i], sprintf("crps_%s_h%g", mn[m], h), mean(s :* (z :* (2*normal(z) :- 1) + 2*normalden(z) :- 1/sqrt(pi()))))
        }
    }
}
end
parity_close
