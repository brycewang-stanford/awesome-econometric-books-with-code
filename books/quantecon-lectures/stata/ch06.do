* QuantEcon, "A First Look at the Kalman Filter", exercises 1-4 (ch06.do).
* The system matrices are known: the reference is the Kalman recursion
* written out in Mata, started from the lecture's prior N(mu0, Sigma0) of X_0.
clear all
do qel_setup.do
parity_open ch06

capture mata mata drop kf()
mata:
// predictive means (rows) and covariances (vech rows) of X_t given y_0..y_{t-1}
void kf(real matrix Y, real matrix A, real matrix G, real matrix Q, real matrix R,
        real colvector mu0, real matrix S0, real matrix MU, real matrix SIG, real matrix MF, real matrix SF)
{
    real scalar T, t
    real colvector m, mf
    real matrix S, K, Sf
    T = rows(Y)
    MU = J(T, rows(mu0), .)
    SIG = J(T, rows(mu0)^2, .)
    MF = MU
    SF = SIG
    m = mu0
    S = S0
    for (t = 1; t <= T; t++) {
        MU[t, .] = m'
        SIG[t, .] = vec(S)'
        K = S * G' * invsym(G * S * G' + R)
        mf = m + K * (Y[t, .]' - G * m)
        Sf = S - K * G * S
        MF[t, .] = mf'
        SF[t, .] = vec(Sf)'
        m = A * mf
        S = A * Sf * A' + Q
    }
}
real matrix riccati(real matrix A, real matrix G, real matrix Q, real matrix R)
{
    real matrix S, Sn
    real scalar it
    S = I(rows(A))
    for (it = 1; it <= 100000; it++) {
        Sn = A * (S - S * G' * invsym(G * S * G' + R) * G * S) * A' + Q
        if (mreldif(Sn, S) < 1e-15) return(Sn)
        S = Sn
    }
    return(Sn)
}
end

* 6.1 and 6.2: scalar model, theta = 10, A = 1, Q = 0, R = 1, prior N(8, 1)
import delimited using "$csv/kalman_ex1.csv", clear asdouble
mata {
    Y = st_data(., "y")
    MU = SIG = MF = SF = .
    kf(Y[1::5], 1, 1, 0, 1, 8, 1, MU, SIG, MF, SF)
    for (t = 1; t <= 5; t++) {
        st_numscalar("mu" + strofreal(t), MU[t])
        st_numscalar("sigma" + strofreal(t), SIG[t])
    }
    st_numscalar("mu_f5", MF[5])
    st_numscalar("sigma_f5", SF[5])
    kf(Y, 1, 1, 0, 1, 8, 1, MU, SIG, MF, SF)
    z = 1 :- (normal((10.1 :- MU) :/ sqrt(SIG)) - normal((9.9 :- MU) :/ sqrt(SIG)))
    picks = (0, 1, 10, 100, 599)
    for (j = 1; j <= 5; j++) {
        p = picks[j]
        st_numscalar("z" + strofreal(p), z[p + 1])
        st_numscalar("m" + strofreal(p), MU[p + 1])
        st_numscalar("v" + strofreal(p), SIG[p + 1])
    }
    st_numscalar("zsum", sum(z))
}
pnum sec6_1 mu1 mu1 mu2 mu2 mu3 mu3 mu4 mu4 mu5 mu5 sigma1 sigma1 sigma2 sigma2 sigma3 sigma3 sigma4 sigma4 sigma5 sigma5 mu_f5 mu_f5 sigma_f5 sigma_f5
pnum sec6_2 z0 z0 z1 z1 z10 z10 z100 z100 z599 z599 mu0 m0 mu1 m1 mu10 m10 mu100 m100 mu599 m599 sigma0 v0 sigma1 v1 sigma10 v10 sigma100 v100 sigma599 v599 zsum zsum

* 6.3 bivariate model, prior N((8, 8), [.9 .3; .3 .9])
import delimited using "$csv/kalman_ex3.csv", clear asdouble
mata {
    X = st_data(., ("x1", "x2"))
    Y = st_data(., ("y1", "y2"))
    A = (0.5, 0.4 \ 0.6, 0.3)
    Q = 0.3 * I(2)
    R = 0.5 * I(2)
    kf(Y, A, I(2), Q, R, (8 \ 8), (0.9, 0.3 \ 0.3, 0.9), MU, SIG, MF, SF)
    T = rows(X)
    e1 = rowsum((X[2::T, .] - MU[2::T, .]):^2)
    e2 = rowsum((X[2::T, .] - X[1::T-1, .] * A'):^2)
    st_numscalar("e1_sum", sum(e1))
    st_numscalar("e2_sum", sum(e2))
    st_numscalar("e1_last", e1[rows(e1)])
    st_numscalar("e2_last", e2[rows(e2)])
    st_numscalar("xl1", MU[T, 1])
    st_numscalar("xl2", MU[T, 2])
    st_numscalar("x11", MU[2, 1])
    st_numscalar("x12", MU[2, 2])
    for (j = 1; j <= 4; j++) st_numscalar("Pl" + strofreal(j), SIG[T, j])
    // 6.4 stationary prediction-error variance for Q = q I
    qs = (0.1, 0.3, 0.6)
    for (j = 1; j <= 3; j++) {
        S = riccati(A, I(2), qs[j] * I(2), R)
        k = strofreal(round(qs[j] * 10))
        st_numscalar("S" + k + "_11", S[1, 1])
        st_numscalar("S" + k + "_12", S[1, 2])
        st_numscalar("S" + k + "_22", S[2, 2])
    }
}
pnum sec6_3 e1_sum e1_sum e2_sum e2_sum e1_last e1_last e2_last e2_last xhat_last1 xl1 xhat_last2 xl2 xhat_1_1 x11 xhat_1_2 x12 P_last1 Pl1 P_last2 Pl2 P_last3 Pl3 P_last4 Pl4
pnum sec6_4 S1_11 S1_11 S1_12 S1_12 S1_22 S1_22 S3_11 S3_11 S3_12 S3_12 S3_22 S3_22 S6_11 S6_11 S6_12 S6_12 S6_22 S6_22

parity_close
