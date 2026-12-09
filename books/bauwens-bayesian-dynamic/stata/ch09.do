* Bauwens, Lubrano and Richard (1999), Chapter 9 (ch09.do): Bayesian cointegration.
* Reference for ch09_cointegration.py: moment matrices, posterior modes, the
* money posterior on a 401 x 401 Simpson grid and the imports griddy-Gibbs
* sampler (reading the NumPy uniforms rand_imports.csv) in Mata; Johansen by vec.
clear all
do bld_setup.do
parity_open ch09

mata:
// W0, W1, W2 and Y'M_X Y of CVAR.PRG
void moments(real matrix Y, real matrix Z, real matrix X, w0, w1, w2, ymy)
{
    real matrix xxi, P, ymz
    xxi = invsym(X' * X)
    P = X * xxi * X'
    w0 = Z' * Z - Z' * P * Z
    ymy = Y' * Y - Y' * P * Y
    ymz = Y' * Z - Y' * P * Z
    w1 = w0 - ymz' * luinv(ymy) * ymz
    w2 = Z' * Y - Z' * P * Y
}
// upper triangle of W, named w0_11, w0_12, ...
void putw(string scalar id, string scalar nm, real matrix W, string rowvector names, real rowvector vals)
{
    real scalar i, j
    for (i = 1; i <= rows(W); i++) {
        for (j = i; j <= cols(W); j++) {
            names = names, nm + "_" + strofreal(i) + strofreal(j)
            vals = vals, W[i, j]
        }
    }
}
end

* ---------------------------------------------------------------- 9.3.5.1 money
import delimited using "$csv/money_demand.csv", clear asdouble
generate double m = ln(money) - ln(cpi)
generate double y = ln(gnp)
generate double r = ln(1 + ir/100)
generate t = _n
tsset t
foreach v in m y r {
    generate double l_`v' = L.`v'
    generate double d_`v' = D.`v'
    generate double dl_`v' = L.D.`v'
}
generate double one = 1
mata:
Z = st_data((3, 30), "l_m l_y l_r")
Y = st_data((3, 30), "d_m d_y d_r")
X = st_data((3, 30), "one dl_m dl_y dl_r")
T = rows(Y)
w0 = .; w1 = .; w2 = .; ymy = .
moments(Y, Z, X, w0, w1, w2, ymy)
l1 = (T - cols(X) - 1) / 2
l0 = l1 - cols(Y) / 2
names = J(1, 0, ""); vals = J(1, 0, .)
putw("", "w0", w0, names, vals)
putw("", "w1", w1, names, vals)
pput("ex9_1_w", (names, "l0", "l1"), (vals, l0, l1))

void lpost_money(real scalar todo, real rowvector t, v, g, H)
{
    external real matrix w0, w1
    external real scalar l0, l1
    real colvector b
    b = (-1 \ t[1] \ t[2])
    v = l0 * ln(b' * w0 * b) - l1 * ln(b' * w1 * b)
}
b = .; V = .
mlfit(&lpost_money(), (1, -3), b, V)
pput("ex9_1_mode", ("theta_y", "theta_r"), b, sqrt(diagonal(V))', T)

// the posterior on the box [0.5, 1.5] x [-12, 4], Simpson on 401 x 401 points
n = 401
g1 = grid(0.5, 1.5, n)
g2 = grid(-12, 4, n)
ws = simpw(n)
lk = J(n, n, .)
q0 = J(n, n, .)
for (i = 1; i <= n; i++) {
    for (j = 1; j <= n; j++) {
        bb = (-1 \ g1[i] \ g2[j])
        q0[i, j] = bb' * w0 * bb
        lk[i, j] = l0 * ln(q0[i, j]) - l1 * ln(bb' * w1 * bb)
    }
}
W = (ws * ws') :* exp(lk :- max(lk))
W = W / sum(W)
T1 = g1 * J(1, n, 1)
T2 = J(n, 1, 1) * g2'
m1 = sum(W :* T1)
m2 = sum(W :* T2)
v1 = sum(W :* T1:^2) - m1^2
v2 = sum(W :* T2:^2) - m2^2
c12 = sum(W :* T1 :* T2) - m1 * m2
pput("ex9_1_post", ("m_theta_y", "m_theta_r", "sd_theta_y", "sd_theta_r", "corr"),
     (m1, m2, sqrt(v1), sqrt(v2), c12 / sqrt(v1 * v2)))
// alpha: E(alpha | beta) = beta'W2 / q0, Var = diag(S) / q0 / (2 l0 - 1),
// S = Y'M_X Y - W2'beta beta'W2 / q0
ma = J(1, 3, 0)
ea2 = J(1, 3, 0)
for (j = 1; j <= 3; j++) {
    BW = -w2[1, j] :+ w2[2, j] * T1 :+ w2[3, j] * T2
    EA = BW :/ q0
    VA = ((ymy[j, j] :- BW:^2 :/ q0) :/ q0) :/ (2 * l0 - 1)
    ma[j] = sum(W :* EA)
    ea2[j] = sum(W :* (VA + EA:^2))
}
pput("ex9_1_alpha", ("m_a_m", "m_a_y", "m_a_r", "sd_a_m", "sd_a_y", "sd_a_r"), (ma, sqrt(ea2 - ma:^2)))
end

vec m y r, rank(1) lags(2) trend(constant)
matrix Bt = e(beta)
matrix VB = e(V_beta)
pnum ex9_1_joh b_y Bt[1,"_ce1:y"] b_r Bt[1,"_ce1:r"] b_cons Bt[1,"_ce1:_cons"] se_y sqrt(VB["_ce1:y","_ce1:y"]) se_r sqrt(VB["_ce1:r","_ce1:r"])
pnum ex9_1_joh a_m _b[D_m:L._ce1] a_y _b[D_y:L._ce1] a_r _b[D_r:L._ce1]

* ---------------------------------------------------------------- 9.3.5.2 imports
import delimited using "$csv/imports.csv", clear asdouble
* GAUSS's log is the base-10 logarithm
generate double m = log10(im)
generate double y = log10(yy) - log10(pdo)
generate double f = log10(pmu) - log10(pdo)
generate double x = log10(exr) + f
generate double d = log10(pdo)
generate t = _n
tsset t
local dl
foreach v in m y f x d {
    generate double l_`v' = L.`v'
    generate double d_`v' = D.`v'
    forvalues k = 1/3 {
        generate double d`k'_`v' = L`k'.D.`v'
        local dl `dl' d`k'_`v'
    }
}
generate double one = 1
mata:
Zi = st_data((5, 81), "l_m l_y l_f l_x l_d")
Yi = st_data((5, 81), "d_m d_y d_f d_x d_d")
Xi = st_data((5, 81), "one q1 q2 q3 `dl'")
Ti = rows(Yi)
iw0 = .; iw1 = .; iw2 = .; iymy = .
moments(Yi, Zi, Xi, iw0, iw1, iw2, iymy)
il1 = (Ti - cols(Xi) - 2) / 2
il0 = il1 - cols(Yi) / 2
names = J(1, 0, ""); vals = J(1, 0, .)
putw("", "w0", iw0, names, vals)
putw("", "w1", iw1, names, vals)
pput("ex9_2_w", (names, "l0", "l1"), (vals, il0, il1))

eteta = (0, 0, 0, 0, 1, 0, 0, 0)
prec = (0, 100, 0, 100, 100, 100, 0, 0)
real matrix beta_imports(real rowvector t)
{
    return((t[1], -1 \ t[2], t[5] \ t[3], t[6] \ -1, t[7] \ t[4], t[8]))
}
real scalar lpi(real rowvector t)
{
    external real matrix iw0, iw1
    external real scalar il0, il1
    external real rowvector eteta, prec
    real matrix B
    B = beta_imports(t)
    return(il0 * ln(det(B' * iw0 * B)) - il1 * ln(det(B' * iw1 * B)) - 0.5 * sum(prec :* (t - eteta):^2))
}
void lpost_imports(real scalar todo, real rowvector t, v, g, H)
{
    v = lpi(t)
}
tnames = ("beta_m", "beta_y", "beta_f", "beta_d", "gama_y", "gama_f", "gama_x", "gama_d")
b = .; V = .
mlfit(&lpost_imports(), (0.22, 0, 0.61, -0.02, 1.06, -0.32, -0.32, 0.39), b, V)
pput("ex9_2_mode", tnames, b, sqrt(diagonal(V))', Ti)
mode = b
end

vec m y f x d, rank(2) lags(4) trend(constant)
matrix Bt = e(beta)
foreach k in 1 2 {
    pnum ex9_2_joh b`k'_f Bt[1,"_ce`k':f"] b`k'_x Bt[1,"_ce`k':x"] b`k'_d Bt[1,"_ce`k':d"] b`k'_cons Bt[1,"_ce`k':_cons"]
    foreach v in m y f x d {
        pnum ex9_2_joh a`k'_D_`v' _b[D_`v':L._ce`k']
    }
}

vec m y f x d, rank(2) lags(4) trend(constant) sindicators(q1 q2 q3)
matrix Bt = e(beta)
pnum ex9_2_joh_s ll e(ll)
foreach k in 1 2 {
    pnum ex9_2_joh_s b`k'_f Bt[1,"_ce`k':f"] b`k'_x Bt[1,"_ce`k':x"] b`k'_d Bt[1,"_ce`k':d"] b`k'_cons Bt[1,"_ce`k':_cons"]
    foreach v in m y f x d {
        pnum ex9_2_joh_s a`k'_D_`v' _b[D_`v':L._ce`k']
    }
}

* the griddy-Gibbs sampler with the NumPy uniforms
import delimited using "$csv/rand_imports.csv", clear asdouble
mata:
Ui = st_data(., "u1 u2 u3 u4 u5 u6 u7 u8")
teta_inf = (-.20, -.35, .25, -.3, .75, -.4, -1.3, -.2)
teta_sup = (.60, .35, .95, .3, 1.3, .4, .85, 1)
M = 33
step = (teta_sup - teta_inf) / (M - 1)
gr = J(M, 8, .)
for (i = 1; i <= 8; i++) gr[., i] = teta_inf[i] :+ step[i] * (0::M-1)
wtr = trapw(M)
N = 10050
NDROP = 50
draws = J(N, 8, .)
cexp = J(N, 8, .)
tc = mode
lk = J(M, 1, .)
for (j = 1; j <= N; j++) {
    for (i = 1; i <= 8; i++) {
        tt = tc
        for (q = 1; q <= M; q++) {
            tt[i] = gr[q, i]
            lk[q] = lpi(tt)
        }
        pdf = exp(lk :- max(lk))
        som = pdf + (0 \ pdf[|1 \ M-1|])
        som[1] = 0
        cdf = 0.5 * step[i] * runningsum(som)
        intg = cdf[M]
        pdf = pdf / intg
        cexp[j, i] = step[i] * sum(wtr :* pdf :* gr[., i])
        u = Ui[j, i] * intg
        k = 1
        while (cdf[k] <= u) k++
        tc[i] = gr[k-1, i] + (u - cdf[k-1]) * step[i] / (cdf[k] - cdf[k-1])
    }
    draws[j, .] = tc
}
kept = draws[|NDROP + 1, 1 \ N, 8|]
pom = mean(kept)
pos = sqrt(diagonal(variance(kept)))'
pam = mean(cexp[|NDROP + 1, 1 \ N, 8|])
// alpha (CRES.PRG), over all draws: alpha_jk = E(alpha_jk | beta) averaged,
// variance = mean of S_jj (beta'W0 beta)^{-1}_kk / (2 l0 - 1) + variance of E
EA = J(N, 10, .)
VA = J(N, 10, .)
dv = 2 * il0 - 1
for (j = 1; j <= N; j++) {
    B = beta_imports(draws[j, .])
    q0i = luinv(B' * iw0 * B)
    bw2 = B' * iw2
    ac = q0i * bw2
    S = iymy - bw2' * ac
    EA[j, .] = vec(ac)'
    VA[j, .] = vec(diagonal(q0i) * diagonal(S)')' / dv
}
ma = mean(EA)
sa = sqrt(mean(VA) + diagonal(variance(EA))')
vn = ("m", "y", "f", "x", "d")
names = J(1, 0, ""); vals = J(1, 0, .)
for (i = 1; i <= 8; i++) {
    names = names, "m_" + tnames[i], "sd_" + tnames[i], "rb_" + tnames[i]
    vals = vals, pom[i], pos[i], pam[i]
}
for (a = 1; a <= 5; a++) {
    for (k = 1; k <= 2; k++) {
        names = names, "ma_" + vn[a] + strofreal(k), "sa_" + vn[a] + strofreal(k)
        vals = vals, ma[(a - 1) * 2 + k], sa[(a - 1) * 2 + k]
    }
}
pput("ex9_2_post", names, vals)
end

parity_close
