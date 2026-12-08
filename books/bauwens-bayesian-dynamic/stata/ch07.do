* Bauwens, Lubrano and Richard (1999), Chapter 7 (ch07.do): heteroskedasticity and ARCH.
* Reference for ch07_heteroskedasticity_arch.py. Grid posteriors in Mata on the
* same grids; the 7.2.4 sampler reads the NumPy random numbers (rand_cda.csv).
clear all
do bld_setup.do
parity_open ch07

* ---------------------------------------------------------------- 7.2.4 CDAH.G
import delimited using "$csv/wd.csv", clear asdouble
local order 1 6 13 14 15 16 17 18 2 4 19 20 7 8 9 10 11 3 5 12
local j 0
foreach o of local order {
    local nm = cond(`j' == 0, "y", "x`j'")
    generate double z_`nm' = v`o'
    local ++j
}
foreach v in y x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19 {
    quietly summarize z_`v'
    pnum ex7_1_desc mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
generate double dtot = z_x1 + z_x2 + z_x3 + z_x4 + z_x5 + z_x6 + z_x7 + z_x8 + z_x9 + z_x10 + z_x11
generate double y = z_y / 100
forvalues j = 1/19 {
    generate double x`j' = z_x`j' / 100
}
generate double w1 = 1 / dtot
regress y x1-x19 [aw=w1], noconstant
pex ex7_1_wls

mata:
y = st_data(., "y")
X = st_data(., "x1 x2 x3 x4 x5 x6 x7 x8 x9 x10 x11 x12 x13 x14 x15 x16 x17 x18 x19")
dtot = st_data(., "dtot")
k = cols(X)
nu = rows(X) - k

void cda_wls(real scalar ga, real colvector y, real matrix X, real colvector dtot,
             real scalar nu, b, xxi, s, logk)
{
    real colvector w, yw
    real matrix Xw, xx
    w = 1 :/ sqrt(dtot:^ga)
    yw = y :* w
    Xw = X :* w
    xx = Xw' * Xw
    xxi = invsym(xx)
    b = xxi * Xw' * yw
    s = yw' * yw - b' * xx * b
    logk = sum(ln(w)) - sum(ln(diagonal(cholesky(xx)))) - nu * ln(s) / 2
}

M = 66
step = (1.3 - 0.5) / (M - 1)
gagr = grid(0.5, 1.3, M)
logf = J(M, 1, .)
B = J(M, k, .)
for (i = 1; i <= M; i++) {
    b = .; xxi = .; s = .; lk = .
    cda_wls(gagr[i], y, X, dtot, nu, b, xxi, s, lk)
    logf[i] = lk
    B[i, .] = b'
}
fi = exp(logf :- max(logf))
som = fi + (0 \ fi[|1 \ M-1|])
som[1] = 0
cdf = 0.5 * step * runningsum(som)
intg = cdf[M]
cdf = cdf / intg
fi = fi / intg
wt = trapw(M)
ega = step * sum(wt :* fi :* gagr)
vga = step * sum(wt :* fi :* gagr:^2) - ega^2
pput("ex7_1_gamma", ("mean", "sd"), (ega, sqrt(vga)))
ebeta = step * (wt :* fi)' * B
nm = J(1, k, "")
for (j = 1; j <= k; j++) nm[j] = "b" + strofreal(j)
pput("ex7_1_beta_untr", nm, ebeta)
end

* the truncated Student sampler, consuming the NumPy random numbers
import delimited using "$csv/rand_cda.csv", clear asdouble
mata:
U = st_data(., "u")
C = st_data(., "c")
Z = st_data(., "z1 z2 z3 z4 z5 z6 z7 z8 z9 z10 z11 z12 z13 z14 z15 z16 z17 z18 z19")
ndraw = 2000
a = 1
rejected = 0
draws = J(ndraw, k + 1, .)
for (j = 1; j <= ndraw; j++) {
    u = U[j]
    i = 1
    while (cdf[i] <= u) i++
    ga = gagr[i-1] + (u - cdf[i-1]) * step / (cdf[i] - cdf[i-1])
    b = .; xxi = .; s = .; lk = .
    cda_wls(ga, y, X, dtot, nu, b, xxi, s, lk)
    L = cholesky(s * xxi / nu)
    while (1) {
        beta = b + L * Z[a, .]' / sqrt(C[a] / nu)
        a++
        if (all(beta[|2 \ 11|] :> 0)) break
        rejected++
    }
    draws[j, .] = (beta', ga)
}
dm = mean(draws)
dsd = sqrt(diagonal(variance(draws)))'
cor = correlation(draws)
nm = J(1, k + 1, "")
for (j = 1; j <= k; j++) nm[j] = "b" + strofreal(j)
nm[k + 1] = "gamma"
pput("ex7_1_beta", ("rejected", "m_" :+ nm, "sd_" :+ nm, "cg_" :+ nm, "c19_" :+ nm),
     (rejected, dm, dsd, cor[., 20]', cor[., 19]'))
printf("rejected %g of %g\n", rejected, ndraw + rejected)
end

* ---------------------------------------------------------------- 7.3 ARCH.prg
import delimited using "$csv/excusdgm.csv", clear asdouble
quietly summarize d_rate
scalar sdy = r(sd)
generate double y = d_rate / sdy
generate double lev = rate / sdy
generate t = _n
tsset t
mata:
yt = st_data(., "y")
p = 3
ytt = yt[|p + 1 \ rows(yt)|]
ycs = lagsum(yt:^2, p)
pput("ex7_3_desc", ("scale", "mean", "var", "kurt3"),
     (st_numscalar("sdy"), mean(ytt), variance(ytt), 3 * mean(ytt:^4) / mean(ytt:^2)^2))
gas = grid(0.15, 0.65, 33)
cas = grid(0.15, 0.75, 33)
logxf = J(33, 33, .)
for (i = 1; i <= 33; i++) {
    for (j = 1; j <= 33; j++) {
        h = gas[i] :+ 2 * cas[j] * ycs
        logxf[i, j] = -0.5 * sum(ln(h)) - 0.5 * sum(ytt:^2 :/ h)
    }
}
pput("ex7_3_post", ("m_a", "sd_a", "m_w", "sd_w", "cov", "corr", "kurt"), simp2(logxf, gas, cas))

// fixed-weight ARCH(3), conditional on the first 3 observations
void ll_arch_fixed(real scalar todo, real rowvector b, v, g, H)
{
    external real colvector ycs, ytt
    real colvector h
    h = b[1] :+ 2 * b[2] * ycs
    if (any(h :<= 0)) v = .
    else v = -0.5 * sum(ln(h) + ytt:^2 :/ h)
}
b = .
V = .
mlfit(&ll_arch_fixed(), (0.4, 0.4), b, V)
pput("ex7_3_mle", ("omega", "arch"), b, sqrt(diagonal(V))', rows(ytt))
end

arch y, noconstant arch(1/3) $tight
parch ex7_3_free

* ---------------------------------------------------------------- 7.3.6 ARCHA.prg, GGARCH.prg, GGARCHS.prg
generate double dy = y
generate double ylag = L.lev
generate double dylag = L.y
regress dy ylag dylag, noconstant
pex ex7_7_ols
predict double uhat if e(sample), residuals

mata:
st_view(D = ., ., "dy ylag dylag uhat", 0)
dyt = D[., 1]
yt1 = D[., 2]
dyt1 = D[., 3]
ut = D[., 4]
nt = rows(ut)
ucs = lagsum(ut:^2, p)
ya = dyt[|p + 1 \ nt|]
xa = (yt1, dyt1)[|p + 1, 1 \ nt, 2|]
gas = grid(0.2, 0.65, 33)
cas = grid(0.3, 1.3, 33)
logxf = J(33, 33, .)
BL = J(33 * 33, 2, .)
BB = J(33 * 33, 4, .)
MLs = J(33 * 33, 4, .)
SL = J(33, 33, .)
for (i = 1; i <= 33; i++) {
    for (j = 1; j <= 33; j++) {
        sht = sqrt(gas[i] :+ cas[j] * ucs)
        yls = ya :/ sht
        xls = xa :/ sht
        mls = xls' * xls
        mlsi = luinv(mls)
        bls = mlsi * xls' * yls
        sls = yls' * yls - bls' * mls * bls
        logxf[i, j] = -sum(ln(sht)) - 0.5 * ln(det(mls)) - 0.5 * sls
        r = (i - 1) * 33 + j
        BL[r, .] = bls'
        BB[r, .] = vec(bls * bls')'
        MLs[r, .] = vec(mlsi * sls)'
        SL[i, j] = sls
    }
}
wxf = .
mom = simp2(logxf, gas, cas, wxf)
wv = vec(wxf')
cbl = (wv' * BL)'
cbbl = rowshape(wv' * BB, 2)
cml = rowshape(wv' * MLs, 2) / (nt - 2)
csl = sum(wxf :* SL) / (nt - 2)
ecb = sqrt(diagonal(cml + cbbl - cbl * cbl'))
schwarz = ln(csl) + (2 / nt + 1) * ln(nt)
pput("ex7_4_archa", ("b_ylag", "b_dylag", "sd_ylag", "sd_dylag", "sig2", "schwarz",
     "m_a", "sd_a", "m_w", "sd_w", "cov", "corr", "kurt"), (cbl', ecb', csl, schwarz, mom))

// GGARCH.prg: regression with fixed-weight ARCH(3) errors (formula 7.48)
void ll_ggarch(real scalar todo, real rowvector b, v, g, H)
{
    external real colvector dyt, yt1, dyt1
    external real scalar p
    real colvector uq, h
    uq = (dyt - b[3] * yt1 - b[4] * dyt1):^2
    h = b[1] :+ b[2] * lagsum(uq, p)
    if (any(h :<= 0)) v = .
    else v = -0.5 * sum(ln(h) + uq[|p + 1 \ rows(uq)|] :/ h)
}
b = .
V = .
mlfit(&ll_ggarch(), (0.0013, 0.43, 0, 0.29), b, V)
pput("ex7_5_mle", ("omega", "arch", "ylag", "dylag"), b, sqrt(diagonal(V))', nt - p)

// the 4-D Simpson posterior on the box of the book's griddy-Gibbs run;
// rows (omega, alpha), columns (rho, delta)
binf = (0.22, 0.25, -0.004, 0.05)
bsup = (0.65, 1.30, 0.001, 0.55)
gw = grid(binf[1], bsup[1], 33)
ga_ = grid(binf[2], bsup[2], 33)
gr = grid(binf[3], bsup[3], 33)
gd = grid(binf[4], bsup[4], 33)
LK = J(33 * 33, 33 * 33, .)
for (i = 1; i <= 33; i++) {
    for (j = 1; j <= 33; j++) {
        uq = (dyt - gr[i] * yt1 - gd[j] * dyt1):^2
        lq = lagsum(uq, p)
        u3 = uq[|p + 1 \ nt|]
        c = (i - 1) * 33 + j
        for (w = 1; w <= 33; w++) {
            Hm = gw[w] :+ lq * ga_'
            LK[|(w - 1) * 33 + 1, c \ w * 33, c|] = -0.5 * colsum(ln(Hm) + u3 :/ Hm)'
        }
    }
}
ws = simpw(33)
post = exp(LK :- max(LK)) :* ((ws # ws) * (ws # ws)')
post = post / sum(post)
mwa = colshape(rowsum(post), 33)
mrd = colshape(colsum(post)', 33)
marg = (rowsum(mwa), colsum(mwa)', rowsum(mrd), colsum(mrd)')
G = (gw, ga_, gr, gd)
m4 = colsum(marg :* G)
s4 = sqrt(colsum(marg :* G:^2) - m4:^2)
pput("ex7_5_post", ("m_omega", "m_arch", "m_ylag", "m_dylag", "sd_omega", "sd_arch", "sd_ylag", "sd_dylag"), (m4, s4))

// GGARCHS.prg: Student-t GARCH(1,1) regression (formula 7.64)
dep = variance(dyt[|1 \ 30|])
void ll_tgarch(real scalar todo, real rowvector b, v, g, H)
{
    external real colvector dyt, yt1, dyt1
    external real scalar dep
    real colvector uc, uq, x, h, nh
    real scalar t, nu1
    if (b[4] <= 0 | b[4] > 1e4 | b[1] <= 0 | b[2] < 0 | b[3] < 0) {
        v = -1e300  // as the Python side: Nelder-Mead cannot step over missing values
        return
    }
    uc = dyt - b[5] * yt1 - b[6] * dyt1
    uq = uc[|2 \ rows(uc)|]:^2
    x = b[1] :+ b[2] * uc[|1 \ rows(uc) - 1|]:^2
    h = x
    h[1] = dep
    for (t = 2; t <= rows(h); t++) h[t] = x[t] + b[3] * h[t - 1]
    nh = b[4] * h
    nu1 = (b[4] + 1) / 2
    // (colon operators bind more loosely than - in Mata: parenthesise)
    v = sum((lngamma(nu1) - lngamma(b[4] / 2)) :- (0.5 * ln(nh) + nu1 * ln(1 :+ uq :/ nh)))
}
// as GGARCHS.prg, maximised over (sqrt(omega), sqrt(alpha), sqrt(beta), nu, rho, delta);
// natural parameters and delta-method standard errors (= OIM at the maximum)
void ll_tgarch_s(real scalar todo, real rowvector c, v, g, H)
{
    real rowvector b
    b = c
    b[|1 \ 3|] = c[|1 \ 3|]:^2
    ll_tgarch(todo, b, v, g, H)
}
// Newton steps from the book's start values diverge: Nelder-Mead first (as the Python side)
S = optimize_init()
b0 = (0.16, 0.11, 0.83, 2.18, -0.00045, 0.30)
optimize_init_evaluator(S, &ll_tgarch())
optimize_init_evaluatortype(S, "d0")
optimize_init_technique(S, "nm")
optimize_init_nmsimplexdeltas(S, 0.05 * abs(b0))
optimize_init_conv_ptol(S, 1e-10)
optimize_init_conv_maxiter(S, 20000)
optimize_init_tracelevel(S, "none")
optimize_init_params(S, b0)
c0 = optimize(S)
c0[|1 \ 3|] = sqrt(c0[|1 \ 3|])
c = .
V = .
mlfit(&ll_tgarch_s(), c0, c, V)
J = diag((2 * c[|1 \ 3|], 1, 1, 1))
b = c
b[|1 \ 3|] = c[|1 \ 3|]:^2
V = J * V * J
pput("ex7_6_mle", ("omega", "arch", "garch", "df", "ylag", "dylag"), b, sqrt(diagonal(V))', nt - 1)
end

* ---------------------------------------------------------------- 7.6.3 ARCHTEST.g
mata:
X2 = (yt1, dyt1)
mx = X2' * X2
pxtt = rowsum((X2 * mx) :* X2)[|p + 1 \ nt|]
pxtt = (pxtt :- mean(pxtt)) / sqrt(variance(pxtt))
u2 = ut:^2
A = (u2[|p + 1 \ nt|], pxtt, u2[|p \ nt - 1|], u2[|p - 1 \ nt - 2|], u2[|p - 2 \ nt - 3|])
end
clear
getmata (u2 pxtt u2l1 u2l2 u2l3) = A
regress u2 pxtt u2l1 u2l2 u2l3
pex ex7_7_reg
test u2l1 u2l2 u2l3
psc ex7_7 r(F)

parity_close
