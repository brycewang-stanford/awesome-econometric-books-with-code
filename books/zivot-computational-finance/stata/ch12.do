* Zivot, Chapter 12 (ch12.do): portfolio theory with matrix algebra (Mata).
clear all
do zcf_setup.do
parity_open ch12

mata:
real colvector zgmin(real matrix S) {
    real colvector w
    w = lusolve(S, J(rows(S), 1, 1))
    return(w / sum(w))
}
real colvector zeff(real colvector mu, real matrix S, real scalar target) {
    real matrix M, Si
    M = (mu, J(rows(mu), 1, 1)); Si = luinv(S)
    return(Si * M * lusolve(M' * Si * M, (target \ 1)))
}
real colvector ztan(real colvector mu, real matrix S, real scalar rf) {
    real colvector w
    w = lusolve(S, mu :- rf)
    return(w / sum(w))
}
string scalar zp(string scalar name, real scalar v) {
    return(" " + name + " " + strofreal(v, "%21.0g"))
}
string scalar zvec(string scalar prefix, real vector v, string rowvector nm) {
    real scalar i
    string scalar a
    a = ""
    for (i = 1; i <= length(v); i++) a = a + zp(prefix + nm[i], v[i])
    return(a)
}
string scalar zport(string scalar prefix, real colvector w, real colvector mu, real matrix S, string rowvector nm) {
    return(zvec(prefix + "w_", w, nm) + zp(prefix + "er", w' * mu) + zp(prefix + "sd", sqrt(w' * S * w)))
}
string scalar zfront(real colvector mu, real matrix S, real scalar amin, real scalar amax) {
    real colvector a, wg, wm
    real matrix W
    real scalar i
    string scalar s1, s2
    a = rangen(amin, amax, 20); wg = zgmin(S); wm = zeff(mu, S, max(mu))
    W = a * wg' + (1 :- a) * wm'
    s1 = ""; s2 = ""
    for (i = 1; i <= 20; i++) {
        s1 = s1 + zp("er_" + strofreal(i), W[i, .] * mu)
        s2 = s2 + zp("sd_" + strofreal(i), sqrt(W[i, .] * S * W[i, .]'))
    }
    return(s1 + s2)
}

nm = ("MSFT", "NORD", "SBUX")
mu = (0.0427 \ 0.0015 \ 0.0285)
S = (0.0100, 0.0018, 0.0011 \ 0.0018, 0.0109, 0.0026 \ 0.0011, 0.0026, 0.0199)
rf = 0.005

// 12.1
x = J(3, 1, 1/3); y = (0.8 \ 0.4 \ -0.2)
sx = sqrt(x'*S*x); sy = sqrt(y'*S*y); sxy = x'*S*y
st_local("a121", zp("mu_x", x'*mu) + zp("sd_x", sx) + zp("mu_y", y'*mu) + zp("sd_y", sy) + zp("cov_xy", sxy) + zp("cor_xy", sxy/(sx*sy)))

// 12.2
A = (2*S, J(3, 1, 1) \ J(1, 3, 1), 0)
m = lusolve(A, (0 \ 0 \ 0 \ 1))[1..3]
sg = sqrt(m'*S*m)
st_local("a122", zvec("m_", m, nm) + zp("mu_gmin", m'*mu) + zp("sig2_gmin", sg^2) + zp("sig_gmin", sg) + zvec("closed_", zgmin(S), nm))

// 12.3
Ax = (2*S, mu, J(3, 1, 1) \ mu', 0, 0 \ J(1, 3, 1), 0, 0)
xv = lusolve(Ax, (0 \ 0 \ 0 \ mu[1] \ 1))[1..3]
yv = lusolve(Ax, (0 \ 0 \ 0 \ mu[3] \ 1))[1..3]
mpx = xv'*mu; spx = sqrt(xv'*S*xv); mpy = yv'*mu; spy = sqrt(yv'*S*yv); sxy = xv'*S*yv
a = zvec("x_", xv, nm) + zp("mu_px", mpx) + zp("sd_px", spx) + zvec("y_", yv, nm) + zp("mu_py", mpy) + zp("sd_py", spy)
st_local("a123", a + zp("cov_xy", sxy) + zp("cor_xy", sxy/(spx*spy)) + zvec("x2_", zeff(mu, S, mu[1]), nm))

// 12.4
a = ""
lab = ("half", "a05", "anord")
al = (0.5, (0.05 - mpy)/(mpx - mpy), (mu[2] - mpy)/(mpx - mpy))
for (k = 1; k <= 3; k++) {
    z = al[k]*xv + (1 - al[k])*yv
    a = a + zp(lab[k] + "_a", al[k]) + zvec(lab[k] + "_w_", z, nm) + zp(lab[k] + "_mu", z'*mu) + zp(lab[k] + "_sd", sqrt(z'*S*z))
}
st_local("a124", a)
g = rangen(0, 1, 11)
Z = g * xv' + (1 :- g) * m'
a = ""
for (k = 1; k <= 11; k++) a = a + zp("mu_" + strofreal(k), Z[k, .]*mu)
for (k = 1; k <= 11; k++) a = a + zp("sd_" + strofreal(k), sqrt(Z[k, .]*S*Z[k, .]'))
st_local("a124b", a)

// 12.5
tv = ztan(mu, S, rf)
mt = tv'*mu; st = sqrt(tv'*S*tv); x02 = 0.02/st; x07 = (0.07 - rf)/(mt - rf)
a = zvec("t_", tv, nm) + zp("mu_t", mt) + zp("sig_t", st) + zp("SR_t", (mt - rf)/st) + zp("x_t02", x02)
a = a + zp("mu_t02", x02*mt + (1 - x02)*rf) + zp("sig_t02", x02*st) + zp("x_t07", x07)
st_local("a125", a + zp("mu_t07", x07*mt + (1 - x07)*rf) + zp("sig_t07", x07*st))

// 12.7
a = zport("ew_", J(3, 1, 1/3), mu, S, nm) + zport("gmin_", zgmin(S), mu, S, nm)
a = a + zport("emsft_", zeff(mu, S, mu[1]), mu, S, nm) + zport("tan_", tv, mu, S, nm) + zp("sr_tan", (mt - rf)/st)
st_local("a127", a)
st_local("a127ef", zfront(mu, S, -0.5, 2))
end
pnum ex12_1_port `a121'
pnum ex12_2_gmv `a122'
pnum ex12_3_eff `a123'
pnum ex12_4_frontier `a124'
pnum ex12_4_algo `a124b'
pnum ex12_5_tan `a125'
pnum ex12_7_ports `a127'
pnum ex12_7_ef `a127ef'

* Vanguard funds: monthly simple returns
import delimited using "$csv/VanguardPrices.csv", varnames(1) asdouble clear stringcols(1)
gen ym = mofd(daily(date, "YMD"))
format ym %tm
tsset ym
local funds vfinx veurx veiex vbltx vbisx vpacx
foreach v of local funds {
    gen double R_`v' = `v'/L.`v' - 1
}
drop if missing(R_vfinx)
mata:
X = st_data((1::5), "R_*")
V = variance(X)
st_local("a126", zp("rank", rank(V)) + zp("eig_max", max(symeigenvalues(V))) + zp("n", 5))
end
pnum ex12_6_rank `a126'
keep if inrange(ym, tm(2010m1), tm(2014m12))
mata:
nm = tokens(st_local("funds"))
X = st_data(., "R_*")
mh = 12*mean(X)'; Ch = 12*variance(X); sdh = sqrt(diagonal(Ch)); rf = 0.001
st_local("a128", zp("n", rows(X)) + zvec("mu_", mh, nm) + zvec("sd_", sdh, nm) + zvec("sr_", (mh :- rf) :/ sdh, nm))
wt = ztan(mh, Ch, rf)
a = zport("gmin_", zgmin(Ch), mh, Ch, nm) + zport("tan_", wt, mh, Ch, nm) + zp("sr_tan", (wt'*mh - rf)/sqrt(wt'*Ch*wt))
st_local("a128p", a)
st_local("a128ef", zfront(mh, Ch, -0.5, 1.5))
end
pnum ex12_8_est `a128'
pnum ex12_8_ports `a128p'
pnum ex12_8_ef `a128ef'

parity_close
