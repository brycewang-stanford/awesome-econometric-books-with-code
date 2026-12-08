* Zivot, Chapter 14 (ch14.do): risk budgeting for volatility and VaR (Mata).
clear all
do zcf_setup.do
parity_open ch14

mata:
string scalar zp(string scalar name, real scalar v) return(" " + name + " " + strofreal(v, "%21.0g"))
string scalar zvec(string scalar prefix, real vector v) {
    real scalar i
    string scalar a
    string rowvector nm
    nm = ("MSFT", "NORD", "SBUX"); a = ""
    for (i = 1; i <= 3; i++) a = a + zp(prefix + nm[i], v[i])
    return(a)
}
mu = (0.0427 \ 0.0015 \ 0.0285)
S = (0.0100, 0.0018, 0.0011 \ 0.0018, 0.0109, 0.0026 \ 0.0011, 0.0026, 0.0199)
sig = sqrt(diagonal(S)); W0 = 100000; z = invnormal(0.05)
x = J(3, 1, 1/3); x1 = x + (0.1 \ 0 \ -0.1)
mpx = x'*mu; spx = sqrt(x'*S*x); spx1 = sqrt(x1'*S*x1)
mcr = S*x/spx; cr = x:*mcr; pcr = cr/spx; dv = (mcr[1] - mcr[3])*0.1
a = zp("mu_px", mpx) + zp("sig_px", spx) + zvec("mcr_", mcr) + zvec("cr_", cr) + zvec("pcr_", pcr)
a = a + zp("cr_sum", sum(cr)) + zp("pcr_sum", sum(pcr)) + zp("delta", dv) + zp("approx", spx + dv)
st_local("avol", a + zp("sig_px1", spx1) + zp("change", spx1 - spx))
vpx = abs(W0*(mpx + spx*z)); mv = abs(W0*(mu + mcr*z)); cv = x:*mv; pv = cv/vpx
vv = abs(W0*(mu + sig*z)); dv = (mv[1] - mv[3])*0.1; vpx1 = abs(W0*(x1'*mu + spx1*z))
a = zp("var_px", vpx) + zvec("var_", vv) + zvec("mcr_", mv) + zvec("cr_", cv) + zvec("pcr_", pv)
a = a + zp("cr_sum", sum(cv)) + zp("pcr_sum", sum(pv)) + zp("delta", dv) + zp("approx", vpx + dv)
st_local("avar", a + zp("var_px1", vpx1) + zp("change", vpx1 - vpx))
st_local("abeta", zvec("cor_", mcr:/sig) + zvec("beta_", mcr/spx))
end
pnum ex14_2_vol `avol'
pnum ex14_2_var `avar'
pnum ex14_3_beta `abeta'

parity_close
