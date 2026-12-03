* Ding, Chapter 7 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch07

use "$dd/ZeaMays.dta", clear
ttest cross == self
local tobs = r(mu_1) - r(mu_2)
mata:
d = st_data(., "diff")
np = rows(d)
S = J(2^np, np, .)
for (i = 0; i < 2^np; i++) {
    for (j = 1; j <= np; j++) S[i+1, j] = 2 * mod(floor(i / 2^(np-j)), 2) - 1
}
tran = S * abs(d) / np
end
scalar tobs = `tobs'
mata: st_numscalar("p", mean(tran :>= st_numscalar("tobs") - 1e-9))
pnum sec7_5_darwin t_obs `tobs' p p

clear
input double(x_control x_treatment y_control y_treatment)
12.9 12.0 54.6 60.6
15.1 12.3 56.5 55.5
16.8 17.2 75.2 84.8
15.8 18.9 75.6 101.9
13.9 15.3 55.3 70.6
14.5 16.6 59.3 78.4
17.0 16.0 87.0 84.2
15.8 20.1 73.7 108.6
end
generate double diffx = x_treatment - x_control
generate double diffy = y_treatment - y_control
regress diffy
pex sec7_5_unadj
local t_un = _b[_cons]/_se[_cons]
regress diffy diffx
pex sec7_5_adj
local t_adj = _b[_cons]/_se[_cons]
mata:
y = st_data(., "diffy"); x = st_data(., "diffx")
S = J(256, 8, .)
for (i = 0; i < 256; i++) {
    for (j = 1; j <= 8; j++) S[i+1, j] = 2 * mod(floor(i / 2^(8-j)), 2) - 1
}
tu = J(256, 1, .); ta = J(256, 1, .); b = .; V = .
for (i = 1; i <= 256; i++) {
    ys = y :* S[i, .]'; xs = x :* S[i, .]'
    dn_ols(ys, J(8, 1, 1), "ols", b, V)
    tu[i] = b[1] / sqrt(V[1, 1])
    dn_ols(ys, (J(8, 1, 1), xs), "ols", b, V)
    ta[i] = b[1] / sqrt(V[1, 1])
}
end
scalar tun = abs(`t_un')
scalar tad = abs(`t_adj')
mata: st_numscalar("pu", mean(abs(tu) :>= st_numscalar("tun") - 1e-12)); st_numscalar("pa", mean(abs(ta) :>= st_numscalar("tad") - 1e-12))
pnum sec7_5_frt p_unadj pu p_adj pa
parity_close
