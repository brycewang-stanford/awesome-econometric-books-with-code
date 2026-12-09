* Bivand, Pebesma and Gomez-Rubio, Chapter 9 -- areal data and spatial
* autocorrelation (ch09.do). Reads ny8.csv (the 281 NY8 tracts), ny_b.csv (the
* binary contiguity weights of NY_nb.gal), sy_draw.csv (the simulated
* Syracuse variable) and cr_draws.csv (999 constant-risk Poisson draws of
* Cases), which ch09_areal_data.py writes to $asdar.
clear all
set maxvar 10000
do asdar_setup.do
parity_open ch09

import delimited using "$asdar/ny8.csv", clear asdouble case(preserve)
local n = _N
generate long _row = _n
asdar_readw ny_b `n' B
mata: Wm = asdar_rowstd(B)

* 9.2 neighbour objects: the NY8 links and the Syracuse subset
mata: card = rowsum(B); sel = selectindex(st_data(., "syr"))
mata: st_numscalar("links", sum(B)); st_numscalar("cm", mean(card)); st_numscalar("cmin", min(card)); st_numscalar("cmax", max(card)); st_numscalar("nmin", sum(card :== min(card)))
mata: SyB = B[sel, sel]; SyW = asdar_rowstd(SyB); st_numscalar("syn", rows(SyB)); st_numscalar("sylinks", sum(SyB))
pnum ex9_1_card n `n' links links mean cm min cmin max cmax n_min nmin sy_n syn sy_links sylinks

* spdep's S0, S1, S2 of three Syracuse weights: row-standardised, binary, inverse distance (km)
mata:
real rowvector s012(real matrix M)
{
    return((sum(M), 0.5 * sum((M + M'):^2), sum((rowsum(M) + colsum(M)'):^2)))
}
xy = st_data(sel, ("Xshift", "Yshift"))
D = asdar_dist(xy)
SyI = SyB :/ (D / 1000 + (SyB :== 0))
for (k = 1; k <= 3; k++) {
    M = (k == 1 ? SyW : (k == 2 ? SyB : SyI))
    s = s012(M)
    st_numscalar("S0_" + strofreal(k), s[1]); st_numscalar("S1_" + strofreal(k), s[2]); st_numscalar("S2_" + strofreal(k), s[3])
}
end
pnum ex9_1_sy_w S0 S0_1 S1 S1_1 S2 S2_1
pnum ex9_1_sy_b S0 S0_2 S1 S1_2 S2 S2_2
pnum ex9_1_sy_idw S0 S0_3 S1 S1_3 S2 S2_3

* k nearest neighbours (links, and links i->j without j->i) and a distance band
foreach k in 1 2 4 {
    mata: M = asdar_knn(xy, `k'); st_numscalar("kl", sum(M)); st_numscalar("ka", sum(M :* (1 :- M')))
    pnum ex9_2_sy_knn`k' links kl asym ka
}
mata: M = asdar_knn(xy, 1); thr = 0.75 * max(rowsum(M :* D)); Mb = (D :<= thr) - I(rows(D))
mata: st_numscalar("thr", thr); st_numscalar("bl", sum(Mb)); st_numscalar("bi", sum(rowsum(Mb) :== 0))
pnum ex9_2_sy_dband threshold thr links bl islands bi

* 9.3 Moran's I of a simulated variable: uncorrelated, autocorrelated, with a trend
preserve
import delimited using "$asdar/sy_draw.csv", clear asdouble
mata: u = st_data(., "uncorr_x"); x = st_data(., "x")
restore
mata:
ac = lusolve(I(rows(SyW)) - 0.5 * SyW, u)
et = x :- min(x)
tr = u + 0.00025 * et
K2 = asdar_knn(xy, 2)
void mput(string scalar p, real rowvector m) {
    st_numscalar(p + "I", m[1]); st_numscalar(p + "E", m[2]); st_numscalar(p + "V", m[4])
    st_numscalar(p + "z", (m[1] - m[2]) / sqrt(m[4]))
}
mput("u", asdar_moran(u, SyW)); mput("a", asdar_moran(ac, SyW)); mput("a1", asdar_moran(ac, K2)); mput("t", asdar_moran(tr, SyW))
Xt = (J(rows(et), 1, 1), et)
et1 = tr - Xt * (invsym(Xt' * Xt) * (Xt' * tr))
r = asdar_moran_resid(et1, Xt, SyW)
st_numscalar("t1I", r[1]); st_numscalar("t1p", 2 * normal(-abs((r[1] - r[2]) / sqrt(r[3]))))
end
foreach s in u a a1 t {
    pnum ex9_3_moran_`s' I `s'I EI `s'E VI `s'V z `s'z
}
pnum ex9_3_moran_t1 I t1I p t1p

* 9.4 Moran's I of Cases, row-standardised and binary weights; normality p-value
mata: cases = st_data(., "Cases")
mata: mput("w", asdar_moran(cases, Wm)); mput("b", asdar_moran(cases, B))
pnum ex9_4_moran_w I wI EI wE VI wV z wz
pnum ex9_4_moran_cases I bI EI bE VI bV z bz
mata: r = asdar_moran(cases, B); st_numscalar("np", 2 * normal(-abs((r[1] - r[2]) / sqrt(r[3]))))
pnum ex9_4b_moran_norm I bI p np

* permutation test (999 permutations; Monte Carlo)
set seed 1234
mata: st_numscalar("mcp", asdar_moran_psim(cases, B, 999))
psc ex9_5_moran_mc mcp

* parametric bootstrap under constant risk: the 999 Poisson draws of the Python run
preserve
import delimited using "$asdar/cr_draws.csv", clear asdouble
mata: Dr = st_data(., .)
restore
mata:
bt = J(999, 1, .)
for (k = 1; k <= 999; k++) bt[k] = asdar_moran(Dr[., k], B)[1]
t0 = asdar_moran(cases, B)[1]
st_numscalar("bt0", t0); st_numscalar("bm", mean(bt)); st_numscalar("bs", sqrt(variance(bt)))
st_numscalar("bp", normal(-(t0 - mean(bt)) / sqrt(variance(bt))))
end
pnum ex9_6_boot t0 bt0 mean bm sd bs p bp

* Empirical Bayes Moran's I (Assuncao and Reis 1999)
mata:
pop = st_data(., "POP8")
pr = cases :/ pop
b = sum(cases) / sum(pop)
s2 = sum(pop :* (pr :- b):^2) / sum(pop)
a = max((s2 - b / mean(pop), 0))
v = a :+ b :/ pop
v = v + (v :< 0) :* ((b :/ pop) - v)
zeb = (pr :- b) :/ sqrt(v)
st_numscalar("ebI", asdar_moran(zeb, B)[1]); st_numscalar("eba", a); st_numscalar("ebb", b)
end
pnum ex9_7_eb_moran I ebI a eba b ebb
set seed 1234
mata: st_numscalar("ebp", asdar_moran_psim(zeb, B, 999))
psc ex9_7_eb_moran_p ebp

* Moran correlogram of Cases, lag orders 1 to 8 of the contiguity graph
mata:
A = (B :> 0)
reach = (A + I(rows(A))) :> 0
prev = A
for (k = 1; k <= 8; k++) {
    if (k > 1) {
        nxt = ((prev * A) :> 0) :* (1 :- reach)
        reach = (reach + nxt) :> 0
        prev = nxt
    }
    m = asdar_moran(cases, prev)
    st_numscalar("cI" + strofreal(k), m[1]); st_numscalar("cV" + strofreal(k), m[4])
}
end
pnum ex9_8_correlog I1 cI1 I2 cI2 I3 cI3 I4 cI4 I5 cI5 I6 cI6 I7 cI7 I8 cI8
pnum ex9_8_correlog_var V1 cV1 V2 cV2 V3 cV3 V4 cV4 V5 cV5 V6 cV6 V7 cV7 V8 cV8

* local Moran's I_i with the C-style weights (n / S0) B
mata:
C = rows(B) / sum(B) * B
Ii = asdar_localmoran(cases, C)
for (i = 1; i <= 10; i++) st_numscalar("li" + strofreal(i), Ii[i])
st_numscalar("lsum", sum(Ii)); st_numscalar("lsq", sum(Ii:^2))
end
pnum ex9_9_localmoran I1 li1 I2 li2 I3 li3 I4 li4 I5 li5 I6 li6 I7 li7 I8 li8 I9 li9 I10 li10 sum lsum sumsq lsq

* constant-risk local Moran and its p-values from the same 999 Poisson draws
mata:
rni = b * pop
sd0 = (cases - rni) :/ sqrt(rni)
Icr = sd0 :* (C * sd0)
S = (Dr :- rni) :/ sqrt(rni)
Sim = S :* (C * S)
xr = rowsum(Sim :< Icr) :+ 1 :+ 0.5 :* rowsum(Sim :== Icr)
pv = (rowmax((999 :- xr, J(rows(xr), 1, 0))) :+ 1) / 1000
for (i = 1; i <= 10; i++) {
    st_numscalar("cr" + strofreal(i), Icr[i])
    st_numscalar("cp" + strofreal(i), pv[i])
}
st_numscalar("crs", sum(Icr)); st_numscalar("cps", sum(pv))
end
pnum ex9_10_cr_local I1 cr1 I2 cr2 I3 cr3 I4 cr4 I5 cr5 I6 cr6 I7 cr7 I8 cr8 I9 cr9 I10 cr10 sum crs
pnum ex9_10_cr_local_p p1 cp1 p2 cp2 p3 cp3 p4 cp4 p5 cp5 p6 cp6 p7 cp7 p8 cp8 p9 cp9 p10 cp10 sum cps

* 9.4.1 linear model of the transformed incidence Z, Moran's I of its residuals
local xv PEXPOSURE PCTAGE65P PCTOWNHOME
regress Z `xv'
pex ex9_11_ols
scalar ll_ols = e(ll)
estat hettest, rhs iid
pnum ex9_18_bp chi2 r(chi2)
mata: y = st_data(., "Z"); X = (J(`n', 1, 1), st_data(., "`xv'"))
mata: e = y - X * (invsym(X' * X) * (X' * y)); r = asdar_moran_resid(e, X, B)
mata: st_numscalar("rI", r[1]); st_numscalar("rp", 2 * normal(-abs((r[1] - r[2]) / sqrt(r[3]))))
pnum ex9_12_lmmoran I rI p rp

* HC4 standard errors (Cribari-Neto 2004), posted for pex
mata:
Xs = (st_data(., "`xv'"), J(`n', 1, 1))
XXi = invsym(Xs' * Xs)
bh = XXi * (Xs' * y)
eh = y - Xs * bh
h = rowsum((Xs * XXi) :* Xs)
dl = rowmin((J(`n', 1, 4), `n' * h / cols(Xs)))
Vh = XXi * (Xs' * ((eh:^2 :/ (1 :- h):^dl) :* Xs)) * XXi
st_matrix("bh4", bh'); st_matrix("Vh4", Vh)
end
matrix colnames bh4 = `xv' _cons
matrix colnames Vh4 = `xv' _cons
matrix rownames Vh4 = `xv' _cons
asdar_post bh4 Vh4 `n'
pex ex9_19_hc4

* population-weighted linear model and the weighted Moran test
regress Z `xv' [aweight = POP8]
pex ex9_14_wols
mata: sw = sqrt(st_data(., "POP8")); Xw = X :* sw; yw = y :* sw
mata: ew = yw - Xw * (invsym(Xw' * Xw) * (Xw' * yw)); r = asdar_moran_resid(ew, Xw, B)
mata: st_numscalar("wI", r[1]); st_numscalar("wp", 2 * normal(-abs((r[1] - r[2]) / sqrt(r[3]))))
pnum ex9_14b_lmmoranw I wI p wp

* Lagrange multiplier tests, row-standardised weights
mata: lm = asdar_lm(y, X, Wm)
mata: for (k = 1; k <= 5; k++) st_numscalar("lm" + strofreal(k), lm[k])
pnum ex9_20_lmtests lm_err lm1 lm_lag lm2 rlm_err lm3 rlm_lag lm4 sarma lm5

* 9.4.1.1 simultaneous autoregressive (error) model with the binary weights.
* spregress reports observed-information (OIM) standard errors, shown in the log;
* spatialreg (the book) and StatsPAI report the analytical information matrix
* (Anselin 1988), which asdar_err_vce / asdar_lag_vce compute at Stata's estimates.
asdar_spmat B B
spregress Z `xv', ml errorlag(B)
psc ex9_13b_lr 2*(e(ll)-ll_ols)
* Stata's own (OIM) standard errors, for sp.sem(vce="oim")
pex ex9_13_sar_B_oim
pexsp ex9_13_sar_B_oim_lambda B:e.Z
matrix bb = (_b[PEXPOSURE], _b[PCTAGE65P], _b[PCTOWNHOME], _b[_cons], _b[B:e.Z])
mata: bA = st_matrix("bb")'; VA = asdar_err_vce(y, Xs, B, bA[5], bA[1..4])
pasy ex9_13_sar_B ex9_13_sar_B_lambda `xv' _cons

* 9.4.2 spatial econometrics: lag, Durbin, error and Durbin error models (ML)
asdar_spmat W Wm
spregress Z `xv', ml dvarlag(W)
scalar ll_lag = e(ll)
pex ex9_21_lag_oim
pexsp ex9_21_lag_oim_rho W:Z
matrix bb = (_b[PEXPOSURE], _b[PCTAGE65P], _b[PCTOWNHOME], _b[_cons], _b[W:Z])
mata: bA = st_matrix("bb")'; VA = asdar_lag_vce(y, Xs, Wm, bA[5], bA[1..4])
mata: el = y - bA[5] * Wm * y - Xs * bA[1..4]; e2 = el:^2
mata: e2h = Xs * (invsym(Xs' * Xs) * (Xs' * e2)); st_numscalar("bpl", `n' * (1 - sum((e2 - e2h):^2) / sum((e2 :- mean(e2)):^2)))
psc ex9_21b_bplag bpl
pasy ex9_21_lag ex9_21_lag_rho `xv' _cons
spregress Z `xv', ml dvarlag(W) ivarlag(W: `xv')
scalar ll_mix = e(ll)
pexd ex9_22_mixed_oim
pexsp ex9_22_mixed_oim_rho W:Z
psc ex9_22b_lr 2*(ll_mix-ll_lag)
matrix bb = (_b[PEXPOSURE], _b[PCTAGE65P], _b[PCTOWNHOME], _b[W:PEXPOSURE], _b[W:PCTAGE65P], _b[W:PCTOWNHOME], _b[_cons], _b[W:Z])
estat impact
matrix Di = r(b_direct)
matrix Ii = r(b_indirect)
matrix Ti = r(b_total)
pnum ex9_23_impacts direct_PEXPOSURE Di[1,1] direct_PCTAGE65P Di[1,2] direct_PCTOWNHOME Di[1,3] indirect_PEXPOSURE Ii[1,1] indirect_PCTAGE65P Ii[1,2] indirect_PCTOWNHOME Ii[1,3] total_PEXPOSURE Ti[1,1] total_PCTAGE65P Ti[1,2] total_PCTOWNHOME Ti[1,3]
mata: Xd = (st_data(., "`xv'"), Wm * st_data(., "`xv'"), J(`n', 1, 1))
mata: bA = st_matrix("bb")'; VA = asdar_lag_vce(y, Xd, Wm, bA[8], bA[1..7])
pasy ex9_22_mixed ex9_22_mixed_rho `xv' W_PEXPOSURE W_PCTAGE65P W_PCTOWNHOME _cons
spregress Z `xv', ml errorlag(W)
psc ex9_24b_lr 2*(ll_mix-e(ll))
pex ex9_24_err_oim
pexsp ex9_24_err_oim_lambda W:e.Z
matrix bb = (_b[PEXPOSURE], _b[PCTAGE65P], _b[PCTOWNHOME], _b[_cons], _b[W:e.Z])
mata: bA = st_matrix("bb")'; VA = asdar_err_vce(y, Xs, Wm, bA[5], bA[1..4])
pasy ex9_24_err ex9_24_err_lambda `xv' _cons
* the Durbin error model is compared with Stata's own (OIM) standard errors
spregress Z `xv', ml errorlag(W) ivarlag(W: `xv')
pexd ex9_25_emixed
pexsp ex9_25_emixed_lambda W:e.Z

* GMM: spatial two-stage least squares (instruments X, WX, W^2 X) and the GM error model
spregress Z `xv', gs2sls dvarlag(W) impower(2)
pex ex9_26_gmlag
pexsp ex9_26_gmlag_rho W:Z
* the same fit, for sp.sar_gmm(sig2n_k=False)
pex ex9_26_gmlag_n
pexsp ex9_26_gmlag_n_rho W:Z
spregress Z `xv', gs2sls errorlag(W)
pex ex9_27_gmerr
pnum ex9_27_gmerr_lambda spatial _b[W:e.Z]
* the same fit, for sp.sem_gmm(method="gs2sls")
pex ex9_27_gs2sls
pexsp ex9_27_gs2sls_lambda W:e.Z

* 9.4.3 Poisson GLM of Cases with offset log(POP8)
generate double lnPOP8 = ln(POP8)
glm Cases `xv', family(poisson) offset(lnPOP8)
pex ex9_30_pois
scalar dev = e(deviance)
glm Cases, family(poisson) offset(lnPOP8)
pnum ex9_30b_dev deviance dev null e(deviance)

parity_close
