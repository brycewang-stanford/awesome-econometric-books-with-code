* Croissant, Microeconometrics with R, Chapter 6 (ch06.do).
clear all
do mx_setup.do
parity_open ch06

* 6.2 uk_elec
use "$mx/uk_elec.dta", clear
gen imc6 = 1/mc6
gen icust = 1/cust
regress kwh inc imc6 gas6 cap
pex sec6_2_lm_elec
estat hettest icust
scalar bp1 = r(chi2)
estat hettest icust, iid
pnum sec6_2_bp_elec bp1 bp1 bp2 r(chi2)
* HC0 = HC1 * (N-K)/N; HC3
local N = e(N)
local K = e(df_m) + 1
regress kwh inc imc6 gas6 cap, vce(robust)
matrix b = e(b)
matrix V = e(V)*(`N'-`K')/`N'
epost b V `N'
pex sec6_3_elec_hc0
regress kwh inc imc6 gas6 cap, vce(hc3)
pex sec6_3_elec_hc3
* WLS
gen sq = sqrt(cust)
foreach v in kwh inc imc6 gas6 cap {
    gen w_`v' = `v'*sq
}
regress w_kwh sq w_inc w_imc6 w_gas6 w_cap, noconstant
pex sec6_4_wls_elec
regress kwh inc imc6 gas6 cap [aw=cust]
pex sec6_4_wls_elec2

* twins
use "$mx/twins.dta", clear
gen lnearn = log(earning)
gen age2 = age^2
regress lnearn age age2 educ
pex sec6_2_lm_twins
local N = e(N)
predict e, resid
bysort family: egen Be = mean(e)
gen We = e - Be
quietly count
local Ntw = r(N)/2
gen Be2 = Be^2
gen e2 = e^2
gen We2 = We^2
quietly summarize Be2
scalar sBe2 = r(sum)
quietly summarize e2
scalar se2 = r(sum)
quietly summarize We2
scalar sWe2 = r(sum)
scalar bp_hand = 0.5*2*`Ntw'/(2-1)*(2*sBe2/se2 - 1)^2
xtset family twin
quietly xtreg lnearn age age2 educ, re
xttest0
scalar bp_tw = r(lm)
* clustered CR0
regress lnearn age age2 educ, vce(cluster family)
matrix b = e(b)
matrix V = e(V)*(`Ntw'-1)/`Ntw'*(`N'-4)/(`N'-1)
epost b V `N'
pex sec6_3_twins_cr0
* Wallace-Hussain by hand
scalar s2iota = sBe2/`Ntw'
scalar s2nu = sWe2/`Ntw'
scalar theta = 1 - sqrt(s2nu/s2iota)
pnum sec6_4_walhus s2iota s2iota s2nu s2nu s2eta (s2iota-s2nu)/2 theta theta
gen one = 1 - theta
foreach v in lnearn age age2 educ {
    bysort family: egen m_`v' = mean(`v')
    gen q_`v' = `v' - theta*m_`v'
}
regress q_lnearn one q_age q_age2 q_educ, noconstant
pex sec6_4_gls_twins
xtreg lnearn age age2 educ, mle
pnum sec6_4_ml_twins cst _b[_cons] age _b[age] age2 _b[age2] educ _b[educ] sd_id e(sigma_u) sd_idios e(sigma_e) lnl e(ll)

* tobinq
use "$mx/tobinq.dta", clear
xtset cusip year
xtreg ikn qn, re theta
pex sec6_4_gls_q
pnum sec6_4_ercomp_q sigma_u e(sigma_u) sigma_e e(sigma_e) theta e(theta)
xttest0
pnum sec6_2_plmtest twins_hand bp_hand twins bp_tw tobinq r(lm)
regress ikn qn, vce(cluster cusip)
pex sec6_4_ols_q_cl

* urban gradient
use "$mx/urban_gradient.dta", clear
gen ldens = log(population/area)
regress ldens distance
pex sec6_3_ols_ug
local N = e(N)
regress ldens distance, vce(robust)
matrix b = e(b)
matrix V = e(V)*(`N'-2)/`N'
epost b V `N'
pex sec6_3_ug_hc0
regress ldens distance, vce(cluster msa)
local G = e(N_clust)
matrix b = e(b)
matrix V = e(V)*(`G'-1)/`G'*(`N'-2)/(`N'-1)
epost b V `N'
pex sec6_3_ug_cr0

* apples translog system: constrained OLS, residual correlations, SUR
use "$mx/apples.dta", clear
keep if year == 1985
gen yy = otherprod + apples
gen ctot = capital + labor + materials
gen sl = labor/ctot
gen sm = materials/ctot
foreach v in pc pl pm ctot yy {
    quietly summarize `v'
    scalar m_`v' = r(mean)
}
gen pk = log(pc/m_pc)
gen lpl = log(pl/m_pl) - pk
gen lpm = log(pm/m_pm) - pk
gen ct = log(ctot/m_ctot) - pk
gen y = log(yy/m_yy)
gen y2 = 0.5*y^2
gen pl2 = 0.5*lpl^2
gen pm2 = 0.5*lpm^2
gen plm = lpl*lpm
drop pl pm
rename (lpl lpm) (pl pm)
quietly summarize sl
scalar shl = r(mean)
quietly summarize sm
scalar shm = r(mean)
keep ct sl sm y y2 pl pm pl2 plm pm2
local Nap = _N
gen obs = _n
expand 3
bysort obs: gen eq = _n
sort eq obs
gen response = cond(eq==1, ct, cond(eq==2, sl, sm))
gen cost_cst = eq==1
foreach x in y y2 pl pm pl2 plm pm2 {
    gen cost_`x' = (eq==1)*`x'
}
gen sl_cst = eq==2
gen sl_pl = (eq==2)*pl
gen sl_pm = (eq==2)*pm
gen sm_cst = eq==3
gen sm_pl = (eq==3)*pl
gen sm_pm = (eq==3)*pm
local X cost_cst cost_y cost_y2 cost_pl cost_pm cost_pl2 cost_plm cost_pm2 sl_cst sl_pl sl_pm sm_cst sm_pl sm_pm
constraint 1 cost_pl = sl_cst
constraint 2 cost_pm = sm_cst
constraint 3 cost_pl2 = sl_pl
constraint 4 cost_plm = sl_pm
constraint 5 cost_plm = sm_pl
constraint 6 cost_pm2 = sm_pm
cnsreg response `X', noconstant constraints(1/6)
predict eps, resid
mata:
E = colshape(st_data(., "eps")', `Nap')'
N = rows(E)
S = cross(E, E)/N
sd = sqrt(diagonal(S))
D = S :/ (sd*sd')
st_numscalar("s11", S[1,1]); st_numscalar("s22", S[2,2]); st_numscalar("s33", S[3,3])
st_numscalar("r12", D[1,2]); st_numscalar("r13", D[1,3]); st_numscalar("r23", D[2,3])
st_numscalar("bpsur", N*(D[1,2]^2 + D[1,3]^2 + D[2,3]^2))
V = cholesky(invsym(S))'
vars = tokens("response `X'")
for (k = 1; k <= cols(vars); k++) {
    x = colshape(st_data(., vars[k])', N)'
    st_store(., vars[k], vec(x*V'))
}
end
pnum sec6_2_sur_bp s11 s11 s22 s22 s33 s33 r12 r12 r13 r13 r23 r23 bp bpsur
cnsreg response `X', noconstant constraints(1/6)
pex sec6_4_sur
mata:
b = st_matrix("e(b)")
B = (b[10], b[13] \ b[11], b[14])
add = -rowsum(B)
B = (B, add \ add', -sum(add))
sh = (st_numscalar("shl") \ st_numscalar("shm") \ 1 - st_numscalar("shl") - st_numscalar("shm"))
El = B :/ (sh*sh') :+ 1
El = El - diag(1:/sh)
lab = ("l", "m", "k")
for (i = 1; i <= 3; i++) for (j = 1; j <= 3; j++) st_numscalar("el_" + lab[i] + lab[j], El[i, j])
end
pnum sec6_4_elast e_ll el_ll e_lm el_lm e_lk el_lk e_ml el_ml e_mm el_mm e_mk el_mk e_kl el_kl e_km el_km e_kk el_kk

parity_close
