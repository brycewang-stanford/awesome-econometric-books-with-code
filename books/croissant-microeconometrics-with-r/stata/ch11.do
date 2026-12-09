* Croissant, Microeconometrics with R, Chapter 11 (ch11.do).
clear all
do mx_setup.do
parity_open ch11

* 11.2 charitable
use "$mx/charitable.dta", clear
gen logdon = log(donation) - log(25)
gen ldp = log(donparents)
gen linc = log(income)
local X ldp linc i.education i.religion married south
regress logdon `X'
pex sec11_2_ols
tobit logdon `X', ll(0)
pex sec11_2_ml
pnum sec11_2_ml_sigma sig _b[/var(e.logdon)]^0.5
gen pos = logdon > 0
probit pos `X'
predict xg, xb
gen one = 1
quietly tabulate education, gen(ed_)
quietly tabulate religion, gen(re_)
mata:
X = st_data(., "one ldp linc ed_2 ed_3 ed_4 ed_5 re_2 re_3 re_4 re_5 married south")
xg = st_data(., "xg"); y = st_data(., "logdon")
Z = X:*normal(xg), normalden(xg)
coef = invsym(cross(Z, Z))*cross(Z, y)
sig = coef[rows(coef)]
m = normalden(xg):/normal(xg)
MRP = m:*xg + m:^2
ZZM1 = invsym(cross(Z, Z))
A = cross(Z, 1:-MRP, Z)
DXZ = cross(X:*MRP, Z)
Vp = invsym(cross(X, normalden(xg):^2:/(normal(xg):*normal(-xg)), X))
V = sig^2*ZZM1*(A + DXZ'*Vp*DXZ)*ZZM1
st_matrix("b2s", coef'); st_matrix("V2s", V)
end
local nm _cons ldp linc ed2 ed3 ed4 ed5 re2 re3 re4 re5 married south sig
matrix colnames b2s = `nm'
matrix colnames V2s = `nm'
matrix rownames V2s = `nm'
epost b2s V2s `=_N'
* Python order puts the intercept first: export in that order
local T
foreach t of local nm {
    local T `T' `t' `t'
}
pterms sec11_2_twostep `T'
use "$mx/charitable.dta", clear
gen logdon = log(donation) - log(25)
quietly summarize logdon if logdon > 0
pnum sec11_2_moments mu r(mean) sd r(sd)
* conditional moment tests (micsr::cmtest) of the ML tobit
gen ldp = log(donparents)
gen linc = log(income)
gen one = 1
quietly tabulate education, gen(ed_)
quietly tabulate religion, gen(re_)
quietly tobit logdon ldp linc ed_2-ed_5 re_2-re_5 married south, ll(0)
matrix th = e(b)
do mx_cmtest.do
mata:
X = st_data(., "ldp linc ed_2 ed_3 ed_4 ed_5 re_2 re_3 re_4 re_5 married south one")
y = st_data(., "logdon")
th = st_matrix("th")'
th[rows(th)] = sqrt(th[rows(th)])
st_numscalar("cmn", cm_stat("tobit", th, y, X, "norm", 0))
st_numscalar("cmh", cm_stat("tobit", th, y, X, "het", 0))
st_numscalar("cmno", cm_stat("tobit", th, y, X, "norm", 1))
st_numscalar("cmho", cm_stat("tobit", th, y, X, "het", 1))
st_numscalar("cms", cm_stat("tobit", th, y, X, "skew", 0))
st_numscalar("cmk", cm_stat("tobit", th, y, X, "kurt", 0))
end
pnum sec11_2_cmtest norm cmn het cmh norm_opg cmno het_opg cmho skew cms kurt cmk

* food
use "$mx/food.dta", clear
keep if year == 1980
count if food == 17670
pnum sec11_2_food_share n r(N) f r(N)/_N
gen lfood = log(food)
gen linc = log(income)
gen lhsize = log(hsize)
tobit lfood linc lhsize midage, ul(`=log(13030)')
pex sec11_2_food
pnum sec11_2_food_sigma sig _b[/var(e.lfood)]^0.5

* portfolio (uncert 1 low 2 mod 3 high; expinc 1 incr 2 cst 3 decr)
use "$mx/portfolio.dta", clear
gen agesq = age^2/100
local X i.uncert i.expinc networth age agesq female
tobit share `X', ll(0) ul(1)
pex sec11_2_portfolio
pnum sec11_2_portfolio_sigma sig _b[/var(e.share)]^0.5
gen lo = cond(share <= 0, ., share)
gen hi = cond(share >= 1, ., share)
intreg lo hi `X', het(networth age agesq female)
pnum sec11_2_portfolio_het cst _b[model:_cons] uncert_mod _b[model:2.uncert] uncert_high _b[model:3.uncert] expinc_cst _b[model:2.expinc] expinc_decr _b[model:3.expinc] networth _b[model:networth] age _b[model:age] agesq _b[model:agesq] female _b[model:female] s_cst _b[lnsigma:_cons] s_networth _b[lnsigma:networth] s_age _b[lnsigma:age] s_agesq _b[lnsigma:agesq] s_female _b[lnsigma:female] lnl e(ll)
pterms sec11_2_portfolio_het_se cst model:_cons uncert_mod model:2.uncert uncert_high model:3.uncert expinc_cst model:2.expinc expinc_decr model:3.expinc networth model:networth age model:age agesq model:agesq female model:female s_cst lnsigma:_cons s_networth lnsigma:networth s_age lnsigma:age s_agesq lnsigma:agesq s_female lnsigma:female

* 11.3 trade protection
use "$mx/trade_protection.dta", clear
gen y = ntb/(1 + ntb)
gen x1 = vshipped/imports/elast
gen x2 = cap*x1
gen x3 = labvar
gen x23 = x2 + x3
local inst i.sic3 k_serv inv engsci whitecol skill semskill cropland pasture forest coal petro minerals scrconc bcrconc scrcomp bcrcomp meps kstock puni geog2 tenure klratio bunion
foreach v in x1 x2 x3 x23 {
    quietly regress `v' `inst'
    predict rho_`v', resid
}
* tobit's test reports F = chi2 / df
tobit y x1 x2 rho_x1 rho_x2, ll(0)
pex sec11_3_gh
test rho_x1 rho_x2
scalar e_gh = r(F)*r(df)
tobit y x1 x23 rho_x1 rho_x23, ll(0)
pex sec11_3_short
test rho_x1 rho_x23
scalar e_short = r(F)*r(df)
tobit y x1 x2 x3 rho_x1 rho_x2 rho_x3, ll(0)
pex sec11_3_full
test rho_x1 rho_x2 rho_x3
pnum sec11_3_endog GH e_gh Short e_short Full r(F)*r(df)
test x3 rho_x3
scalar t1 = r(F)*r(df)
test (x2 = x3) (rho_x2 = rho_x3)
pnum sec11_3_tests full_vs_gh t1 x2_eq_x3 r(F)*r(df)

* 11.4 traffic citations (ethn 1 other 2 hispanic 3 black; res 1 loc 2 oto 3 ost)
use "$mx/traffic_citations.dta", clear
replace age = age/35
gen lmph = log(mph)
gen lage = log(age)
gen lprval = log(prval)
gen lamount = log(amount)
gen eth2 = ethn == 2
gen eth3 = ethn == 3
gen res2 = res == 2
gen res3 = res == 3
gen female_lage = female*lage
foreach v in res2 res3 lprval oloss {
    gen stpol_`v' = stpol*`v'
}
local xo lmph eth2 eth3 female lage stpol res2 res3 lprval oloss female_lage stpol_res2 stpol_res3 stpol_lprval stpol_oloss
local xs lmph eth2 eth3 female lage stpol res2 res3 lprval oloss cdl female_lage stpol_res2 stpol_res3 stpol_lprval stpol_oloss
probit fine `xs'
pex sec11_4_probit
predict lp, xb
gen mls = normalden(lp)/normal(lp)
regress lamount `xo'
pex sec11_4_lm
regress lamount `xo' mls
pex sec11_4_heck_hand
replace lamount = . if fine != 1
heckman lamount `xo', select(fine = `xs') twostep
pex sec11_4_heckit
heckman lamount `xo', select(fine = `xs')
pex sec11_4_ml

parity_close
