* Croissant, Microeconometrics with R, Chapter 8 (ch08.do).
clear all
do mx_setup.do
parity_open ch08

* 8.1 afghan_girls (group 1 control 2 treatment; sex 1 boy 2 girl)
use "$mx/afghan_girls.dta", clear
gen treat = group == 2
ttest distance, by(group) unequal
scalar tw = r(t)
ttest distance, by(group)
pnum sec8_1_ttest welch tw pooled r(t)
regress distance treat
pex sec8_1_lm_dist
tabulate group ethny, chi2
pnum sec8_1_chisq chi2 r(chi2)
ttest test if sex == 2, by(group) unequal
pnum sec8_1_ttest_girls welch r(t)
regress test treat i.chagcharan i.head_child age duration i.occup age_head educ hsize jeribs sheeps distance i.ethny if sex == 2
pex sec8_1_girls

* paces
use "$mx/paces.dta", clear
regress educyrs privsch
pex sec8_1_paces_ols
regress privsch voucher
pex sec8_1_paces_first
regress educyrs voucher
pex sec8_1_paces_reduced
local cov pilot housvisit i.smpl phone age i.sex i.strata i.month
regress educyrs privsch `cov'
pex sec8_1_paces_ols_cov
ivregress 2sls educyrs `cov' (privsch = voucher), small
matrix b = e(b)
matrix V = e(V)
local nm : colnames b
local first : word 1 of `nm'
* put the instrumented regressor last, as in the Python term order
mata: b = st_matrix("b"); V = st_matrix("V"); k = cols(b); p = (2..k-1, 1, k)
mata: st_matrix("b2", b[p]); st_matrix("V2", V[p, p])
local nm2
forvalues j = 2/`=colsof(b)-1' {
    local nm2 `nm2' `: word `j' of `nm''
}
local nm2 `nm2' privsch _cons
matrix colnames b2 = `nm2'
matrix colnames V2 = `nm2'
matrix rownames V2 = `nm2'
epost b2 V2 `e(N)'
pex sec8_1_paces_iv

* 8.2 probation (probation 1 no 2 yes; campus 1 2 3)
use "$mx/probation.dta", clear
gen distcut = gpa - cond(campus == 3, 1.6, 1.5)
keep if (probation == 2 & distcut < 0) | (probation == 1 & distcut >= 0)
gen prob = probation == 2
gen d2 = distcut^2
gen d_prob = distcut*prob
gen d2_prob = d2*prob
regress gpa2 distcut prob d_prob if abs(distcut) < 1.5
pex sec8_2_lin15
regress gpa2 distcut prob d_prob if abs(distcut) < 0.5
pex sec8_2_lin05
regress gpa2 distcut d2 prob d_prob d2_prob if abs(distcut) < 1.5
pex sec8_2_quad15
regress gpa2 distcut d2 prob d_prob d2_prob if abs(distcut) < 0.5
pex sec8_2_quad05
rdrobust gpa2 distcut
file write pfile "sec8_2_rdrobust,conv," %21.0g (e(tau_cl)) "," %21.0g (e(se_tau_cl)) _n
file write pfile "sec8_2_rdrobust,robust," %21.0g (e(tau_bc)) "," %21.0g (e(se_tau_rb)) _n
pnum sec8_2_rdrobust h e(h_l) b e(b_l)
rddensity distcut
pnum sec8_2_rddensity T e(T_q) h_l e(h_l) h_r e(h_r)

* bdh
use "$mx/bdh.dta", clear
gen eligible = selben < 0
gen selb_tr = selben*treated
gen selb_el = selben*eligible
ivregress 2sls attendmonth selben (treated selb_tr = eligible selb_el), small
pterms sec8_2_bdh_iv _cons _cons selben selben treated treated selb_tr selb_tr
rdrobust attendmonth selben, fuzzy(treated) covs(age hsize schooling)
file write pfile "sec8_2_bdh_rd,conv," %21.0g (e(tau_cl)) "," %21.0g (e(se_tau_cl)) _n
file write pfile "sec8_2_bdh_rd,robust," %21.0g (e(tau_bc)) "," %21.0g (e(se_tau_rb)) _n
pnum sec8_2_bdh_rd h e(h_l) b e(b_l)

* 8.3 car thefts (period 1 before 2 after; distance 2 = same)
use "$mx/car_thefts.dta", clear
collapse (sum) thefts days (first) distance, by(block period)
replace thefts = thefts/days*30.5
quietly summarize thefts
pnum sec8_3_mean mean r(mean)
gen after = period == 2
gen same = distance == 2
gen after_same = after*same
regress thefts after same after_same
pex sec8_3_did
keep block period thefts same
reshape wide thefts, i(block) j(period)
gen dt = thefts2 - thefts1
ttest dt, by(same)
pnum sec8_3_ttest t r(t)

use "$mx/napster.dta", clear
gen after = date >= "1999-06-01"
gen inet = internet == 2
gen after_inet = after*inet
regress expmusic after inet after_inet [aw=weight]
pex sec8_3_napster

* 8.4 Tuscany
use "$mx/twa.dta", clear
keep if region == 1
gen perm = outcome == 4
gen treat = group == 2
gen dist2 = dist^2
gen livselfemp = city == 3 & occup == 2
* occup 4 = whitecol and sector 4 = other are collinear with the other dummies
gen o2 = occup == 2
gen o3 = occup == 3
gen s2 = sector == 2
gen s3 = sector == 3
logit treat i.city i.sex i.marital age i.loc children educ pvoto training i.empstat o2 o3 s2 s3 wage hour feduc femp fbluecol dist dist2 livselfemp
pex sec8_4_pscore
predict ps, pr
mata:
ps = st_data(., "ps"); tr = st_data(., "treat"); pm = st_data(., "perm")
it = selectindex(tr :== 1); ic = selectindex(tr :== 0)
cps = ps[ic]
m = J(rows(it), 1, .)
for (i = 1; i <= rows(it); i++) {
    p = ps[it[i]]
    s = (sum(cps :>= p) ? min(select(cps, cps :>= p)) : 2)
    f = (sum(cps :<= p) ? max(select(cps, cps :<= p)) : -1)
    target = ((p - f) < (s - p) ? f : s)
    m[i] = ic[selectindex(cps :== target)[1]]
}
st_numscalar("mt", mean(pm[it])); st_numscalar("mc", mean(pm[m]))
st_numscalar("nctl", rows(uniqrows(m)))
st_matrix("idx", (it \ m))
end
pnum sec8_4_atet treatment mt control mc atet mt-mc n_ctl nctl
gen long row = _n
preserve
clear
svmat idx
rename idx1 row
tempfile ids
save `ids'
restore
merge 1:m row using `ids', keep(match) nogenerate
gen sex_male = sex == 2
regress perm age sex_male treat
pex sec8_4_matched_lm

parity_close
