* Chapter 15: discrete response models (binary, multinomial, ordered).
clear all
do wcs_setup.do
parity_open ch15

* Example 15.1  Linear probability model for labor force participation
use "$wcs/mroz", clear
reg inlf nwifeinc educ exper expersq age kidslt6 kidsge6
pex ex15_1
reg inlf nwifeinc educ exper expersq age kidslt6 kidsge6, robust
pex ex15_1_robust

* Example 15.2  LPM, logit and probit with percent correctly predicted
reg inlf nwifeinc educ exper expersq age kidslt6 kidsge6
predict double lpm
gen lpm_c = (lpm >= .5)
count if inlf == lpm_c
psc ex15_2_lpm_correct r(N)/_N
logit inlf nwifeinc educ exper expersq age kidslt6 kidsge6
pex ex15_2_logit
psc ex15_2_logit_ll e(ll)
estat classification
psc ex15_2_logit_correct r(P_corr)/100
psc ex15_2_logit_sens r(P_p1)/100
psc ex15_2_logit_spec r(P_n0)/100
probit inlf nwifeinc educ exper expersq age kidslt6 kidsge6
pex ex15_2_probit
psc ex15_2_probit_ll e(ll)
estat classification
psc ex15_2_probit_correct r(P_corr)/100

* Example 15.3  Testing exogeneity of education in the probit
reg educ nwifeinc exper expersq age kidslt6 kidsge6 motheduc fatheduc huseduc
predict double u, res
probit inlf nwifeinc educ exper expersq age kidslt6 kidsge6 u
pex ex15_3

* Example 15.4  Multinomial logit of schooling, work and home
use "$wcs/keane", clear
mlogit status educ exper expersq black if year == 87, baseoutcome(1)
pnz ex15_4
psc ex15_4_ll e(ll)
predict double p1 p2 p3 if e(sample), p
egen double atest = rowmax(p1 p2 p3) if e(sample)
gen pstatus = .
foreach n of numlist 1/3 {
    replace pstatus = `n' if p`n' == atest & year == 87
}
count if year == 87 & exper < . & black < . & status < . & status == pstatus
local right = r(N)
count if year == 87 & exper < . & black < . & status < .
psc ex15_4_correct `right'/r(N)
test [2]: exper expersq
psc ex15_4_test r(chi2)

* Example 15.5  Asset allocation in pension plans
use "$wcs/pension", clear
global xp choice age educ female black married finc25 finc35 finc50 finc75 finc100 finc101 wealth89 prftshr
reg pctstck $xp
pex ex15_5_ols
oprobit pctstck $xp
pnz ex15_5_oprobit
predict double c1 c2 c3 if e(sample), pr
egen double atest = rowmax(c1 c2 c3) if e(sample)
gen pclass = .
replace pclass = 0 if c1 == atest & e(sample)
replace pclass = 50 if c2 == atest & e(sample)
replace pclass = 100 if c3 == atest & e(sample)
count if e(sample) & pclass == pctstck
psc ex15_5_correct r(N)/e(N)

parity_close
