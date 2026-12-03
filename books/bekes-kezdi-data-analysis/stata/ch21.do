* Békés and Kézdi, Chapter 21 -- regression and matching with observational data (ch21.do).
* After the authors' ch21-wms.do.
clear all
set matsize 5000
do bk_setup.do
parity_open ch21

use "$bk/wms_da_textbook-xsec.dta", clear
generate foundfam_owned = ///
   ownership=="Family owned, external CEO" ///
 | ownership=="Family owned, family CEO" ///
 | ownership=="Family owned, CEO unknown" ///
 | ownership=="Founder owned, external CEO" ///
 | ownership=="Founder owned, CEO unknown" ///
 | ownership=="Founder owned, founder CEO"
replace degree_nm=. if degree_nm<0
replace degree_m=. if degree_m<0
replace degree_m = degree_m/100
replace degree_nm = degree_nm/100
egen degree_nm_bins = cut(degree_nm), at(0,0.001,0.05,0.20,1.01)
generate lnemp=ln(emp_firm)
rename competition competition_string
encode competition_string, gen(competition)
recode competition 1=2
generate compet_weak  = competition==2
generate compet_moder  = competition==3
generate compet_strong = competition==4
generate industry=sic
encode cty, gen(countrycode)
drop if ownership=="" | ownership == "Government" | ownership == "Other"
drop if competition_string==""
foreach v of varlist management foundfam_owned degree_nm compet_moder compet_strong industry countrycode lnemp {
    drop if `v'==.
}
drop if emp_firm<50
drop if emp_firm>5000
generate degree_nm_sq= degree_nm^2
generate age_young=firmage<30
generate age_old=firmage>80 & firmage<.
generate age_unknown=firmage==.
pstat ex21_1_owned management, stats(N mean sd) by(foundfam_owned)
ptab ex21_1_bins degree_nm_bins
foreach v in management foundfam_owned degree_nm compet_moder compet_strong age_young age_old age_unknown lnemp {
    quietly summarize `v'
    pnum ex21_1_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd)
}
tempfile work
save `work'

* ---- regressions
regress management foundfam_owned, robust
pex ex21_2_simple
regress management foundfam_owned i.industry i.countrycode degree_nm degree_nm_sq compet_moder compet_strong ///
    age_young age_old age_unknown lnemp, robust
pex ex21_2_conf
regress management foundfam_owned ///
 i.industry##i.countrycode ///
 i.industry##c.degree_nm i.industry##c.degree_nm_sq i.industry##i.compet_moder i.industry##i.compet_strong ///
 i.industry##i.age_young i.industry##i.age_old i.industry##i.age_unknown i.industry##c.lnemp ///
 i.countrycode##c.degree_nm i.countrycode##c.degree_nm_sq i.countrycode##i.compet_moder i.countrycode##i.compet_strong ///
 i.countrycode##i.age_young i.countrycode##i.age_old i.countrycode##i.age_unknown i.countrycode##c.lnemp, robust
pnum ex21_2_inter b _b[foundfam_owned] se _se[foundfam_owned]

* ---- exact matching
egen empbin5=cut(emp_firm), group(5)
pstat ex21_3_empbins emp_firm, stats(min max N) by(empbin5)
generate n=1
generate n1 = foundfam_owned
generate n0 =1-foundfam_owned
generate age_mid = age_young==0 & age_old==0 & age_unknown==0
generate agecat = age_young + 2*age_mid + 3*age_old + 4*age_unknown
generate y0 = management if foundfam_owned==0
generate y1 = management if foundfam_owned==1
collapse (sum) n n0 n1 (mean) y0 y1, by(degree_nm_bins agecat competition empbin5 industry countrycode)
local cells = _N
quietly summarize n if n0>=1 & n1>=1
local both = r(sum)
quietly summarize n if n0==0 | n1==0
local one = r(sum)
generate d=y1-y0
quietly summarize d [w=n]
local ate = r(mean)
quietly summarize d [w=n1]
pnum ex21_3_exact cells `cells' n_both `both' n_one `one' ate `ate' atet r(mean)

* ---- propensity-score matching
use `work', clear
psmatch2 foundfam_owned i.industry i.countrycode degree_nm degree_nm_sq compet_moder compet_strong ///
    age_young age_old age_unknown lnemp, out(management) ate logit
pnum ex21_4_psm att r(att) atu r(atu) ate r(ate) se_att r(seatt)

parity_close
