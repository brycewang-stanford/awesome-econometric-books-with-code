* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 14 --
* Stata reference run (ch14.do).
clear all
do hp_setup.do
parity_open ch14

use "$hd/jtrain.dta", clear
foreach v in lscrap d88 d89 grant grant_1 {
    egen double m_`v' = mean(`v'), by(fcode)
    generate double `v'_w = `v' - m_`v'
}
regress lscrap_w d88_w d89_w grant_w grant_1_w, noconstant
pex ex14_1_manual
xtset fcode year
xtreg lscrap d88 d89 grant grant_1, fe
pex ex14_1

use "$hd/wagepan.dta", clear
xtset nr year
xtreg lwage married union i.year##c.educ, fe
pex ex14_2
pex sec14_3_we
quietly levelsof year
local T = r(r)
quietly levelsof nr
pnum sec14_1_dims N _N T `T' n r(r)

generate double expersq_d = exper^2
regress lwage educ black hisp exper i.year married union expersq_d
pex ex14_4_ols
xtreg lwage educ black hisp exper i.year married union expersq_d, re theta
pex ex14_4_re
psc ex14_4_theta e(theta)
estimates store re
xtreg lwage i.year married union expersq_d, fe
pex ex14_4_fe
estimates store fe
hausman fe re
psc sec14_2_hausman r(chi2)
psc sec14_2_hausman_pval r(p)

egen double married_b = mean(married), by(nr)
egen double union_b = mean(union), by(nr)
regress lwage married union i.year##c.educ i.nr
pnum sec14_3_dum_coef married _b[married] union _b[union]
xtreg lwage married union i.year married_b union_b educ i.year#c.educ, re
pex sec14_3_cre
test married_b union_b
psc sec14_4_cre_wald r(chi2)
psc sec14_4_cre_wald_pval r(p)
xtreg lwage married union i.year educ i.year#c.educ, re
pex sec14_3_re
xtreg lwage married union educ black hisp married_b union_b, re
pex sec14_5_cre2

use "$hd/crime4.dta", clear
xtset county year
generate double ln_crmrte = log(crmrte)
local d D.(ln_crmrte year d83 d84 d85 d86 d87 lprbarr lprbconv lprbpris lavgsen lpolpc)
regress `d', noconstant
pex ex13_9_default
regress `d', noconstant vce(cluster county)
pex ex13_9_cluster

parity_close
