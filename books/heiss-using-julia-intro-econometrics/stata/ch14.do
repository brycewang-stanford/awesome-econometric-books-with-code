* Heiss and Brunner, Using Julia for Introductory Econometrics, Chapter 14 --
* Stata reference run (ch14.do).
clear all
do hj_setup.do
parity_open ch14

use "$hd/wagepan.dta", clear
xtset nr year
xtreg lwage married union i.year##c.educ, fe
pex ex14_2
pex sec14_3_we

generate double expersq_d = exper^2
regress lwage educ black hisp exper i.year married union expersq_d
pex ex14_4_ols
xtreg lwage educ black hisp exper i.year married union expersq_d, re
pex ex14_4_re
xtreg lwage i.year married union expersq_d, fe
pex ex14_4_fe

egen double married_b = mean(married), by(nr)
egen double union_b = mean(union), by(nr)
regress lwage married union i.year##c.educ i.nr
pnum sec14_3_dum_coef married _b[married] union _b[union]
xtreg lwage married union i.year married_b union_b educ i.year#c.educ, re
pex sec14_3_cre
xtreg lwage married union i.year educ i.year#c.educ, re
pex sec14_3_re
xtreg lwage married union educ black hisp married_b union_b, re
pex sec14_5_cre2

parity_close
