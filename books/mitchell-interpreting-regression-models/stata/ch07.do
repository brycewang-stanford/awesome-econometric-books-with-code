* Mitchell (2021), Chapter 7 -- categorical predictors.
clear all
do ivrm_setup.do
parity_open ch07
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, age, educ4)

* 7.2 dummy coding
regress realrinc i.educ4 age i.female
pex sec7_2_ols
estimates store m
margins educ4
pmg sec7_2_margins
regress realrinc ib4.educ4 age i.female
pex sec7_2_base4
estimates restore m

* 7.3 contrast operators
contrast r.educ4, nowald
pmg sec7_3_r
contrast ar.educ4, nowald
pmg sec7_3_ar
contrast gw.educ4, nowald
pmg sec7_3_gw
contrast g.educ4, nowald
pmg sec7_3_g
contrast a.educ4, nowald
pmg sec7_3_a
contrast h.educ4, nowald
pmg sec7_3_h
contrast j.educ4, nowald
pmg sec7_3_j
contrast p.educ4, nowald
pmg sec7_3_p
contrast {educ4 -1 1 0 0} {educ4 0 0 -1 1} {educ4 -.5 -.5 .5 .5}, nowald
pmg sec7_3_custom

* 7.4 pairwise comparisons
pwcompare educ4, mcompare(bonferroni) effects
pvs sec7_4_pw
matrix T = r(table_vs)
pnum sec7_4_bonferroni p1 T[4,1] p2 T[4,2] p3 T[4,3] p4 T[4,4] p5 T[4,5] p6 T[4,6]

* 7.5 test
testparm i.educ4
ptest sec7_5_test

* 7.6 ordered categories
use "$iv/pain", clear
regress pain i.dosegrp
margins dosegrp
pmg sec7_6_means
contrast ar.dosegrp, nowald
pmg sec7_6_ar
contrast p.dosegrp, nowald
pmg sec7_6_p
use "$iv/pain2", clear
regress pain i.dosage
contrast q.dosage, nowald
pmg sec7_6_dosage_q
contrast p.dosage, nowald
pmg sec7_6_dosage_p

parity_close
