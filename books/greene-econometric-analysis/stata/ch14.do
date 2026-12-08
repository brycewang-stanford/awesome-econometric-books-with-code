* Greene, Econometric Analysis (8th ed.), Chapter 14 (ch14.do).
clear all
do gr_setup.do
parity_open ch14

* 14.1 Spector-Mazzeo
grload F14.1
probit GRADE GPA TUCE PSI
pex sec14_1_probit
estimates store full
local ll = e(ll)
probit GRADE GPA TUCE
estimates store restr
lrtest full restr
pnum sec14_1_lr ll `ll' lr r(chi2)
estimates restore full
margins, dydx(*) post
pex sec14_1_ame
logit GRADE GPA TUCE PSI
pex sec14_1_logit

* 14.2 dairy farms
grload F14.2
regress YIT X1 X2 X3 X4
pex sec14_2_cd
regress YIT X1 X2 X3 X4 X11 X22 X33 X44 X12 X13 X14 X23 X24 X34
pex sec14_2_tl
test X11 X22 X33 X44 X12 X13 X14 X23 X24 X34
psc sec14_2_test r(F)

* 14.3 frontier
frontier YIT X1 X2 X3 X4
pall sec14_3

* 14.4 Poisson doctor visits
grload F7.1
poisson DOCVIS AGE EDUC HHNINC HHKIDS FEMALE
pex sec14_4
poisson DOCVIS AGE EDUC HHNINC HHKIDS FEMALE, vce(cluster ID)
pex sec14_4_cluster

parity_close
