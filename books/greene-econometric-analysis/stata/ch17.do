* Greene, Econometric Analysis (8th ed.), Chapter 17 (ch17.do).
clear all
do gr_setup.do
parity_open ch17

* 17.1 Mroz labour force participation
grload F5.1
generate double WA2 = WA^2
generate double FAMINC10 = FAMINC/10000
generate KIDS = (KL6 + K618) > 0
probit LFP WA WA2 FAMINC10 WE KIDS
pex sec17_1_probit
margins, dydx(*) post
pex sec17_1_ame
logit LFP WA WA2 FAMINC10 WE KIDS
pex sec17_1_logit

* 17.5 IV probit
generate double NWINC = (FAMINC - WHRS*WW)/1000
ivprobit LFP WA WA2 WE KIDS (NWINC = HE)
pall sec17_5

* 17.4 Burnett bivariate probit
grload F17.1
biprobit (GNDRECON = ACREP WOMSTUD ECONFAC PCTWECN RELIG) (WOMSTUD = ACREP PCTWFAC RELIG SOU WEST)
pall sec17_4

* 17.2 doctor visits, pooled
grload F7.1
generate DOCTOR = DOCVIS > 0
probit DOCTOR AGE EDUC HHNINC HHKIDS MARRIED, vce(cluster ID)
pex sec17_2_probit
logit DOCTOR AGE EDUC HHNINC HHKIDS MARRIED, vce(cluster ID)
pex sec17_2_logit

* 17.3 RE probit and FE logit
xtset ID YEAR
xtprobit DOCTOR AGE EDUC HHNINC HHKIDS MARRIED, re intmethod(ghermite) intpoints(12)
pex sec17_3_reprobit
xtlogit DOCTOR AGE EDUC HHNINC HHKIDS MARRIED, fe
pex sec17_3_felogit

parity_close
