* Hardin and Hilbe (2018), Chapter 15 -- the unordered-response family (unordered.do).
clear all
do hh_setup.do
parity_open ch15

* 15.1.2 relation to logistic regression
use "$hh/heart", clear
mlogit death anterior hcabg kk2 kk3 age2-age4, nolog
pall ex15_1_2_mlogit
glm death anterior hcabg kk2 kk3 age2-age4, family(binomial) nolog $tight
pglm ex15_1_2_glm

* 15.1.3-15.1.4 relation to conditional logistic regression
use "$hh/tbl19-2", clear
generate cc = mod(_n-1,4)+1
generate g  = int((_n-1)/4)+1
generate air    = cc==1
generate bus    = cc==3
generate train  = cc==2
generate airinc = air*hinc
generate choice  = cc*mode
generate hair    = hinc*air
generate htrain  = hinc*train
generate hbus    = hinc*bus
generate psair   = psize*air
generate pstrain = psize*train
generate psbus   = psize*bus
clogit mode hair psair air htrain pstrain train hbus psbus bus, group(g) nolog
pex ex15_1_3_clogit
mlogit choice hinc psize if choice>0, base(4) nolog
pall ex15_1_3_mlogit
clogit mode air bus train gc ttme airinc, group(g) nolog
pex ex15_1_4_clogit

* 15.1.6 assessing the IIA: Hausman test without the train alternative
mlogit choice hinc psize if choice>0, base(4) nolog
estimates store all
mlogit choice hinc psize if choice!=0 & choice!=2, base(4) nolog
pall ex15_1_6_partial
estimates store partial
hausman partial all, alleqs constant
pnum ex15_1_6_hausman chi2 r(chi2) df r(df)

* 15.1.8-15.1.9 medical admissions
use "$hh/medpar", clear
generate byte admit = type1 + 2*type2 + 3*type3
mlogit admit white, rrr nolog
pall ex15_1_8
mlogit admit white, base(2) nolog
pall ex15_1_8_base2
mlogit admit white los, nolog
pall ex15_1_9
estat ic
matrix S = r(S)
pnum ex15_1_9_ic ll S[1,3] aic S[1,5] bic S[1,6]
estimates store mlogit
ologit admit white los, nolog
pall ex15_1_9_ologit
lrtest mlogit, force
psc ex15_1_9_lr r(chi2)

* 15.2 the multinomial probit model
mprobit admit white los, base(1) nolog
pall ex15_2_1_mprobit
generate byte admitbin = (admit==1)
probit admitbin white los, nolog
pex ex15_2_2_probit
mprobit admitbin white los, baseoutcome(0) nolog
pall ex15_2_2_mprobit
mprobit admitbin white los, probitparam baseoutcome(0) nolog
pall ex15_2_2_probitparam

parity_close
