* Greene, Econometric Analysis (8th ed.), Chapter 18 (ch18.do).
clear all
do gr_setup.do
parity_open ch18

* 18.1 travel mode, conditional logit
grload F18.2
generate chid = ceil(_n/4)
generate alt = _n - 4*(chid-1)
generate AASC = alt == 1
generate TASC = alt == 2
generate BASC = alt == 3
generate double AIRHINC = AASC*HINC
clogit MODE AASC TASC BASC GC TTME AIRHINC, group(chid)
pex sec18_1

* 18.2 nested logit
nlogitgen type = alt(fly: 1, ground: 2 | 3 | 4)
* the FLY nest has one alternative: its tau is not identified, fix it at 1
constraint 1 [/type]fly_tau = 1
nlogit MODE GC TTME AIRHINC || type:, base(ground) || alt:, base(4) case(chid) notree constraints(1) tolerance(1e-10) nrtolerance(1e-9)
pall sec18_2
psc sec18_2_ll e(ll)

* 18.3 multinomial logit
keep if MODE == 1
rename alt mode
mlogit mode HINC PSIZE, baseoutcome(4)
pall sec18_3

* 18.5 ship accidents
grload F18.3
poisson ACC TB TC TD TE T6569 T7074 T7579 O7579, exposure(MONTHS)
pex sec18_5_poisson
nbreg ACC TB TC TD TE T6569 T7074 T7579 O7579, exposure(MONTHS)
pex sec18_5_nb

* 18.4 ordered probit, 1988
grload F7.1
oprobit NEWHSAT AGE EDUC HHNINC HHKIDS FEMALE if YEAR == 1988
pall sec18_4

* 18.6 doctor visits
nbreg DOCVIS AGE EDUC HHNINC HHKIDS FEMALE
pex sec18_6_nb2
zinb DOCVIS AGE EDUC HHNINC HHKIDS FEMALE if YEAR == 1988, inflate(AGE HHNINC)
pall sec18_6_zinb
xtset ID YEAR
xtpoisson DOCVIS AGE HHNINC HHKIDS, fe
pex sec18_6_fe

parity_close
