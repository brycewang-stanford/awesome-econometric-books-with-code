* Train, Discrete Choice Methods with Simulation, Chapter 3 (ch03.do):
* Exercise 1, multinomial logit on the Heating data.
clear all
do dcm_setup.do
parity_open ch03

import delimited using "$csv/Heating.csv", clear asdouble
reshape long ic_ oc_ pb_, i(idcase) j(alt) string
rename (ic_ oc_ pb_) (ic oc pb)
gen chosen = depvar == alt
sort idcase alt
foreach a in ec er gc gr hp {
    gen asc_`a' = alt == "`a'"
    gen inc_`a' = income * asc_`a'
}

* (a) no constants
clogit chosen ic oc, group(idcase)
pex ex3_1
scalar ll1 = e(ll)
estimates store m1
predict double p1, pc1
pshare ex3_1_share p1 alt
nlcom _b[oc]/_b[ic]
pnl ex3_1_wtp

* (b) lifecycle cost
gen double lcc = ic + oc/0.12
clogit chosen lcc, group(idcase)
pex ex3_2
estimates store m2
lrtest m1 m2
psc ex3_2_lr r(chi2)

* (c) constants, base hp (= cmclogit chosen ic oc, basealternative(hp))
clogit chosen ic oc asc_ec asc_er asc_gc asc_gr, group(idcase)
pex ex3_3
estimates store mc
predict double p3, pc1
pshare ex3_3_share p3 alt
nlcom _b[oc]/_b[ic]
pnl ex3_3_wtp
nlcom _b[ic]/_b[oc]
pnl ex3_3_r

* (d) base gr
clogit chosen ic oc asc_ec asc_er asc_gc asc_hp, group(idcase)
pex ex3_4

* (e) ic/income, base ec
gen double icinc = ic/income
clogit chosen oc icinc asc_er asc_gc asc_gr asc_hp, group(idcase)
pex ex3_5

* (f) income with alternative-specific coefficients, base hp
clogit chosen oc ic asc_ec asc_er asc_gc asc_gr inc_ec inc_er inc_gc inc_gr, group(idcase)
pex ex3_6
estimates store mi2
lrtest mc mi2
psc ex3_6_lr r(chi2)
test inc_ec inc_er inc_gc inc_gr
psc ex3_6_wald r(chi2)

* (g) probabilities by hand from model (c)
estimates restore mc
gen double xb = _b[ic]*ic + _b[oc]*oc + _b[asc_ec]*asc_ec + _b[asc_er]*asc_er + _b[asc_gc]*asc_gc + _b[asc_gr]*asc_gr
gen double exb = exp(xb)
bysort idcase: egen double sexb = total(exb)
gen double ph = exb/sexb
pshare ex3_7_share ph alt

* (h) heat pump installation cost 10% lower
gen double icn = cond(alt == "hp", 0.9*ic, ic)
gen double xbn = _b[ic]*icn + _b[oc]*oc + _b[asc_ec]*asc_ec + _b[asc_er]*asc_er + _b[asc_gc]*asc_gc + _b[asc_gr]*asc_gr
gen double exbn = exp(xbn)
bysort idcase: egen double sexbn = total(exbn)
gen double pn = exbn/sexbn
pshare ex3_8_share pn alt

* (i) a new alternative: electric central with ic + 200 and oc * 0.75
gen double xbnew = _b[ic]*(ic + 200) + _b[oc]*oc*0.75 + _b[asc_ec] if alt == "ec"
bysort idcase: egen double exnew = total(exp(xbnew))
gen double p6 = exb/(sexb + exnew)
gen double p6new = exnew/(sexb + exnew)
quietly levelsof alt, local(alts)
foreach a of local alts {
    quietly summarize p6 if alt == "`a'", meanonly
    file write pfile "ex3_9_share,`a'," %21.0g (r(mean)) ",0" _n
}
quietly summarize p6new if alt == "ec", meanonly
file write pfile "ex3_9_share,new," %21.0g (r(mean)) ",0" _n

parity_close
